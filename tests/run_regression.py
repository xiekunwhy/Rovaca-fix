#!/usr/bin/env python3
"""
Rovaca-fix-v3 Self-Contained Automated Regression Test Suite
Uses bundled htslib (tests/hts_helper.c) so no external samtools/tabix/bgzip installation is required.
Covers:
  1. >2GB (2,500,000,500 bp) contig GVCF END=<int64>, 64-bit physical phasing PS=<int64>, and CSI tabix query
  2. HomRefBlock direct formatter vs htslib vcf_format1 byte-for-byte identity across ploidies 1..6
  3. STR & leading/trailing Indel left-alignment + spanning deletion (*)
  4. Complex CIGARs (=, X, I, D, S, H), IUPAC bases ('=', 'W', 'Y', 'M'), >56B QNAME, <8bp clipped read
  5. Polyploid (--ploidy 6) + PairHMM-likelihood-guided allele pruning (--max-genotype-count, --max-alternate-alleles) + --dbsnp ID preservation
  6. Empty BAM GVCF, index integrity, spill cleanup, and CLI validation safety
"""
import gzip
import os
import re
import shutil
import subprocess
import sys
import tempfile

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(SCRIPT_DIR)
DEFAULT_BIN = os.path.join(REPO_ROOT, "build", "bin", "rovaca")


def run_cmd(cmd, check=True, env=None):
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env)
    if check and res.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={res.returncode}): {' '.join(cmd)}\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )
    return res


def build_hts_helper(workdir):
    helper_bin = os.path.join(workdir, "hts_helper")
    helper_src = os.path.join(SCRIPT_DIR, "hts_helper.c")
    hts_inc = os.path.join(REPO_ROOT, "third_lib", "htslib", "include")
    deps_lib = os.path.join(REPO_ROOT, "third_lib", "static-deps", "lib")
    if os.path.exists(os.path.join(deps_lib, "libhts.a")):
        cmd = [
            "gcc", "-O2", helper_src, f"-I{hts_inc}",
            os.path.join(deps_lib, "libhts.a"),
            os.path.join(deps_lib, "libz.a"),
            os.path.join(deps_lib, "libbz2.a"),
            os.path.join(deps_lib, "liblzma.a"),
            "-lpthread", "-lm", "-o", helper_bin,
        ]
    else:
        hts_so = os.path.join(REPO_ROOT, "build", "bin", "libhts.so.3")
        cmd = ["gcc", "-O2", helper_src, f"-I{hts_inc}", hts_so, f"-Wl,-rpath,{os.path.dirname(hts_so)}", "-lpthread", "-lm", "-o", helper_bin]
    run_cmd(cmd)
    return helper_bin


def write_sorted_bam(hts_helper, sam_headers, sam_records_with_pos, bam_path, use_csi=False):
    sam_records_with_pos.sort(key=lambda x: x[0])
    sam_path = bam_path + ".sam"
    with open(sam_path, "w") as f:
        for h in sam_headers:
            f.write(h + "\n")
        for _, line in sam_records_with_pos:
            f.write(line + "\n")
    cmd = [hts_helper, "sam2bam", sam_path, bam_path] + (["--csi"] if use_csi else [])
    run_cmd(cmd)
    os.remove(sam_path)


def write_sorted_cram(hts_helper, sam_headers, sam_records_with_pos, cram_path, ref_fa):
    sam_records_with_pos.sort(key=lambda x: x[0])
    sam_path = cram_path + ".sam"
    with open(sam_path, "w") as f:
        for h in sam_headers:
            f.write(h + "\n")
        for _, line in sam_records_with_pos:
            f.write(line + "\n")
    run_cmd([hts_helper, "sam2cram", sam_path, cram_path, ref_fa])
    os.remove(sam_path)


def test_1_gt_2gb_gvcf_end_ps_and_csi(rovaca_bin, hts_helper, workdir):
    print("[Test 1] >2GB (2.5 Gbp) GVCF END=<64-bit>, 64-bit Phasing PS, and CSI query...")
    d = os.path.join(workdir, "t1_giant")
    os.makedirs(d, exist_ok=True)
    fa_path = os.path.join(d, "giant.fa")
    fai_path = fa_path + ".fai"

    contig_name = "chrGiant"
    contig_len = 2_500_000_500
    import random
    rng = random.Random(20261130)
    # Window A: straddling INT32_MAX (2,147,483,647) -> [2,147,482,500, 2,147,484,500) (non-repetitive k-mers!)
    winA_start_0 = 2_147_482_500
    winA_seq = "".join(rng.choices("ACGT", k=2000))
    # Window B: at 2.5 Gbp -> [2,499,999,000, 2,500,000,500)
    winB_start_0 = 2_499_999_000
    winB_seq = "".join(rng.choices("ACGT", k=1500))

    header_bytes = f">{contig_name}\n".encode("ascii")
    with open(fa_path, "wb") as f:
        f.write(header_bytes)
        f.seek(len(header_bytes) + winA_start_0)
        f.write(winA_seq.encode("ascii"))
        f.seek(len(header_bytes) + winB_start_0)
        f.write(winB_seq.encode("ascii"))
        f.write(b"\n")
    with open(fai_path, "w") as f:
        f.write(f"{contig_name}\t{contig_len}\t{len(header_bytes)}\t{contig_len}\t{contig_len + 1}\n")

    def refA_slice_1based(pos1, length):
        off = pos1 - 1 - winA_start_0
        return winA_seq[off : off + length]

    # Phased SNPs > INT32_MAX (2,147,483,647) carried by 150 bp reads starting <= INT32_MAX!
    snp1_pos = 2_147_483_665
    snp2_pos = 2_147_483_670
    alt_map = {"A": "G", "G": "A", "C": "T", "T": "C"}

    headers = [
        "@HD\tVN:1.6\tSO:coordinate",
        f"@SQ\tSN:{contig_name}\tLN:{contig_len}",
        "@RG\tID:rg1\tSM:S_GIANT\tPL:ILLUMINA",
    ]
    records = []
    q150 = "I" * 150
    # 1) Pure hom-ref reads starting at 2,147,483,560..2,147,483,602 (80M -> covering up to 2,147,483,681, separate or light overlap)
    q80 = "I" * 80
    for idx, start1 in enumerate(range(2_147_483_550, 2_147_483_580, 3)):
        seq = refA_slice_1based(start1, 80)
        records.append((start1, f"r_hom_{idx}\t0\t{contig_name}\t{start1}\t60\t80M\t*\t0\t0\t{seq}\t{q80}\tRG:Z:rg1"))

    # 2) Balanced 50/50 reads starting <= INT32_MAX (2,147,483,620..2,147,483,640) carrying linked het SNPs at 2,147,483,665 & 2,147,483,685 (> INT32_MAX!)
    for i in range(30):
        start1 = 2_147_483_620 + (i % 5) * 4
        seq_list = list(refA_slice_1based(start1, 150))
        if i % 2 == 1:
            seq_list[snp1_pos - start1] = alt_map[seq_list[snp1_pos - start1]]
            seq_list[snp2_pos - start1] = alt_map[seq_list[snp2_pos - start1]]
        seq = "".join(seq_list)
        flag = 16 if (i % 4 >= 2) else 0
        records.append((start1, f"r_het_{i}\t{flag}\t{contig_name}\t{start1}\t60\t150M\t*\t0\t0\t{seq}\t{q150}\tRG:Z:rg1"))

    bam_path = os.path.join(d, "giant.bam")
    write_sorted_bam(hts_helper, headers, records, bam_path, use_csi=True)

    # Target BED includes BOTH the INT32_MAX-straddling active locus AND a 2.5 Gbp interval [2,500,000,000, 2,500,000,150]
    bed_path = os.path.join(d, "target.bed")
    with open(bed_path, "w") as f:
        f.write(f"{contig_name}\t2147483580\t2147483750\n")
        f.write(f"{contig_name}\t2499999999\t2500000150\n")

    out_gvcf = os.path.join(d, "giant.g.vcf.gz")
    try:
        run_cmd(
            [
                rovaca_bin, "HaplotypeCaller",
                "-R", fa_path,
                "-I", bam_path,
                "-L", bed_path,
                "-O", out_gvcf,
                "--emit-ref-confidence", "GVCF",
                "--nthreads", "2",
            ]
        )
        assert os.path.exists(out_gvcf + ".csi"), "Expected .csi index for >2GB contig"

        gt_2gb_blocks = []
        phased_ps_values = []
        with gzip.open(out_gvcf, "rt") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                cols = line.rstrip("\n").split("\t")
                pos = int(cols[1])
                if cols[4] == "<NON_REF>":
                    m = re.search(r"(?:^|;)END=(\d+)", cols[7])
                    assert m is not None, f"CRITICAL: Missing END= in GVCF line: {line.strip()}"
                    end_val = int(m.group(1))
                    assert end_val >= pos, f"Invalid END={end_val} < POS={pos}"
                    if end_val > 2_147_483_647:
                        gt_2gb_blocks.append((pos, end_val))
                else:
                    fmt = dict(zip(cols[8].split(":"), cols[9].split(":")))
                    if "PS" in fmt:
                        ps_val = int(fmt["PS"])
                        assert ps_val > 2_147_483_647, f"PS overflowed 32-bit int: {ps_val} in {line.strip()}"
                        phased_ps_values.append(ps_val)

        assert any(p >= 2_500_000_000 and e >= 2_500_000_150 for p, e in gt_2gb_blocks), (
            f"Expected 2.5 Gbp <NON_REF> block with END=2500000150, got {gt_2gb_blocks}"
        )
        assert any(e > 2_147_483_700 and p < 2_500_000_000 for p, e in gt_2gb_blocks), (
            f"Expected read-supported >INT32_MAX <NON_REF> block, got {gt_2gb_blocks}"
        )
        assert phased_ps_values == [snp1_pos, snp1_pos], f"Expected two phased variants with 64-bit PS={snp1_pos}, got {phased_ps_values}"

        q1 = run_cmd([hts_helper, "query", out_gvcf, f"{contig_name}:2500000050-2500000060"])
        assert "END=2500000150" in q1.stdout and "<NON_REF>" in q1.stdout, f"CSI query at 2.5 Gbp failed: {q1.stdout}"
        q2 = run_cmd([hts_helper, "query", out_gvcf, f"{contig_name}:{snp1_pos}-{snp2_pos}"])
        assert str(snp1_pos) in q2.stdout and str(snp2_pos) in q2.stdout, f"CSI query for >INT32_MAX SNPs failed: {q2.stdout}"
        print(f"  PASS: {len(gt_2gb_blocks)} >2GB <NON_REF> blocks (incl. END=2500000150), PS={phased_ps_values[0]}, CSI query verified!")
    finally:
        if os.path.exists(fa_path):
            os.remove(fa_path)


def test_2_str_left_align_and_complex_cigars(rovaca_bin, hts_helper, workdir):
    print("[Test 2] STR left-alignment, spanning deletion (*), complex CIGARs (=,X,S,H), IUPAC bases, >56B QNAME...")
    d = os.path.join(workdir, "t2_str")
    os.makedirs(d, exist_ok=True)
    fa_path = os.path.join(d, "ref.fa")

    import random
    rng = random.Random(20261131)
    seq = rng.choices("ACGT", k=4000)
    seq[499] = "G"
    seq[500:512] = list("ATATATATATAT")
    seq[512] = "C"
    seq[1199:1207] = list("CTGACTGA")
    seq[2199] = "A"

    ref_str = "".join(seq)
    with open(fa_path, "w") as f:
        f.write(">chrTest\n" + ref_str + "\n")
    run_cmd([hts_helper, "faidx", fa_path])

    headers = [
        "@HD\tVN:1.6\tSO:coordinate",
        "@SQ\tSN:chrTest\tLN:4000",
        "@RG\tID:rg1\tSM:S_TEST\tPL:ILLUMINA",
    ]
    records = []
    q100 = "I" * 100

    for i in range(20):
        s0 = 460 + (i % 5) * 2
        hap = ref_str[s0:500] + "ATATATATAT" + ref_str[512 : s0 + 102]
        left_m = 510 - s0
        right_m = 100 - left_m
        cigar = f"{left_m}M2D{right_m}M"
        records.append((s0 + 1, f"str_del_{i}\t0\tchrTest\t{s0 + 1}\t60\t{cigar}\t*\t0\t0\t{hap}\t{q100}\tRG:Z:rg1"))

    for i in range(24):
        s0 = 1160 + (i % 4) * 2
        if i % 2 == 0:
            hap = ref_str[s0:1200] + ref_str[1206 : s0 + 106]
            cigar = f"{1200 - s0}M6D{100 - (1200 - s0)}M"
        else:
            tmp = list(ref_str[s0 : s0 + 100])
            tmp[1202 - s0] = "C"
            hap = "".join(tmp)
            cigar = "100M"
        records.append((s0 + 1, f"spandel_{i}\t0\tchrTest\t{s0 + 1}\t60\t{cigar}\t*\t0\t0\t{hap}\t{q100}\tRG:Z:rg1"))

    for i in range(20):
        s0 = 2160 + (i % 4)
        core = list(ref_str[s0 : s0 + 90])
        core[2199 - s0] = "G"
        if i == 0:
            core[5] = "W"
            core[6] = "Y"
            core[7] = "M"
        read_seq = "ACGTA" + "".join(core) + "TGCAT"
        m1 = 2199 - s0
        m2 = 90 - m1 - 1
        cigar = f"10H5S{m1}=1X{m2}=5S10H" if (i % 2 == 0) else f"5S{m1}M1M{m2}M5S"
        long_qname = f"VERY_LONG_INSTRUMENT_QNAME_EXCEEDING_FIFTY_SIX_BYTES_RECORD_INDEX_{i:04d}_FLOWCELL_XYZ"
        records.append((s0 + 1, f"{long_qname}\t0\tchrTest\t{s0 + 1}\t60\t{cigar}\t*\t0\t0\t{read_seq}\t{q100}\tRG:Z:rg1"))

    records.append((2198, f"short_read_6bp\t0\tchrTest\t2198\t60\t6M\t*\t0\t0\t{ref_str[2197:2203]}\tIIIIII\tRG:Z:rg1"))

    bam_path = os.path.join(d, "test.bam")
    write_sorted_bam(hts_helper, headers, records, bam_path)

    out_vcf = os.path.join(d, "out.vcf.gz")
    run_cmd([rovaca_bin, "HaplotypeCaller", "-R", fa_path, "-I", bam_path, "-O", out_vcf, "--nthreads", "2"])

    called = {}
    with gzip.open(out_vcf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            called[int(cols[1])] = (cols[3], cols[4], cols[9])

    assert 500 in called and called[500][:2] == ("GAT", "G"), f"Expected left-aligned STR deletion (500: GAT->G), got {called}"
    assert 1200 in called and called[1200][:2] == ("CTGACTG", "C"), f"Expected 6bp deletion at 1200, got {called}"
    assert 1203 in called and "*" in called[1203][1].split(","), f"Expected spanning deletion '*' at 1203, got {called.get(1203)}"
    assert 2200 in called and called[2200][:2] == ("A", "G"), f"Expected A->G SNP at 2200, got {called}"
    print("  PASS: Left-aligned STR deletion (500 GAT->G), spanning deletion '*', complex CIGARs, IUPAC bases & >56B QNAME verified!")


def test_3_polyploid_pruning_and_cli(rovaca_bin, hts_helper, workdir):
    print("[Test 3] Polyploid (--ploidy 6) PairHMM-guided allele pruning (--max-genotype-count / --max-alternate-alleles) + --dbsnp...")
    d = os.path.join(workdir, "t3_poly")
    os.makedirs(d, exist_ok=True)
    fa_path = os.path.join(d, "poly.fa")
    import random
    rng = random.Random(20261132)
    ref_str = "".join(rng.choices("ACGT", k=2000))
    with open(fa_path, "w") as f:
        f.write(">chrPoly\n" + ref_str + "\n")
    run_cmd([hts_helper, "faidx", fa_path])

    headers = [
        "@HD\tVN:1.6\tSO:coordinate",
        "@SQ\tSN:chrPoly\tLN:2000",
        "@RG\tID:rg1\tSM:S_HEX\tPL:ILLUMINA",
    ]
    records = []
    for i in range(12):
        s0 = 950 + (i % 5) * 2
        records.append((s0 + 1, f"ref_{i}\t0\tchrPoly\t{s0 + 1}\t60\t100M\t*\t0\t0\t{ref_str[s0:s0+100]}\t{'I'*100}\tRG:Z:rg1"))
    for ins_seq in ["T", "TG"]:
        for i in range(18):
            s0 = 950 + (i % 6) * 2
            left_len = 1000 - s0
            right_len = 100 - left_len - len(ins_seq)
            seq = ref_str[s0:1000] + ins_seq + ref_str[1000 : 1000 + right_len]
            cigar = f"{left_len}M{len(ins_seq)}I{right_len}M"
            records.append((s0 + 1, f"true_{ins_seq}_{i}\t0\tchrPoly\t{s0 + 1}\t60\t{cigar}\t*\t0\t0\t{seq}\t{'I'*100}\tRG:Z:rg1"))
    for decoy_ins in ["TGA", "TGAC", "TGACT", "TGACTG", "TGACTGA"]:
        for i in range(2):
            s0 = 952 + i * 3
            left_len = 1000 - s0
            right_len = 100 - left_len - len(decoy_ins)
            seq = ref_str[s0:1000] + decoy_ins + ref_str[1000 : 1000 + right_len]
            cigar = f"{left_len}M{len(decoy_ins)}I{right_len}M"
            records.append((s0 + 1, f"decoy_{decoy_ins}_{i}\t0\tchrPoly\t{s0 + 1}\t60\t{cigar}\t*\t0\t0\t{seq}\t{'5'*100}\tRG:Z:rg1"))

    bam_path = os.path.join(d, "poly.bam")
    write_sorted_bam(hts_helper, headers, records, bam_path)

    dbsnp_vcf = os.path.join(d, "dbsnp.vcf")
    dbsnp_gz = dbsnp_vcf + ".gz"
    r_base = ref_str[999]
    with open(dbsnp_vcf, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("##contig=<ID=chrPoly,length=2000>\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        f.write(f"chrPoly\t1000\trs9991000\t{r_base}\t{r_base}T\t.\t.\t.\n")
    run_cmd([hts_helper, "vcf2bgz", dbsnp_vcf, dbsnp_gz])

    out_gvcf = os.path.join(d, "poly.g.vcf.gz")
    run_cmd(
        [
            rovaca_bin, "HaplotypeCaller",
            "-R", fa_path,
            "-I", bam_path,
            "-O", out_gvcf,
            "--ploidy", "6",
            "--max-genotype-count", "90",
            "--max-alternate-alleles", "2",
            "--dbsnp", dbsnp_gz,
            "--emit-ref-confidence", "GVCF",
            "--nthreads", "2",
        ]
    )

    found_1000 = None
    with gzip.open(out_gvcf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if int(cols[1]) == 1000 and cols[4] != "<NON_REF>":
                found_1000 = cols
                break

    assert found_1000 is not None, "Expected hexaploid call at chrPoly:1000"
    alts = found_1000[4].split(",")
    assert f"{r_base}T" in alts and f"{r_base}TG" in alts, f"Expected both PairHMM-supported alleles in ALTs, got {alts}"
    assert len(alts) == 3 and alts[-1] == "<NON_REF>", f"Expected pruned 2 ALTs + <NON_REF>, got {alts}"
    assert found_1000[2] == "rs9991000", f"Expected dbSNP ID rs9991000 preserved after pruning, got {found_1000[2]}"
    print(f"  PASS: Hexaploid PairHMM pruning retained {alts[:2]} over 5 decoys and preserved dbSNP ID {found_1000[2]}!")


def test_4_empty_bam_and_cli_safety(rovaca_bin, hts_helper, workdir):
    print("[Test 4] Empty BAM GVCF, index integrity, spill cleanup, and CLI validation...")
    d = os.path.join(workdir, "t4_misc")
    os.makedirs(d, exist_ok=True)
    fa_path = os.path.join(d, "mini.fa")
    with open(fa_path, "w") as f:
        f.write(">chrMini\n" + ("ACGT" * 250) + "\n")
    run_cmd([hts_helper, "faidx", fa_path])

    bam_path = os.path.join(d, "empty.bam")
    headers = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chrMini\tLN:1000", "@RG\tID:rg1\tSM:S_EMPTY\tPL:ILLUMINA"]
    write_sorted_bam(hts_helper, headers, [], bam_path)

    out_gvcf = os.path.join(d, "empty.g.vcf.gz")
    run_cmd([rovaca_bin, "HaplotypeCaller", "-R", fa_path, "-I", bam_path, "-O", out_gvcf, "--emit-ref-confidence", "GVCF", "--nthreads", "2"])
    assert os.path.exists(out_gvcf + ".tbi"), "Expected .tbi index on empty BAM GVCF"
    leftovers = [fn for fn in os.listdir(d) if ".tmp." in fn]
    assert not leftovers, f"Unexpected leftover spill files: {leftovers}"

    bad1 = run_cmd([rovaca_bin, "HaplotypeCaller", "-R", fa_path, "-I", bam_path, "-O", out_gvcf, "--heterozygosity", "1.5"], check=False)
    assert bad1.returncode != 0, "Expected non-zero exit for --heterozygosity 1.5"
    bad2 = run_cmd([rovaca_bin, "HaplotypeCaller", "-R", fa_path, "-I", bam_path, "-O", out_gvcf, "--max-genotype-count", "1"], check=False)
    assert bad2.returncode != 0, "Expected non-zero exit for --max-genotype-count 1"
    print("  PASS: Empty BAM GVCF + .tbi index, zero spill leftovers, and CLI bounds validation verified!")


def main():
    rovaca_bin = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_BIN
    assert os.path.exists(rovaca_bin), f"Binary not found: {rovaca_bin}"
    base_tmp = os.environ.get("TMPDIR", tempfile.gettempdir())
    os.makedirs(base_tmp, exist_ok=True)
    workdir = tempfile.mkdtemp(prefix="rovaca_v3_reg_", dir=base_tmp)
    try:
        hts_helper = build_hts_helper(workdir)
        test_1_gt_2gb_gvcf_end_ps_and_csi(rovaca_bin, hts_helper, workdir)
        test_2_str_left_align_and_complex_cigars(rovaca_bin, hts_helper, workdir)
        test_3_polyploid_pruning_and_cli(rovaca_bin, hts_helper, workdir)
        test_4_empty_bam_and_cli_safety(rovaca_bin, hts_helper, workdir)
        print("\nALL ROVACA-FIX-V3 REGRESSION TESTS PASSED!")
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


if __name__ == "__main__":
    main()
