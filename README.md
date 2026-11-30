# Rovaca-fix-v3 (v1.2.0)

**[中文说明 / Chinese README](README_CN.md)**

A hardened, GATK4-concordant production release (**v1.2.0**) built on **[Schaudge/Rovaca](https://github.com/Schaudge/Rovaca)**, **[xiekunwhy/Rovaca-fix](https://github.com/xiekunwhy/Rovaca-fix)**, and `Rovaca-fix-v2` — engineered as a fast, memory-bounded drop-in replacement for **GATK4 HaplotypeCaller** for daily WGS/WES SNP & Indel calling in both **VCF** and **GVCF** modes.

---

## What's New in v3 (`v1.2.0`)

1. **True End-to-End 64-Bit (`> 2 GB`) Contig Support (Assembler + Phasing + Zero-Overhead GVCF Formatter)**
   - **Direct `kstring_t` GVCF `<NON_REF>` Block Formatter**: `htslib 1.18` stores `BCF_HT_INT` strictly as 32-bit `int32_t` inside `bcf1_t`, truncating or failing on `INFO/END > 2,147,483,647`. `AdapterUtils::format_hom_ref_gvcf_line` + `HomRefBlock::format_to` now serialize `<NON_REF>` reference blocks directly into `kstring_t` with full `int64_t` `POS` and `END=`, while bypassing 12 `bcf1_t` pack/unpack calls per GVCF line (zero heap overhead and faster GVCF emission).
   - **64-Bit Local Assembler & Phasing Coordinates**: Promoted C local-assembler coordinates (`span_start`, `span_end`, `ref_start`, `ref_end`, `ref_chr_len`, `origin_ref_start`, clipping & adaptor helpers) and `PhasedData::ps` (`FORMAT/PS`) from 32-bit `int`/`uint32_t` to `hts_pos_t`/`int64_t`, preventing read clipping to zero length or negative `PS` overflow across `INT32_MAX` (e.g., wheat, barley, pine, axolotl).
2. **GATK4-Exact Overlapping Paired-Read Quality Adjustment Across Deletions (`hc_assemble_utils.c`)**
   - Removed a spurious `out_cigar == BAM_CDEL` early return introduced in `v2`'s `hc_assemble_utils_adjust_overlapping_paired_qual`. Matching GATK's `FragmentUtils.adjustQualsOfOverlappingPairedFragments`, when mate 2 starts inside a deletion on mate 1, overlapping downstream mate bases now properly undergo PCR SNV quality capping and discordant-base zeroing — eliminating 65 SNP and 57 Indel false positives on 10 Mb real rice WGS while recovering long STR indels.
3. **PairHMM-Likelihood-Guided Polyploid Allele Pruning & Configurable Thresholds**
   - Upgraded `GermlineGenotyingEngine::remove_alt_alleles_if_too_many_genotypes` (`ROVACA_UNLIKELY` cold path) to marginalize `RHLikelihoods` (`O(M * R)` linear scan) and rank candidate alternate alleles by **total PairHMM read log10-likelihood advantage over `REF`**, preserving all `Variant` metadata (`db_id`, `info`, `end_key`, `log10_error`, `source_id`).
   - Added CLI options `--max-genotype-count` (default `1024`) and `--max-alternate-alleles` (default `6`, `1..49`).
4. **Hardened `Writer` Index/Close Error Checking & Thread-Safe Abort Teardown**
   - Restored `CHECK_CONDITION_EXIT` validation on both `bcf_idx_save()` and `hts_close()` so disk-full or truncated BGZF/index writes never exit with status `0`.
   - Added `std::atomic<bool> abort_` and `std::mutex lifecycle_mutex_` so `close_file()` and `~Writer()` safely signal and join `merge_thread_`, drain queued buffers without data races, and delete incomplete `.tbi`/`.csi` and `.tmp.<pid>.*` spill files.
5. **Encapsulated 256-Entry `ConvertChar` Table (`roDV_common/common.h`)**
   - Made `ConvertChar::k_conversion_table[256]` `private` so legacy offset indexing (`c - 'A'`) cannot compile. (Note: correcting an inaccurate `v2` README attribution — `Rovaca-fix` v1's 20-entry table and `dest[ri] - 'A'` were consistent for standard `'A','C','G','T','N'`; the 256-entry `private` table specifically eliminates OOB underflow/overflow on BAM `'='` / IUPAC `'W','Y'` bases and maps IUPAC ambiguity codes `'M','R','S','V','H','K','D','B'` to `'N'`/`4` instead of `'A'`/`0`.)
6. **Canonical Haplotype CIGAR Edge-Deletion Restoration (`hc_assemble_cigar_cacl.c`)**
   - Preserves adjacent `D` merging and canonical GATK `D`-before-`I` operator ordering when restoring leading/trailing deletions after indel left-alignment.
7. **Self-Contained Automated Regression Suite (`tests/run_regression.sh`)**
   - Ships with `tests/hts_helper.c` linked against bundled `libhts.a` (zero external `samtools`/`tabix` dependency), testing `>2.5 GB` GVCF `END=` + `.csi` queries + `>INT32_MAX` `PS`, STR left-alignment + spanning deletion `*` + complex CIGARs/IUPAC/long QNAMEs, hexaploid `--ploidy 6` PairHMM allele pruning + `--dbsnp`, and empty-BAM GVCF + CLI validation under both Release and ASan+UBSan+LSan.

---

## Core Inherited Fixes (from `v1` & `v2`)

- **STR Left-Alignment & PCR Indel Repeat Model**: Enabled assembler haplotype CIGAR left-alignment (`hc_assemble_cigar_cacl.c`) and GATK4-faithful `find_tandem_repeat_units` (`pairhmm_internal.cpp`).
- **Consistent Parameter & Prior Wiring**: Unified `--minimum-mapping-quality` across read filtering, genotyping, and GVCF pileups; wired `--heterozygosity` into `HcActiveBase`; fixed `log10` scaling in `GenotypePriorCalculator::assuming_hw`; restricted diploid physical phasing to `ploidy == 2`.
- **Memory Safety & Zero Leaks**: Variable-length hash key arena (`hash.c`), Dijkstra `path_pool` leak fixes, `AssembleResult` PMR destructor fix, PairHMM SIMD bounds & 32/64-byte alignment fixes, `ActiveMainThread`/`RegionManager` mutex synchronization, BQSR fixes, and multi-input CRAM reference loading.

---

## Real WGS Benchmark (*Oryza sativa* `26N279`, `Chr1:1-10,000,000`, GVCF `-Q 10`, 8 Threads)

Baseline: **GATK v4.6.0.0 `HaplotypeCaller`** (`71,130` SNPs, `15,040` Indels on `Chr1:1-10,000,000`).

| Version | Avg / Best Wall Time | Peak RSS | SNP Recall / Precision / F1 | Indel Recall / Precision / F1 | Sanitizer (ASan+UBSan+LSan) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Rovaca-fix` (`fix.7`) | `25.14s` / `24.87s` | `2348.2 MB` | `99.98%` / `99.94%` / **`99.96%`** | `99.97%` / `99.90%` / **`99.94%`** | Fails GCC 14 / leaks & UBs |
| `Rovaca-fix-v2` | `25.54s` / `25.14s` | `2367.7 MB` | `99.98%` / `99.85%` / `99.91%` | `99.96%` / `99.52%` / `99.74%` | `0` errors / `0` leaks |
| **`Rovaca-fix-v3` (`1.2.0`)** | **`25.14s` / `24.60s`** | **`2364.6 MB`** | **`99.98%` / `99.94%` / `99.96%`** (`99.99%` GT) | **`99.97%` / `99.90%` / `99.94%`** (`99.97%` GT) | **`0` errors / `0` leaks** |

---

## Quick Start & Building

```bash
# Build portable single-file static Release binary:
bash build_static.sh
# -> build/bin/rovaca

# Run automated regression test suite:
bash tests/run_regression.sh

# Standard VCF calling:
./build/bin/rovaca HaplotypeCaller -I sample.bam -R ref.fa -O sample.vcf.gz --nthreads 8

# GVCF calling:
./build/bin/rovaca HaplotypeCaller -I sample.bam -R ref.fa -O sample.g.vcf.gz --emit-ref-confidence GVCF -Q 10 --nthreads 8
```

## License

MIT License (same as upstream [Schaudge/Rovaca](https://github.com/Schaudge/Rovaca)).
