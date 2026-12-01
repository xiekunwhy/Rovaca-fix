# Rovaca 1.2.0

**[中文说明](README_CN.md)**

Rovaca is a native C++ reimplementation of the core **GATK HaplotypeCaller** workflow for germline SNP and Indel calling. This 1.2.0 release is a research-production-oriented build based on [Schaudge/Rovaca](https://github.com/Schaudge/Rovaca), with correctness, memory safety, large-genome support, and deployment reliability substantially strengthened.

It supports per-sample **VCF** and **GVCF** generation and works with downstream **CombineGVCFs + GenotypeGVCFs** cohort pipelines. A fully static x86-64 Linux executable is available for root-less deployment.

## What changed from the original Rovaca

The original implementation offered substantial SIMD acceleration but could fail or produce incorrect results on real-world inputs. The final 1.2.0 build includes the following fixes and additions, without an intermediate-version changelog.

### Correctness and scientific behavior

- Fixed per-region Dijkstra path-node leaks, assembler hash lifetime errors, resource-pool ownership errors, and several undefined behaviors.
- Corrected STR/indel left alignment, leading/trailing CIGAR deletion restoration, and `D`-before-`I` operator ordering.
- Corrected overlapping paired-read quality adjustment across deletions to match GATK behavior.
- Fixed genotype-prior log10 scaling, mapping-quality propagation, physical-phasing ploidy guards, and allele-likelihood calculations for polyploid and multi-component genotypes.
- Added a full 256-entry base-conversion table for BAM `=` and IUPAC bases, eliminating out-of-bounds access and incorrect conversion of ambiguous bases to A.
- Fixed multi-allele likelihood computation, genotype-table construction, and likelihood-guided allele pruning while preserving variant metadata.
- Added explicit reporting of both mapping-quality and base-quality thresholds in startup logs to prevent parameter mismatches.

### Memory bounds and concurrency

- Fixed unbounded memory growth caused by retained assembler path nodes and other resource leaks.
- Reduced queue capacity and made writer backlog handling bounded. Out-of-order results can spill to temporary files with `--write-tmp=true` (the default).
- Fixed spill accounting, read-back, duplicate-region checks, and temporary-file cleanup. A spill failure no longer silently discards variant records.
- Added synchronization for region/reader/writer lifecycles and made abnormal shutdown join worker threads safely.
- Index-write, BGZF-close, and disk-write failures now produce a non-zero exit instead of silently accepting truncated output.

### Input, output, and large genomes

- Added BAM **CSI input** and **CRAM/CRAI input** with reference decoding through the existing `-R` argument.
- Added automatic **CSI output indexing** for contigs that exceed the TBI limit of 2^29 bp; ordinary contigs continue to use TBI.
- Promoted assembly, clipping, phasing, and GVCF `POS`/`END` coordinates to 64-bit where required. `<NON_REF>` blocks are formatted directly with 64-bit coordinates, avoiding the 32-bit `bcf1_t` `INFO/END` limitation.
- Added robust sample-name handling for BAMs without `@RG` or `SM`, using `SM` → `ID` → input filename unless `--sample-name` is supplied.

### Polyploidy and configurable genotyping

- Enabled `--ploidy 1..20` throughout likelihood calculation, active-region evaluation, GVCF blocks, GT, and PL output.
- Added `--max-genotype-count` and `--max-alternate-alleles` to bound combinatorial growth at complex sites.
- Added configurable `--heterozygosity`, `--indel-heterozygosity`, and `--sample-name` options.
- Added `--minimum-mapping-quality` (default 20) and consistently applied it to read filtering and reference-confidence pileups.

### Build, diagnostics, and tests

- Added a reproducible `build_static.sh` build producing one fully static executable with no Java, Conda, or shared-library requirement.
- Added periodic RSS/writer-backlog diagnostics and explicit spill reporting.
- Added a self-contained regression suite covering >2 GB coordinates, CSI queries, complex CIGAR/IUPAC input, STR events, polyploid pruning, empty BAMs, and CLI validation.

## Validation against GATK 4.6.0.0

### Anonymized plant WGS cohort

Five plant resequencing samples were evaluated over five regions totaling **18 Mb**. The highest sample depth was approximately 20×. Both tools used mapping quality 20 and base-quality threshold 18. Comparisons used `QUAL >= 30`; ALT reordering and equivalent missing-GT notation were normalized before scoring.

| Workflow | SNP F1 | SNP GT concordance | Indel F1 | Indel GT concordance |
|---|---:|---:|---:|---:|
| Per-sample GVCF | **99.9971%** | **99.9804%** | **99.9918%** | **99.9642%** |
| CombineGVCFs + GenotypeGVCFs | **99.9975%** | **99.9900%** | **99.9798%** | **99.9649%** |

For the five-sample CombineGVCFs + GenotypeGVCFs comparison:

- SNP: TP=218,528, FP=3, FN=8.
- Indel: TP=42,109, FP=2, FN=15.
- Many remaining Indel differences were close to the QUAL=30 scoring boundary rather than distinct biological alleles.

These measurements use **GATK as a reference implementation, not as an independent truth set**. They demonstrate high concordance on this cohort, not universal or clinical-grade equivalence.

### Large-genome stability

A large plant genome containing contigs longer than 512 Mb completed 103 contigs with 40 threads in approximately 11.6 hours. RSS initially reached about 30 GB, then declined as contigs finished instead of increasing linearly until OOM. The writer spilled 3,459 out-of-order results to temporary files and completed output and indexing without a segmentation fault or OOM abort.

Memory use still depends on thread count, read depth, assembly complexity, and output volume; no universal per-thread memory guarantee is implied.

### Automated verification

The final static executable passed the bundled regression suite:

- 64-bit GVCF `END` and physical-phasing `PS` beyond `INT32_MAX`;
- CSI creation and querying on a 2.5 Gbp test contig;
- STR left alignment, spanning deletions, complex CIGARs, IUPAC bases, and long read names;
- hexaploid allele pruning with dbSNP ID preservation;
- empty-BAM GVCF output, index integrity, spill cleanup, and argument validation.

## Comparison with GATK HaplotypeCaller

| Aspect | Original Rovaca | Rovaca 1.2.0 | GATK 4.6 HaplotypeCaller |
|---|---|---|---|
| Implementation | Native C++/SIMD | Hardened native C++/SIMD | Java with native acceleration |
| Memory behavior | Could grow until OOM | Bounded writer backlog, spill support, leak fixes | JVM heap plus native memory |
| BAM/CRAM and CSI | Incomplete | BAM CSI, CRAM/CRAI, automatic TBI/CSI output | Supported |
| >2 GB contigs | Incomplete coordinate paths | 64-bit assembly, phasing, and GVCF formatting | Supported |
| GVCF cohort workflow | Per-sample output | Verified with CombineGVCFs + GenotypeGVCFs | Native workflow |
| Deployment | Toolchain and libraries required | Single fully static executable | Java runtime and GATK dependencies |
| Accuracy on the anonymized cohort | Not used as the final baseline | >99.97% site F1 for SNP and Indel | Reference implementation |

Rovaca retains its native acceleration advantage, but **no fixed speedup factor is claimed**. Runtime depends on CPU instruction set, thread count, depth, genomic complexity, interval partitioning, and storage. The final 1.2.0 changes prioritize correctness and bounded resource use rather than trading them for a benchmark-specific speed number.

## Installation

### Prebuilt executable

Download `rovaca` from [Releases](https://github.com/xiekunwhy/Rovaca-fix/releases), then:

```bash
chmod +x rovaca
./rovaca --help
```

Final 1.2.0 binary:

- fully static and stripped, 6,644,584 bytes;
- SHA256: `27e6364ed4df87a8c7626fda93693cbe4542ec662e57ea65b12d78e26648d377`;
- x86-64 Linux, kernel >= 3.2, CPU with AVX2 (AVX-512 recommended);
- no root, Java, or dynamic libraries required.

### Build from source

```bash
git clone https://github.com/xiekunwhy/Rovaca-fix.git
cd Rovaca-fix
bash build_static.sh
# Output: build/bin/rovaca
```

The build downloads dependencies into `third_lib/static-deps` without requiring root. Run the regression suite with:

```bash
bash tests/run_regression.sh build/bin/rovaca
```

## Usage

### Ordinary VCF

```bash
./rovaca HaplotypeCaller \
  -I sample.bam -R reference.fa -O sample.vcf.gz \
  --nthreads 8
```

### Per-sample GVCF

```bash
./rovaca HaplotypeCaller \
  -I sample.bam -R reference.fa -O sample.g.vcf.gz \
  --emit-ref-confidence GVCF \
  --minimum-mapping-quality 20 \
  --nthreads 8 \
  --write-tmp=true
```

The default base-quality threshold is 18, matching the GATK default. If the GATK workflow explicitly uses `--min-base-quality-score 10`, use `-Q 10` in Rovaca as well. Do not confuse this with `--minimum-mapping-quality`, which is a separate filter.

### GATK parameter mapping

| GATK | Rovaca 1.2.0 |
|---|---|
| `--native-pair-hmm-threads N` | `--nthreads N` |
| `-ERC GVCF` | `--emit-ref-confidence GVCF` |
| `--minimum-mapping-quality 20` | `--minimum-mapping-quality 20` |
| `--min-base-quality-score Q` | `-Q Q` |
| `-ploidy N` | `--ploidy N` |
| `--max-reads-per-alignment-start 50` | `--max-reads-depth 50` (default) |

Java heap settings and `--smith-waterman FASTEST_AVAILABLE` are not needed. Rovaca selects supported AVX2/AVX-512 paths automatically.

For cohort calling, use the resulting per-sample GVCFs with **CombineGVCFs + GenotypeGVCFs**. GenomicsDB is not required. Writer spill files are created next to the output VCF and cleaned after successful completion, so the output directory must be writable and have adequate temporary space.

## Scope and limitations

- Rovaca implements the core HaplotypeCaller workflow, not every GATK option. DRAGEN/DragSTR-specific behavior, `-bamout`, force genotyping with `--alleles`, and mitochondria-specific modes are outside this release's verified scope.
- Extremely complex assembly graphs, very low-support alleles, and interval-boundary effects can still differ from GATK. For clinical diagnosis or other settings where a single complex allele cannot be missed, confirm calls with an independent method.
- Results may vary with active-region context and interval partitioning. Use the same filtering thresholds and, where exact comparison is required, the same intervals for both implementations.
- Validation presented here is limited to the stated anonymized cohort, synthetic regression cases, and large-genome stress test. It is not a substitute for an independent truth-set evaluation on your own species, depth distribution, and sequencing platform.

## License

MIT License, inherited from the upstream Rovaca project.
