# Rovaca-fix-v2

**[中文说明 / Chinese README](README_CN.md)**

A hardened, GATK4-aligned production build of **[Schaudge/Rovaca](https://github.com/Schaudge/Rovaca) v1.1.0** and **[xiekunwhy/Rovaca-fix](https://github.com/xiekunwhy/Rovaca-fix)** — engineered as a fast, reliable drop-in replacement for **GATK4 HaplotypeCaller** for daily WGS/WES SNP & Indel calling in both **VCF** and **GVCF** modes.

---

## Key Fixes in v2 (Beyond Upstream `Rovaca` and `Rovaca-fix` v1)

### 1. Critical Scientific & GATK4 Parity Fixes

1. **`roDV_intra` PairHMM Base Conversion Bug Destroying Indel/STR Sensitivity (Critical Upstream Bug)**
   - `roDV_intra/pairhmm_impl.cpp` indexed `ConvertChar::k_conversion_table[dest[ri] - 'A']` (`0..25`) for every full SIMD stripe (`16` bases on AVX-512 / `8` bases on AVX2), whereas `k_conversion_table` is indexed by raw ASCII (`'A' == 65`) and holds `4` (`k_ambig_char == 'N'` wildcard!) across `0..25`.
   - Whenever an active region fell back from `roDV_inter` to `roDV_intra` (virtually every region with Indels, STRs, soft-clips, or `>2%` read-length variance), the first `16 * floor((L-1)/16)` bases of every read matched every haplotype with zero mismatch/gap penalty, causing false-negative Indels or `AD=0,0` / `QUAL≈0.01`.
   - **Fixed**: Uses `ConvertChar::get(dest[ri])` across all stripes and zero-initializes partial-stripe SIMD probability buffers.
2. **Dead Assembler Haplotype CIGAR Left-Alignment (`hc_assemble_cigar_cacl.c`)**
   - Fixed the inverted guard `if (readStart + r <= apply->ref_len) return;` that skipped left-alignment on 100% of assembled Indel haplotypes, along with trailing-deletion restoration and `uint32_t` reverse-loop underflow.
3. **Broken PCR Indel Error Model Repeat Finder (`pairhmm_internal.cpp`)**
   - Rewrote `find_tandem_repeat_units` (and its rolling-hash counterpart) to match GATK4's `PairHMMModel`, fixing the zero-length `memcmp(..., 0)` bug on one-sided STR boundaries.
4. **End-to-End Parameter & Prior Wiring (`--minimum-mapping-quality`, `--heterozygosity`, Phasing)**
   - Wired `--minimum-mapping-quality` consistently through `HCReadFilter`, `HaplotypeCallerEngine::filter_non_passing_reads`, and `GermlineGenotyingEngine::reference_model_for_no_variation` (eliminating hardcoded `MAPQ = 20`).
   - Wired `--heterozygosity` into `HcActiveBase`; fixed `GenotypePriorCalculator::assuming_hw` (`log10` conversion and inverted `< 0` validation); restricted diploid physical phasing (`0|1`, `PGT`, `PID`, `PS`) to `ploidy == 2`.
5. **Safe Polyploid (`--ploidy 1..20`) Allele Pruning on Multi-Allelic Loci**
   - Implemented `remove_alt_alleles_if_too_many_genotypes` with overflow-safe `safe_genotype_count(ploidy, allele_count) <= max_genotype_count`, preventing crashes (`exit(EXIT_FAILURE)`) and combinatorial OOM on multi-allelic STR sites at `ploidy >= 3`.
6. **Spanning Deletions (`*`), Multi-rsID dbSNP Annotation, and Downsampler EOF Flush**
   - Fixed `Writer::check_deletion_variant` index bounds (`next_available_start_ - 1, stop`), eliminated fixed `del_cache_[512]` / `contig_cache[64]` overflows, fixed multi-allelic/duplicate-coordinate dbSNP rsID matching, and flushed trailing EOF reads in `ReadsDownsampleIterator`.

### 2. High-Risk Memory Safety, Concurrency, and Stability Fixes

1. **Fixed Critical Heap-Pool Buffer Overflow Regression in `hash.c` (`Rovaca-fix` v1)**
   - Replaced fixed 56-byte `recal_table_mem` key allocation with a dedicated variable-length string arena (`hc_assemble_mem_Read`), fixing heap corruption whenever `kmer >= 65` or `strlen(QNAME) > 56`, key pointer clobbering in `new_node_memcpy`, missing `keylen` checks prior to `memcmp`, and `SEQ_GRAPH`'s invalid `equal_func = (void*)1`.
2. **Eliminated All Remaining Memory Leaks (0 Bytes Leaked under LeakSanitizer)**
   - Fixed all 4 remaining Dijkstra/path-finder `path_pool` leaks (`reset_ref`, `add_result`, `call >= 128`, `is_cigar_failure`) and stream wrapper destructors (`ReadsFilterIterator`, `ReadsDownsampleIterator`).
3. **Fixed `AssembleResult` Destructor UB & PairHMM SIMD OOB / Alignment UB**
   - Prevented `~AssembleResult()` from deleting `std::pmr::new_delete_resource()`, fixed `nullptr` placement new, guarded `pairhmm_inter.cpp` against OOB reads on variable-length batches, and aligned `TestCase` pool allocations to `alignof(TestCase)`.
4. **Hardened ActiveRegion, BQSR, Multi-File CRAM, 64-bit Contigs, and CLI Lifecycle**
   - Fixed empty-BAM crashes/deadlocks and `m_reads_buffer` data races in `ActiveMainThread`, `ringBufferHistStorage` OOB indexing in `HcActiveBase.h`, `ReferenceManager` padding/2GB overflow, `RingMemPool` race/OOB bugs, all 5 BQSR crashes/OOBs (`"I"`/`"D"` event rows, all-low-Q `uint32_t(-1)` hang, >256 bp stack overflow, reverse `'N'` corruption, `key[2] == -1` underflow), multi-file CRAM reference setup, 64-bit GVCF `END` emission, PID-scoped `--write-tmp` spill files, and `--help` / invalid-arg teardown safety.

---

## Quick Start

```bash
# Standard VCF calling (WGS / WES)
rovaca HaplotypeCaller \
  -I sample.bam -R ref.fa -O sample.vcf.gz \
  --dbsnp dbsnp.vcf.gz \
  --nthreads 8

# GVCF mode for joint genotyping
rovaca HaplotypeCaller \
  -I sample.cram -R ref.fa -O sample.g.vcf.gz \
  --emit-ref-confidence GVCF \
  --nthreads 8
```

## Building

```bash
# Fully static single-file Release binary (no root, portable across Linux distros):
bash build_static.sh
# -> build/bin/rovaca

# Standard dynamic Release build:
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make -j$(nproc)
```

## License

MIT License (same as upstream [Schaudge/Rovaca](https://github.com/Schaudge/Rovaca)).
