# Rovaca-fix-v3（v1.2.0 中文说明）

> English version: see [README.md](README.md).

本仓库是在上游 **[Schaudge/Rovaca](https://github.com/Schaudge/Rovaca)**、**[xiekunwhy/Rovaca-fix](https://github.com/xiekunwhy/Rovaca-fix)**（`fix.7`）以及 `Rovaca-fix-v2` 基础上，结合代码深度审阅与真实全基因组测序（WGS）基准测试进一步打磨的第三代生产级版本（**`v1.2.0`**），定位为日常 WGS/WES SNP 与 Indel 变异检测中可直接替代 **GATK4 HaplotypeCaller** 的高速、高一致性、低内存单文件静态工具。

---

## v3（`v1.2.0`）核心升级与修复

1. **真正端到端的 64 位超长染色体（`> 2 GB`）支持与零开销 GVCF 直出格式化**
   - **绕过 `htslib 1.18` 32 位 `BCF_HT_INT` 限制**：实测 `htslib 1.18` 的 `bcf1_t` 内部将 `INFO/END` 固定存为 `int32_t`（`bcf_update_info_int64` 未实现），`> 2,147,483,647` 时必然截断或报错。v3 新增 `AdapterUtils::format_hom_ref_gvcf_line` 与 `HomRefBlock::format_to`，将占比 95%+ 的 GVCF `<NON_REF>` 参考块直接格式化进 `kstring_t`（完整支持 64 位 `POS` 与 `END=`），同时省去每行 12 次 `bcf1_t` 打包/解包开销，兼顾 `>2 GB` 正确性与更高吞吐。
   - **C 局部组装器与物理定相 `PS` 全链路 64 位化**：将 C 组装引擎（`hc_apply.h`、`graph.h`、`hc_assemble_main.c`、`hc_assemble_utils.c`）中的区间/参考坐标与裁剪辅助函数以及 `PhasedData::ps`（`FORMAT/PS`）全部由 32 位 `int`/`uint32_t` 提升为 `hts_pos_t`/`int64_t`，彻底解决跨越 `INT32_MAX` 时读段被误裁剪为 0 长度以及定相集合 ID 溢出为负数的问题（适用于小麦、大麦、松树等超大基因组）。
2. **修复配对重叠读段跨越缺失（`BAM_CDEL`）时跳过质量校正导致的假阳性（对齐 GATK4 `FragmentUtils`）**
   - `v2` 在修复 `hc_assemble_utils_adjust_overlapping_paired_qual` 位运算错误时误加了 `out_cigar == BAM_CDEL` 提前返回，导致当 mate2 起始位点落在 mate1 的 Deletion 内部时跳过了重叠区 PCR 碱基质量压制与不一致碱基归零。v3 对齐 GATK4 原生逻辑恢复跨缺失重叠区校正，在 10 Mb 水稻真实 WGS 上一举消除了 `v2` 多出的 65 个 SNP 假阳性与 57 个 Indel 假阳性。
3. **基于 PairHMM 读段似然增益的多倍体等位基因剪枝与 CLI 参数暴露**
   - 将 `GermlineGenotyingEngine::remove_alt_alleles_if_too_many_genotypes`（仅在组合数超限的 `ROVACA_UNLIKELY` 冷路径触发）升级为对 `RHLikelihoods` 做 `O(M * R)` 线性边缘化，按候选等位基因相对 `REF` 的 **PairHMM 读段对数似然总增益** 排序保留最优等位基因，并完整保留 `Variant` 的 `db_id`、`info`、`end_key`、`log10_error`、`source_id` 属性。
   - 新增命令行参数 `--max-genotype-count`（默认 `1024`）与 `--max-alternate-alleles`（默认 `6`，范围 `[1, 49]`）。
4. **加固 `Writer` 索引/关文件错误检查与异常退出线程安全回收**
   - 恢复对 `bcf_idx_save()` 与 `hts_close()` 返回值的 `CHECK_CONDITION_EXIT` 强校验，杜绝磁盘写满或 BGZF/索引刷盘失败时静默返回 `0` 退出码。
   - 新增 `std::atomic<bool> abort_` 与 `std::mutex lifecycle_mutex_`，确保 `close_file()` 与 `~Writer()` 安全通知并等待 `merge_thread_` 退出后再回收队列缓冲并清理未完成的 `.tbi`/`.csi` 索引及 `.tmp.<pid>.*` 溢写临时文件，消除并发关文件竞态。
5. **`ConvertChar` 256 项查找表私有化封装与归因订正（`roDV_common/common.h`）**
   - 将 `ConvertChar::k_conversion_table[256]` 设为 `private`，在编译期杜绝绕过 `ConvertChar::get()` 的偏移下标访问。（注：订正 `v2` 文档中的归因偏差——`fix.7` 的 20 项表与 `dest[ri] - 'A'` 对常规 `'A','C','G','T','N'` 大写碱基是一致的；v3 的 256 项私有表真正修复的是 BAM `'='` 碱基负下标越界、IUPAC `'W'/'Y'` 上溢越界，以及 `'M','R','S','V','H','K','D','B'` 简并碱基被误映射为 `'A'` 而非 `'N'` 的问题。）
6. **单倍型 CIGAR 首尾缺失恢复规范化（`hc_assemble_cigar_cacl.c`）**
   - 在左对齐后恢复前导/尾部 Deletion 时，自动合并相邻 `D` 并维持 GATK 标准 `D` 在 `I` 前的算子顺序。
7. **内置零外部依赖自动化回归测试套件（`tests/run_regression.sh`）**
   - 基于自带 `libhts.a` 编译轻量测试辅助程序 `tests/hts_helper.c`（无需系统安装 `samtools`/`tabix`），自动覆盖：`>2.5 GB` GVCF `END=` 与 `.csi` 索引查询及 `>INT32_MAX` `PS`、STR 左对齐与跨越缺失 `*` 及复杂 CIGAR/IUPAC/超长 QNAME、六倍体 `--ploidy 6` PairHMM 引导剪枝与 `--dbsnp` rsID 保留、空 BAM GVCF 与非法参数拦截。

---

## 水稻真实全基因组实测基准（`osa.fa` + `26N279.markdup.bam`，`Chr1:1-10,000,000`）

对比基准：**GATK v4.6.0.0 `HaplotypeCaller`**（GVCF 模式，`-Q 10`，`Chr1:1-10,000,000` 共 `71,130` 个 SNP、`15,040` 个 Indel；Rovaca 均使用 `8` 线程）。

| 版本 | 平均 / 最快耗时 | 峰值内存 (RSS) | SNP 召回率 / 精确率 / F1 | Indel 召回率 / 精确率 / F1 | Sanitizer 内存检测 |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Rovaca-fix` (`fix.7`) | `25.14s` / `24.87s` | `2348.2 MB` | `99.98%` / `99.94%` / **`99.96%`** | `99.97%` / `99.90%` / **`99.94%`** | GCC 14 编译失败 / 含 UB 与池泄漏 |
| `Rovaca-fix-v2` | `25.54s` / `25.14s` | `2367.7 MB` | `99.98%` / `99.85%` / `99.91%` | `99.96%` / `99.52%` / `99.74%` | **0 越界 / 0 UB / 0 泄漏** |
| **`Rovaca-fix-v3` (`1.2.0`)** | **`25.14s` / `24.60s`** | **`2364.6 MB`** | **`99.98%` / `99.94%` / `99.96%`**（GT 一致率 `99.99%`） | **`99.97%` / `99.90%` / `99.94%`**（GT 一致率 `99.97%`） | **0 越界 / 0 UB / 0 泄漏** |

---

## 快速构建与验证

```bash
# 1. 构建单文件全静态 Release 可执行程序（免 root，跨 Linux 发行版即拷即用）：
bash build_static.sh
# 产物：build/bin/rovaca

# 2. 运行内置自动化回归测试套件：
bash tests/run_regression.sh

# 3. 日常 VCF / GVCF 变异检测：
./build/bin/rovaca HaplotypeCaller -I sample.bam -R ref.fa -O sample.vcf.gz --nthreads 8
./build/bin/rovaca HaplotypeCaller -I sample.bam -R ref.fa -O sample.g.vcf.gz --emit-ref-confidence GVCF -Q 10 --nthreads 8
```

## 开源协议

MIT License（继承自上游 [Schaudge/Rovaca](https://github.com/Schaudge/Rovaca) 与 [xiekunwhy/Rovaca-fix](https://github.com/xiekunwhy/Rovaca-fix)）。
