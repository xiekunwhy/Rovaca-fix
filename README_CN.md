# Rovaca-fix-v2（中文版说明）

本仓库是在上游 **[Schaudge/Rovaca](https://github.com/Schaudge/Rovaca) v1.1.0** 与社区修改版 **[xiekunwhy/Rovaca-fix](https://github.com/xiekunwhy/Rovaca-fix)** 基础上进行**全面安全审计与 GATK4 HaplotypeCaller 科学逻辑对齐**后的第二代生产级修复版（`v2`），定位为日常 WGS/WES SNP 与 Indel 变异检测中可直接替代 GATK4 HaplotypeCaller 的高速、高一致性、低内存工具（支持 VCF 与 GVCF 模式、BAM/CRAM 输入、TBI/CSI 自动索引、单倍体与多倍体 `--ploidy 1-20`、BQSR 在线重校准以及单文件全静态编译）。

> English version: see [README.md](README.md).

---

## v2 核心修复总览（相对 `Rovaca` 原版与 `Rovaca-fix` v1）

### 一、修复上游与 v1 中影响变异准确性的重大科学逻辑错误（GATK4 对齐）

1. **`roDV_intra` PairHMM 引擎碱基编码表错位导致 Indel/STR 灵敏度雪崩（上游致命科学 Bug）**
   - `roDV_intra/pairhmm_impl.cpp` 在处理每条 read 的完整 SIMD 条带（AVX-512 16 bp / AVX2 8 bp）时错误使用 `ConvertChar::k_conversion_table[dest[ri] - 'A']`（索引落在 `0..25`，而表在 `'A'==65` 等 ASCII 位置初始化，`0..25` 全为 `4 == k_ambig_char` 通配符 `'N'`）。
   - **后果**：任何未落入 `roDV_inter` 严苛等长批处理（`idle_ratio <= 2%`）的活跃区间（几乎涵盖所有含 Indel、STR、软裁剪或变长 read 的区间），每条 read 前 `16 * floor((L-1)/16)` 个碱基被当作 `'N'` 通配符与所有单倍型零罚分匹配，导致大量真实 Indel/STR 位点 `FORMAT/AD=0,0`、`QUAL≈0.01` 被漏检或基因型判错。
   - **修复**：统一改为 `ConvertChar::get(dest[ri])`，并将末尾未满条带的 SIMD 概率数组全量清零，彻底消除未初始化栈数据污染。
2. **组装器单倍型 CIGAR 左对齐（Left-Alignment）完全失效（上游死代码 Bug）**
   - `hc_assemble_cigar_cacl.c` 中 `if (readStart + r <= apply->ref_len) return;` 条件写反，导致组装出的所有 Indel 单倍型直接跳过左对齐，破坏串联重复区（STR）变异表示、dbSNP 注释与多样本合并一致性。
   - **修复**：修正越界保护条件、恢复尾部缺失长度累加、修正 `uint32_t` 倒序循环下溢死循环及双端锚定偏移。
3. **PCR Indel 错误模型串联重复长度搜索失效（上游 Bug）**
   - `pairhmm_internal.cpp` 的 `find_tandem_repeat_units` 与滚动哈希版本把前向/后向最佳重复单元（`pair<offset, len>`）初始化为 `(offset, 0)`，再用 `memcmp(..., 0) == 0` 比较，导致单侧重复（STR 边界）永远误判为相同单元，PCR 罚分失真。已按 GATK `PairHMMModel` 精确重写。
4. **参数接线断层导致科学过滤与先验失效（v1 遗留问题）**
   - `--minimum-mapping-quality` 此前仅接入前端 `HCReadFilter`，而 `HaplotypeCallerEngine::filter_non_passing_reads` 与 `GermlineGenotyingEngine::reference_model_for_no_variation` 仍硬编码 `MAPQ < 20`，导致设置 `< 20` 时过滤全部进入组装但被基因分型静默丢弃，设置 `> 20` 时低质量配对污染分型。现已三处完全统一。
   - `--heterozygosity` 现已同步传入 `HcActiveBase` 活跃区先验；修复 `GenotypePriorCalculator::assuming_hw` 传入线性概率而非 `log10` 先验以及正值拒绝检查反转的错误。
   - 修复二倍体物理定相（`PGT=0|1`、`PID`、`PS`）在单倍体/多倍体（`ploidy != 2`）GVCF 模式下被无条件执行的科学错误。
5. **高倍体（`--ploidy >= 3`）多等位基因位点崩溃与 OOM（v1 未闭环问题）**
   - `GermlineGenotyingEngine::remove_alt_alleles_if_too_many_genotypes` 原为 `return nullptr` 桩函数且硬编码二倍体 `> 44` 阈值，在多倍体遇到常规 STR 多等位位点时直接触发 `exit(EXIT_FAILURE)` 或组合爆炸 OOM。现已实现按 `--max-genotype-count` 安全组合数上界与单倍型支持度排序裁剪候选等位基因（保留 GVCF `<NON_REF>` 与注释一致性）。
6. **GVCF 跨越缺失（Spanning Deletion `*`）、dbSNP 多 rsID 与降采样 EOF 丢读段修复**
   - 修复 `Writer::check_deletion_variant` 向 `bgzf_idx_push` 传入未裁剪区间导致跨任务缺失在构建 TBI/CSI 索引时报乱序中断的问题，消除 `del_cache_[512]` 与 `contig_cache[64]` 固定缓冲区溢出。
   - 修复 `VariantAnnotatorEngine::annotate_context` 在同一坐标多条 dbSNP 记录时推进 `db_offset` 导致后续位点漏标及 `;` 分隔符多拷 1 字节的问题。
   - 修复 `ReadsDownsampleIterator` 在流到达 EOF 时丢弃水塘采样器（Reservoir）最后一批缓存 reads 的问题。

### 二、修复高危内存安全漏洞、并发竞争与死锁

1. **修复 v1 `hash.c` 引入的高危堆内存池越界写漏洞（Critical Buffer Overflow）**
   - `Rovaca-fix` 为修栈 UAR，从固定槽位仅 **56 字节**（`sizeof(assemble_graph_hash_node)`）的 `recal_table_mem` 分配 `new_node->key` 并 `memcpy(key, keylen)`。当组装器回退到长 kmer（`k=65`）或 BAM 含 `> 56` 字节长 `QNAME` 时立即发生堆块写越界，破坏红黑树与哈希桶指针；同时 `new_node_memcpy` 会把刚拷好的 `key` 重新覆盖回悬空指针，且 `memcmp` 缺少 `keylen` 校验、`SEQ_GRAPH` 误传 `equal_func = (void*)1`。
   - **修复**：新增按真实字节数对齐分配的字符串竞技场 `hc_assemble_mem_Read`（随 `hc_apply_reset` 零碎片复用），在 `new_node_memcpy` 之后接管深拷贝，补齐 `keylen` 校验与空 `equal_func`。
2. **彻底补齐 Dijkstra 与组装器全部内存池泄漏点**
   - 除 v1 修复的 `reset_tree` 外，进一步修复每次组装必漏的 `reset_ref` 重复参考单倍型节点泄漏、`add_result` 提前返回泄漏、`call >= 128` 截断泄漏、`seq_path_finder` CIGAR 失败路径泄漏，以及 `ReadsFilterIterator` / `ReadsDownsampleIterator` 流包装器析构泄漏（LeakSanitizer 全程 **0 bytes leaked**）。
3. **修复 `AssembleResult` 析构摧毁全局分配器与空指针解引用**
   - 修复 `~AssembleResult()` 在外部传入内存池时误 `delete std::pmr::new_delete_resource()` 的致命 UB，以及 `create_one_assemble_result` 对 `nullptr` 调用 Placement New。
4. **修复 PairHMM SIMD 越界读与 32 字节未对齐访问 UB**
   - 修复 `pairhmm_inter.cpp` 对短 read / 短单倍型越界读取 `rs[j]`、`hap[j]`，以及 `roDV_schedule.cpp` 从内存池分配 `TestCase` 未按 32/64 字节对齐触发的 UBSan 错误。
5. **修复 ActiveRegion / Writer / BQSR / CLI 多处崩溃、死锁与数据竞争**
   - 修复空 BAM（0 reads）或全过滤目标区间下 `ActiveMainThread` 空 `vector::back()` 越界段错误与完成信号死锁；为 `m_reads_buffer` 补齐互斥锁保护；修复 `ringBufferHistStorage` 环形直方图容量不足 1024 时的按位与越界。
   - 修复 `ReferenceManager` 500 bp vs 600 bp 未初始化填充及 2 GB 以上染色体 `int` 溢出；修复 `RegionManager` `1 / 16 == 0` 整除与 `malloc`/`delete` 混用。
   - 修复 `RingMemPool` 并发指针竞争、未初始化槽位与越界访问；修复 BQSR 遇到标准 GATK `"I"`/`"D"` 表行报错、全低质量 read `uint32_t(-1)` 42 亿次循环卡死、>256 bp read 栈溢出、反向链 `'N'` 碱基破坏及 `key[2] == -1` 堆下溢。
   - 修复 `--help` / `--version` / 非法参数退出时 `~RovacaTool()` 空指针段错误；修复多 `@RG` 中部分缺 `SM` 时推入多样本名的错误；修复 `Writer` 临时落盘文件名缺少 PID 导致并发任务互踩及 `last_id_back_` 跨线程竞争；补齐 `rovaca_signal_handler.h` 异步信号安全性与 `inline` 定义；支持多文件 `-I` 全部开启 CRAM 解码与 64 位超长染色体（>2^31 bp）GVCF `END` 输出。

---

## 快速使用

```bash
# 标准 VCF 模式（日常 WGS/WES SNP + Indel 检测）
rovaca HaplotypeCaller \
  -I sample.bam -R ref.fa -O sample.vcf.gz \
  --dbsnp dbsnp.vcf.gz \
  --nthreads 8

# GVCF 模式（用于多样本联合分型 Cohort Calling）
rovaca HaplotypeCaller \
  -I sample.cram -R ref.fa -O sample.g.vcf.gz \
  --emit-ref-confidence GVCF \
  --nthreads 8
```

常用可选参数：
- `-L targets.bed`：指定区间 BED（自动支持注释头、乱序及重叠区间合并）或单区间字符串（如 `chr1:1000-5000`）。
- `--ploidy N`：样本倍性（`1-20`，默认 `2`）。
- `--bqsr-recal-table recal.table`：在线应用 GATK BaseRecalibrator 校准表，省去单独写出重校准 BAM 的磁盘与时间开销。
- `--minimum-mapping-quality N`：最低比对质量过滤阈值（默认 `20`）。
- `--heterozygosity` / `--indel-heterozygosity`：SNP / Indel 杂合度先验（默认 `0.001` / `0.000125`）。
- `--sample-name NAME`：显式覆盖输出 VCF 样本名。
- `--index=false`：跳过进程内 `.tbi`/`.csi` 索引构建以进一步节省内存。

---

## 编译指南

### 1. 单文件全静态构建（推荐生产部署，免 root、无动态库与 glibc 版本依赖）

```bash
bash build_static.sh
# 产物：build/bin/rovaca（单文件全静态可执行程序，支持 x86-64 AVX2 / AVX-512）
```

### 2. 常规动态构建 / Sanitizer 调试构建

```bash
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make -j$(nproc)

# 开启 AddressSanitizer + UndefinedBehaviorSanitizer：
cmake -DENABLE_ASAN=ON ..
make -j$(nproc)
```

---

## 致谢与协议

- 上游基础仓库：[Schaudge/Rovaca](https://github.com/Schaudge/Rovaca) / [ZephyRoy/Rovaca](https://github.com/ZephyRoy/Rovaca)（MIT License）
- 第一版内存优化基础：[xiekunwhy/Rovaca-fix](https://github.com/xiekunwhy/Rovaca-fix)
- 协议：MIT License
