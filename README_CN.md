# Rovaca 1.2.0 中文说明

> English version: [README.md](README.md)

Rovaca 是 **GATK HaplotypeCaller** 核心生殖系 SNP 与 Indel 检测流程的原生 C++ 实现。当前 1.2.0 版本以 [Schaudge/Rovaca](https://github.com/Schaudge/Rovaca) 为基础，系统修复了正确性、内存安全、超大基因组兼容和部署可靠性问题，面向科研生产环境中的 WGS/WES 变异检测。

当前版本支持单样本 **VCF/GVCF** 输出，可接入下游 **CombineGVCFs + GenotypeGVCFs** 多样本联合分型流程，并提供免 root、免 Java、免动态库的 x86-64 Linux 全静态可执行文件。

## 与原始 Rovaca 相比的修复和新增能力

原始实现通过 SIMD 获得了明显的速度优势，但在真实复杂数据上可能出现内存耗尽、崩溃或错误结果。当前 1.2.0 直接汇总最终修复，不按中间版本罗列修改历史。

### 变异检测正确性

- 修复 Dijkstra 路径节点逐 region 泄漏、组装图哈希生命周期错误、内存池所有权错误及多处未定义行为。
- 修正 STR/Indel 左对齐、单倍型 CIGAR 首尾 Deletion 恢复及 `D` 在 `I` 前的规范顺序。
- 修正重叠双端 reads 跨越 Deletion 时的质量调整，使其符合 GATK 的处理逻辑。
- 修正基因型先验的 log10 换算、mapping quality 参数传递、物理定相倍性限制，以及多倍体和多组分基因型的似然计算。
- 新增完整 256 项碱基转换表，支持 BAM `=` 和 IUPAC 简并碱基，避免越界访问及把简并碱基错误转换为 A。
- 修正多等位似然、基因型表构建和基于似然的等位基因剪枝，并保留位点元数据。
- 启动日志同时打印 mapping quality 和 base quality 阈值，避免两类参数混淆。

### 内存边界与并发安全

- 修复组装路径节点及其他资源泄漏导致的内存随运行时间持续增长问题。
- 降低队列容量，为 Writer 乱序积压设置边界；`--write-tmp=true` 默认允许将结果溢写到临时文件。
- 修正溢写计数、回读、重复 region 检查和临时文件清理；溢写失败不再静默丢失变异记录。
- 加固 region、reader、writer 生命周期同步，异常退出时先通知并等待工作线程结束。
- 索引写入、BGZF 关闭和磁盘写入失败均会返回非零状态，不再把截断结果当作成功结果。

### 输入输出与超大基因组

- 支持 BAM **CSI 索引输入**，以及通过现有 `-R` 参考序列解码的 **CRAM/CRAI 输入**。
- 对超过 TBI 上限（2^29 bp）的染色体自动创建 **CSI 输出索引**，普通染色体仍使用 TBI。
- 将组装、裁剪、物理定相和 GVCF `POS`/`END` 所需坐标升级为 64 位；`<NON_REF>` 参考块直接按 64 位坐标格式化，绕过 `bcf1_t` 的 32 位 `INFO/END` 限制。
- 兼容缺少 `@RG` 或 `SM` 的 BAM，样本名默认按 `SM` → `ID` → 输入文件名解析，也可通过 `--sample-name` 指定。

### 多倍体与分型参数

- `--ploidy 1..20` 已贯通似然计算、活性区域评估、GVCF 参考块、GT 和 PL 输出。
- 新增 `--max-genotype-count` 和 `--max-alternate-alleles`，限制复杂位点的基因型组合增长。
- 新增 `--heterozygosity`、`--indel-heterozygosity` 和 `--sample-name` 参数。
- 新增 `--minimum-mapping-quality`（默认 20），并在 reads 过滤和参考置信度 pileup 中统一应用。

### 构建、诊断与测试

- 新增 `build_static.sh`，生成不依赖 Java、Conda 或动态库的单一全静态可执行文件。
- 新增周期性 RSS、Writer 积压和溢写日志，便于监控大型任务。
- 新增自包含回归测试，覆盖 >2 GB 坐标、CSI 查询、复杂 CIGAR/IUPAC、STR、多倍体剪枝、空 BAM 和参数校验。

## 与 GATK 4.6.0.0 的对照结果

### 匿名化植物重测序队列

使用 **5 个植物重测序样本、5 个区间共 18 Mb**进行对照，最高样本深度约 20×。双方 mapping quality 均为 20，base quality 阈值均为 18。比较采用 `QUAL >= 30`，并在统计前统一 ALT 重排和等价的缺失 GT 表示。

| 流程 | SNP F1 | SNP GT 一致率 | Indel F1 | Indel GT 一致率 |
|---|---:|---:|---:|---:|
| 单样本 GVCF | **99.9971%** | **99.9804%** | **99.9918%** | **99.9642%** |
| CombineGVCFs + GenotypeGVCFs | **99.9975%** | **99.9900%** | **99.9798%** | **99.9649%** |

五样本 CombineGVCFs + GenotypeGVCFs 的具体计数：

- SNP：TP=218,528，FP=3，FN=8。
- Indel：TP=42,109，FP=2，FN=15。
- 部分剩余 Indel 差异只是 QUAL=30 比较边界附近的差别，并非不同的生物学等位基因。

这些数字以 **GATK 作为参照实现，而不是独立生物学真值集**，证明的是该队列上的高度一致性，不代表所有场景或临床级别完全等价。

### 超大基因组稳定性

在一个包含超过 512 Mb 染色体的大型植物基因组上，40 线程约 11.6 小时完成 103 条 contig。RSS 初期约 30 GB，随后随 contig 完成而下降，没有持续线性增长直至 OOM。Writer 共将 3,459 个乱序结果溢写到临时文件，最终完成输出和索引，未发生段错误或 OOM 中止。

实际内存仍取决于线程数、测序深度、组装复杂度和输出量，不能据此推导所有任务的固定内存上限。

### 自动化验证

最终静态二进制已通过仓库自带回归测试：

- 超过 `INT32_MAX` 的 64 位 GVCF `END` 和物理定相 `PS`；
- 2.5 Gbp 测试染色体的 CSI 创建和查询；
- STR 左对齐、跨越缺失、复杂 CIGAR、IUPAC 碱基和长 reads 名称；
- 六倍体等位基因剪枝及 dbSNP ID 保留；
- 空 BAM GVCF、索引完整性、溢写清理和参数校验。

## 与 GATK HaplotypeCaller 的对比

| 方面 | 原始 Rovaca | 当前 Rovaca 1.2.0 | GATK 4.6 HaplotypeCaller |
|---|---|---|---|
| 实现 | 原生 C++/SIMD | 加固后的原生 C++/SIMD | Java 配合原生加速 |
| 内存行为 | 可持续增长直至 OOM | 有界 Writer 积压、溢写和泄漏修复 | JVM 堆与原生内存 |
| BAM/CRAM/CSI | 支持不完整 | BAM CSI、CRAM/CRAI、自动 TBI/CSI 输出 | 支持 |
| >2 GB 染色体 | 部分坐标链路不完整 | 64 位组装、定相和 GVCF 格式化 | 支持 |
| GVCF 队列流程 | 单样本输出 | 已验证 CombineGVCFs + GenotypeGVCFs | 原生流程 |
| 部署 | 需要编译环境和依赖库 | 单一全静态可执行文件 | Java 与 GATK 依赖 |
| 匿名化队列精度 | 未作为最终基线 | SNP/Indel 位点 F1 均超过 99.97% | 参照实现 |

Rovaca 保留了原生 C++/SIMD 的速度优势，但**不承诺固定加速倍数**。实际耗时取决于 CPU 指令集、线程数、深度、区域复杂度、区间划分和存储性能。当前 1.2.0 的首要目标是结果正确、资源有界和部署稳定，而不是针对某个基准场景换取速度数字。

## 安装

### 预编译可执行文件

从 [Releases](https://github.com/xiekunwhy/Rovaca-fix/releases) 下载 `rovaca`：

```bash
chmod +x rovaca
./rovaca --help
```

最终 1.2.0 二进制：

- 全静态、已 strip，大小 6,644,584 bytes；
- SHA256：`27e6364ed4df87a8c7626fda93693cbe4542ec662e57ea65b12d78e26648d377`；
- x86-64 Linux，内核 >= 3.2，CPU 支持 AVX2（推荐 AVX-512）；
- 无需 root、Java 或任何动态库。

### 源码构建

```bash
git clone https://github.com/xiekunwhy/Rovaca-fix.git
cd Rovaca-fix
bash build_static.sh
# 产物：build/bin/rovaca
```

构建脚本会将依赖下载到 `third_lib/static-deps`，无需 root。运行回归测试：

```bash
bash tests/run_regression.sh build/bin/rovaca
```

## 使用方法

### 普通 VCF

```bash
./rovaca HaplotypeCaller \
  -I sample.bam -R reference.fa -O sample.vcf.gz \
  --nthreads 8
```

### 单样本 GVCF

```bash
./rovaca HaplotypeCaller \
  -I sample.bam -R reference.fa -O sample.g.vcf.gz \
  --emit-ref-confidence GVCF \
  --minimum-mapping-quality 20 \
  --nthreads 8 \
  --write-tmp=true
```

默认 base quality 阈值为 18，与 GATK 默认值一致。如果 GATK 流程明确使用 `--min-base-quality-score 10`，Rovaca 也应使用 `-Q 10`。该参数与 `--minimum-mapping-quality` 是两类不同过滤条件，不要混淆。

### 与 GATK 的参数对应

| GATK | Rovaca 1.2.0 |
|---|---|
| `--native-pair-hmm-threads N` | `--nthreads N` |
| `-ERC GVCF` | `--emit-ref-confidence GVCF` |
| `--minimum-mapping-quality 20` | `--minimum-mapping-quality 20` |
| `--min-base-quality-score Q` | `-Q Q` |
| `-ploidy N` | `--ploidy N` |
| `--max-reads-per-alignment-start 50` | `--max-reads-depth 50`（默认值） |

无需设置 Java 堆大小或 `--smith-waterman FASTEST_AVAILABLE`，Rovaca 会自动选择可用的 AVX2/AVX-512 路径。

多样本队列可将单样本 GVCF 直接接入 **CombineGVCFs + GenotypeGVCFs**，无需使用 GenomicsDB。Writer 溢写临时文件位于输出 VCF 所在目录，成功后自动清理，因此输出目录必须可写并留有足够的临时空间。

## 适用范围与限制

- 当前版本实现 HaplotypeCaller 核心流程，不覆盖全部 GATK 参数。DRAGEN/DragSTR 专属行为、`-bamout`、`--alleles` 强制分型和线粒体专属模式不在本版本验证范围内。
- 极端复杂组装图、极低支持数等位基因和区间边界仍可能造成与 GATK 的差异。临床诊断等不能接受漏检单个复杂等位基因的场景，应使用独立方法复核。
- 活性区域上下文和区间切分方式可能影响结果。对照比较时，双方应保持相同过滤阈值；若要求严格复现，还应保持相同区间。
- 上述结果仅适用于所列匿名化队列、合成回归用例和超大基因组压力测试，不能替代针对本物种、深度分布和测序平台的独立真值验证。

## 开源协议

MIT License，与上游 Rovaca 项目一致。
