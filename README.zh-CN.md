# Gcluster v3

**以目标基因为中心的基因组侧翼区域分析、比较与可视化工具**

[English](README.md) | [简体中文](README.zh-CN.md)

![Version](https://img.shields.io/badge/version-2.0.0--alpha.20-blue) ![Platform](https://img.shields.io/badge/platform-Linux-lightgrey) ![License](https://img.shields.io/badge/source%20license-GPLv3-green)

Gcluster 用于从微生物基因组中识别目标基因（gene of interest，GOI），提取其上下游侧翼区域，推断同源蛋白家族，开展基因组侧翼区域结构比较，并生成适合论文发表的图形和交互式结果报告。本工具在原始 Gcluster（[Bioinformatics, 2020](https://doi.org/10.1093/bioinformatics/btaa212)）基础上扩展开发。本说明适用于 **Gcluster v3 alpha.20（内部版本号 `2.0.0-alpha.20`）**，目前为开发测试版本。

## 目录

- [功能概述](#功能概述)
- [软件安装](#软件安装)
- [输入数据](#输入数据)
- [快速开始](#快速开始)
- [基因组注释与目标基因识别](#基因组注释与目标基因识别)
- [同源蛋白家族分析](#同源蛋白家族分析)
- [宿主系统发育分析](#宿主系统发育分析)
- [侧翼区域类型与相似性分析](#侧翼区域类型与相似性分析)
- [功能注释](#功能注释)
- [可视化](#可视化)
- [已有结果复用与序列导出](#已有结果复用与序列导出)
- [结果文件说明](#结果文件说明)
- [本地 Web 界面](#本地-web-界面)
- [常见问题](#常见问题)
- [测试与引用](#测试与引用)

## 功能概述

```mermaid
flowchart TD
    A[基因组文件与目标基因参考序列] --> B[文件内容识别与 CDS 准备]
    B --> C[GOI 识别与侧翼区域提取]
    B --> G[全局同源蛋白家族分析]
    C --> L[局部同源蛋白家族分析]
    G --> P[全局家族信息映射至侧翼区域]
    C --> P
    L --> R[侧翼蛋白家族及基因组分布排序]
    P --> R
    G --> T[可选的共享核心基因筛选]
    T --> H[可选的宿主系统发育树]
    R --> S[GCT 类型及侧翼相似性分析]
    R --> F[可选的 ARG 和 VF 功能注释]
    S --> V[可视化及离线 HTML 报告]
    H --> V
    F --> V
```

- 支持 FASTA、GenBank 和内嵌序列的 GFF3，以及 gzip 压缩输入；根据文件内容而非扩展名识别格式。
- 默认优先使用已有 CDS 注释，无 CDS 注释时采用 Prodigal meta 模式预测。
- 支持局部和全局同源蛋白家族分析，包括不依赖数据库服务的 OrthoMCL、OrthoFinder3 等。
- 保留不同基因 ID 对应的相同蛋白序列，不因蛋白序列完全相同而删除基因组来源或拷贝信息。
- 统一依据侧翼蛋白家族在不同基因组中的分布数量进行家族排名、图例排序与高频家族着色。
- 支持 GCT 代表性侧翼区域、边界感知结构相似性、可选宿主系统发育树、耐药基因和毒力因子分析，以及 SVG/PNG/PDF 图形输出。
- 采用普通 TSV、FASTA、JSONL、Newick 等文件存储数据，无需 SQLite、MySQL 或 Redis 服务。

## 软件安装

### 安装环境

建议在 Linux 环境中使用，准备 Conda 和可正常运行的 Perl/Python。部分随附旧版工具二进制文件适用于 Linux x86-64；其他架构或依赖不兼容时需要自行替换。使用内置 pubAutoTree 时，建议安装路径和项目路径采用不含空格或 shell 特殊字符的 ASCII 路径。

解压源码包并进入 `Gcluster-v3` 目录后执行：

```bash
bash install.sh --dry-run
bash install.sh --solve-only
bash install.sh
conda activate gcluster2
perl Gcluster.pl --version
perl Gcluster.pl check
perl Gcluster.pl check --homology
```

预期版本：`2.0.0-alpha.20`。默认安装在名为 `gcluster2` 的 Conda 环境中，不安装到 base；包括核心分析工具、OrthoFinder、Roary、Panaroo、PanTA、Proteinortho、Prokka、R/tANI 依赖、Nextflow 和 BioPerl。`--dry-run` 预览安装方案，`--solve-only` 检查 Conda 依赖求解，建议正式安装前先运行。

| 安装命令 | 用途 |
|---|---|
| `bash install.sh --core` | 核心工具及 AMRG_TOOL 运行依赖 |
| `bash install.sh --profiles roary orthofinder` | 核心工具加指定软件 |
| `bash install.sh --profiles amrfinder` | 可选的 NCBI AMRFinderPlus |
| `bash install.sh --profiles sonicparanoid panacota gtdbtk` | 安装需要独立环境的可选工具 |
| `bash install.sh --all --solve-only` | 检查全部安装配置的依赖兼容性 |
| `bash install.sh --name my_gcluster` | 自定义主环境名称 |

### 软件路径及数据库配置

全部可执行程序及数据库路径由 `program_paths.conf` 集中管理。安装成功后安装器将更新对应路径，也可手动配置。例如：

```ini
DIAMOND=/path/to/bin/diamond
DIAMOND_MODE=direct
ORTHOFINDER=orthofinder
ORTHOFINDER_MODE=conda
ORTHOFINDER_ENV=gcluster2
```

GTDB-Tk 需要配置 `GTDBTK_DATA_PATH`；FastOMA 需要配置 `FASTOMA_WORKFLOW`、`FASTOMA_SPECIES_TREE` 和 `FASTOMA_OMAMER_DB`；外部工具适配器和 AMRFinderPlus 数据库也需要单独准备。

若使用 AMRFinderPlus，初始化数据库并在配置文件中设置 `AMRFINDER_DB`：

```bash
conda run -n gcluster2 amrfinder_update -d /path/to/AMRFinderPlus
perl Gcluster.pl check --functional --arg-tool amrfinder
```

详细安装策略见 [INSTALLATION_ALPHA14.md](docs/INSTALLATION_ALPHA14.md)。能够运行 Gcluster 主程序并不代表所有可选工具及数据库均已安装成功。

## 输入数据

| 参数 | 输入要求 |
|---|---|
| `-d` / `--genomes` | 基因组文件目录，通常每个文件代表一个基因组，可含多个 contig |
| `-db` / `--query` | 目标基因参考 FASTA，可包含多个同源参考序列 |
| `--query-type` | `auto`（默认）、`protein`、`nt` |
| `--target-map` | 可选 TSV，参考序列 ID 到目标家族的映射 |
| `--metadata` | 可选 TSV，名称、分类学、生境及谱系信息 |
| `--accessions`、`--taxon` | 可选的 GenomicDB 输入方式，需要配置本地资源 |
| `-o` / `--out` | 输出目录；独立分析建议采用不同目录 |
| `-t` / `--threads` | 外部分析工具最大线程数，默认取 CPU 数和 16 的较小值 |

目标蛋白 FASTA 格式示例：

```fasta
>aioB_reference
MKKLAVALAA
```

上述短序列仅演示格式，不是实际分析所需的有效参考蛋白。正式分析应使用经过核实的完整目标基因序列。源码包中包含 `tests/aioB.fasta` 和 `tests/gbk/` 示例数据。

支持同一目录中混合 GenBank 和 FASTA，文件可以没有扩展名；GFF3 必须内嵌基因组序列。核苷酸参考序列在自动判断可能存在歧义时，可明确设置 `--query-type nt`。不要将多个不相关的基因组拼接到同一个输入文件中。

## 快速开始

### 方式一：OrthoMCL 局部同源蛋白分析

```bash
perl Gcluster.pl run \
  -d tests/gbk -db tests/aioB.fasta \
  --cluster-tool orthomcl --cluster-scope local \
  --sort similarity --legend-function \
  -t 30 -o result_local
```

默认采用 DIAMOND 加速 OrthoMCL 的蛋白比对，直接对目标基因及其侧翼蛋白进行聚类，不需要计算整个基因组的蛋白家族。

### 方式二：OrthoFinder3 全局分析及 pubAutoTree 共享核心基因构树

```bash
perl Gcluster.pl run \
  -d tests/gbk -db tests/aioB.fasta \
  --cluster-tool orthofinder3 --cluster-scope global \
  --orthofinder-mode mcl \
  --tree pubautotree --pubautotree-method core \
  --tree-family-source shared --core-percent 95 \
  --sort phylogeny --legend-function \
  -t 30 -o result_global
```

上述是两种独立分析方案，并非顺序执行的两个步骤。未指定 `--cluster-tool` 时默认 MMseqs2；未指定 `--tree` 时默认不构建宿主系统发育树。分析完成后，优先打开输出目录中的 `10_Report/index.html`。

## 基因组注释与目标基因识别

### 基因组预处理及注释参数

| 参数 | 默认值 | 说明 |
|---|---|---|
| `--annotation-mode` | `auto` | `auto` 优先使用已有注释；`prodigal` 强制重新预测；`fill-missing` 仅补充无 CDS contig |
| `--prodigal-mode` | `meta` | `meta` 或 `single`，仅控制需要预测时的模式 |
| `--genetic-code` | 11 | NCBI 遗传密码表 |
| `--include-rna` | 关闭 | 保留已有 RNA 注释用于区域分析，不参与蛋白聚类 |

`auto` 模式以整个输入基因组为单位判断是否具有 CDS：只要存在已有 CDS 注释，默认直接使用这些注释，不针对其余未注释 contig 单独运行 Prodigal。若已有 CDS 缺少 translation，则尽可能根据已注释坐标翻译。无 CDS 的 GenBank/GFF3 或 FASTA 使用 Prodigal。若需统一重新预测所有输入基因组，在 `run` 中加入：

```bash
--annotation-mode prodigal --prodigal-mode meta
```

注意：修改 `--prodigal-mode` 本身不会强制覆盖已有注释。注释来源记录在 `01_Genomes/annotation_provenance.tsv`。改变注释策略须重新执行 `run`。

### 目标基因搜索参数

| 参数 | 默认值 | 说明 |
|---|---|---|
| `--search-tool` | `diamond` | 目标搜索使用 `diamond` 或 `blastp`；`exact` 仅测试 |
| `--identity` | 40 | 最小一致性，百分比 |
| `--query-coverage` | 80 | 最小参考序列覆盖度，百分比 |
| `--subject-coverage` | 80 | 最小候选序列覆盖度，百分比 |
| `--partial-coverage` | 30 | 部分命中最低覆盖度，百分比 |
| `--evalue` | 1e-10 | GOI 搜索阈值，与蛋白家族聚类 E-value 独立 |
| `--hit-mode` | `all` | `all`、`best`、`unique`，控制用于区域提取的有效命中 |
| `--no-rescue` | 默认开启 rescue | 关闭核苷酸补救搜索 |
| `--hmm`、`--hmm-evalue` | 未设置、1e-5 | 可选 HMM 验证 |
| `--negative-reference`、`--negative-score-ratio` | 未设置、1.0 | 可选竞争参考序列证据 |
| `--erast-advisory` | 关闭 | 可选 ERAST 辅助证据，不是蛋白家族聚类工具 |

### 侧翼区域提取

默认 `--flank-genes 15`，即以 GOI 为中心向上游和下游分别提取最多 15 个基因。可根据实际需要选择以下一种方式：

```bash
--flank-genes 10
--upstream-genes 5 --downstream-genes 15
--flank-bp 10000
--upstream-bp 5000 --downstream-bp 15000
```

不要混合使用显式上下游基因数量和碱基长度模式。目标基因位于 contig 边界时，可能只能提取部分侧翼区域；无法观察到的区域不能直接判定为基因真实缺失。

## 同源蛋白家族分析

### Local 和 Global 模式

| 工具（`--cluster-tool`） | `auto` 实际范围 | 支持范围 |
|---|---|---|
| `mmseqs2`（默认）、`linclust` | local | local / global |
| `orthomcl`、`diamond-mcl` | local | local / global |
| `orthofinder3`、`proteinortho` | global | 仅 global |
| `roary`、`panaroo`、`panta` | global | 仅 global |
| `sonicparanoid`、`fastoma`、`panacota` | global | 仅 global |
| `external`、`import` | local | local / global |
| `exact`（仅测试） | local | local / global |

- `--cluster-scope local`：直接聚类提取区域中的 GOI 和侧翼蛋白。
- `--cluster-scope global`：聚类所有有效基因组的蛋白，再将全局家族结果映射到侧翼区域。
- `--cluster-scope auto`：按照上述表格自动选择范围；不支持的显式组合将报错，而不是悄悄切换。

PanACoTA 和 `external` 需要配置外部适配器；FastOMA 需要工作流及模型资源；`import` 模式需通过 `--family-file` 提供正确的基因 ID 与家族映射。

程序运行时将明确输出请求范围、实际分析范围、蛋白数量及序列保留策略。实际信息见 `04_Gene_Families/homology_analysis_summary.json` 和 `family_engine_parameters.json`。

### 蛋白序列保留规则

对于 Local 和 Global，具有不同基因 ID 但氨基酸序列完全一致的蛋白均予以保留。同一基因组中的不同蛋白拷贝也不能因为序列相同而合并。只有同一个基因 ID 因重叠侧翼区域被重复提取时才去除重复记录。

OrthoMCL 将每个输入基因组的蛋白单独组织为一个 proteome/taxon，保留基因 ID 和来源。不同菌株即使具有相同物种名，目前仍被作为独立 taxon，而非自动合并为物种级蛋白质组。此设计适用于基因组/菌株层面的比较。Local 和 Global 的家族成员构成可能不同，不能假定两种范围的聚类结果完全相同。

### 聚类参数及默认值

| 参数 | 默认值及说明 |
|---|---|
| `--orthomcl-search` | `diamond`（sensitive，多线程）；可选择 `blastp` |
| `--orthomcl-cutoff` | `1e-5,0,50,0`；依次为 E-value、identity%、较短蛋白 coverage%、旧版比对长度字段（原始图构建算法未应用最后一项） |
| `--inflation` | 1.5，适用于相关 MCL 流程 |
| `--orthofinder-mode` | `phylogenetic`；`mcl` 仅执行初始 orthogroups（`-og`） |
| `--family-identity`、`--family-coverage` | 默认不指定，适用工具使用自身安装版本默认值；不用于 OrthoMCL |
| `--family-evalue` | 自定义 DIAMOND+MCL E-value，默认 1e-5 |
| `--family-file` | 家族映射导入文件 |

自定义 DIAMOND+MCL 流程默认 identity 50%、双向 coverage 70%、E-value 1e-5。Panaroo 使用必需的 strict 清洗模式，PanTA 使用基因组准备的遗传密码表。其他原生工具默认阈值以实际安装版本为准，外部适配器自行控制参数。

OrthoMCL 默认 DIAMOND 与 MCL 可使用 `-t` 指定的线程数；BLASTP 使用有限并行任务及线程分配；原始 Perl 图构建步骤仍为串行。DIAMOND 与 BLASTP 的比对及聚类结果不保证完全相同。

使用传统 BLASTP：

```bash
perl Gcluster.pl run -d tests/gbk -db tests/aioB.fasta \
  --cluster-tool orthomcl --cluster-scope local \
  --orthomcl-search blastp -t 30 -o result_blastp
```

### 家族编号与侧翼家族排名

原始 HGF 编号按照聚类输入范围内不同基因组数量降序分配；相同时使用蛋白数、最小基因 ID 确定排序。最终绘图额外计算独立 `flank_rank`，规则如下：

1. 基于全部已提取区域（包括不完整区域），统计每个非中心侧翼家族出现的不同基因组数量。
2. 同一基因组中的多个基因拷贝和多个区域只计为一个基因组；数量相同时按原始家族 ID 排序。
3. 仅有中心 GOI 或未分配家族的特征不进入普通侧翼家族排名；GOI 家族若具有非中心成员，则该部分参与排名。
4. 排名独立于分页、代表性区域选择、图例和颜色阈值，Local/Global 均使用相同规则，不改变全局家族编号及成员。

## 宿主系统发育分析

| `--tree` | 功能 |
|---|---|
| `none` | 不构建宿主树，默认 |
| `core`、`iqtree2` | 内置核心基因 IQ-TREE2 构树 |
| `pubautotree` | 调用内置 pubAutoTree，选择 `--pubautotree-method core`、`marker` 或 `tani` |
| `import` | `--tree-file` 导入 Newick 宿主树 |
| `similarity` | 侧翼区域相似性树，不是宿主系统发育树 |
| `marker`、`ani` | 旧版 marker/tANI 兼容选项 |

### 全局家族共享与核心基因构树

`--tree-family-source` 支持 `auto`（默认，满足条件复用，否则独立全局聚类）、`shared`（强制复用兼容的全局家族）和 `independent`（独立推断全局家族）。`--tree-cluster-tool auto` 采用当前兼容家族工具。`--core-percent 95` 定义单拷贝核心家族的最低占有率，分母为所有有效基因组，包括无 GOI 的基因组。局部家族结果本身不能用于全基因组核心基因筛选。

共享核心基因流程由 Gcluster 负责筛选单拷贝家族并准备拼接比对，传给 pubAutoTree 下游流程，不重复注释和同源聚类。使用 OrthoFinder3 时，可设置 `--orthofinder-mode mcl` 避免额外执行 OrthoFinder 自身系统发育推断。检查 `05_Phylogeny/tree_family_provenance.json` 是否记录 `shared_global`，结合实际比对和日志确认构树方法。

| 参数 | 可选值或默认值 |
|---|---|
| `--tree-sequence` | `protein`（profile 默认） / `nucleotide` |
| `--tree-sites` | `all`（profile 默认） / `snp`（核苷酸） |
| `--tree-recombination` | `none` / `clonalframeml`（核苷酸） |
| `--tree-alignment` | `muscle` / `mafft` / `codon`（核苷酸） |
| `--tree-model` | 指定模型或 `auto` |
| `--tree-model-selection` | `custom`、`modelfinder`、`modeltest-ng`、`jmodeltest`、`prottest`、`jmodeltest-prottest`，须匹配比对类型 |
| `--tree-display` | `original` / `filtered` |
| `--tree-taxonomy`、`--tree-marker-infer` | `yes` / `no` |
| `--native-tree-sequence` | `protein` / `nucleotide` |
| `--native-tree-alignment` | `mafft`（默认） / `muscle` / `codon` |
| `--native-tree-model` | 默认 `MFP` |
| `--native-tree-bootstrap` | 0 或 >=1000，默认 0 |

marker 方法需要 GTDB-Tk 参考数据库；tANI 属于基于 ANI 的距离分析，而非核心基因最大似然树。两者不采用上述核心基因家族共享方式。详见 [ALPHA8.md](docs/ALPHA8.md) 和 [ALPHA9.md](docs/ALPHA9.md)。

## 侧翼区域类型与相似性分析

GCT（genomic context type）表示基因组侧翼区域类型。默认比较全部 GCT 的代表性区域，包括部分缺失的区域。结构相似性比较采用边界感知策略，避免把未观察到的侧翼直接作为真实缺失处理。

| `--similarity-method` | 定义 |
|---|---|
| `dice`、`1`–`6` | 同源家族组成相似性，保留旧版公式 |
| `7`–`9` | 基因排列顺序、方向或邻接关系 |
| `structure`、`10`（默认） | 结合 Dice、有方向 LCS 和邻接关系的综合相似性 |
| `nucleotide` | 全局 DNA 编辑距离相似性，不等同于 BLAST identity 或 ANI |
| `protein` | 共享蛋白家族内实际氨基酸序列的最大权重一对一匹配 |
| `hybrid` | 结构相似性与核苷酸相似性的平均值 |

重新计算全部 GCT 代表区域的相似性：

```bash
perl Gcluster.pl similarity -o result_local \
  --similarity-scope representatives \
  --similarity-method structure --similarity-order mean \
  --similarity-output full --sort similarity
```

| 参数 | 默认值或说明 |
|---|---|
| `--similarity-scope` | `representatives`（默认）；`complete-regions` 为旧版仅完整区域模式 |
| `--similarity-order` | `mean`（默认，平均相似性降序）；`cluster` 为平均连接层次聚类叶序 |
| `--similarity-statistics` | `composition,structure`；也可 `all`、`selected` 或逗号分隔的指标 |
| `--similarity-output` | `auto`；`full` 要求精确矩阵；`summary` 不输出矩阵 |
| `--max-similarity-types` | 1500 |
| `--max-matrix-regions` | 2000 |
| `--similarity-samples` | 100000 |
| `--max-sequence-types` | 200 |
| `--sequence-samples` | 2000 |
| `--seed` | 42 |

例如 186 种 GCT 在允许精确计算的条件下共有 17,205 个非重复两两比较组合。大规模项目可能触发抽样或需要提高上限，序列相似性计算成本更高。检查 `06_Similarity/region_similarity_summary.tsv`、`region_similarity_representatives.tsv`、`region_similarity_per_type.tsv`、`region_similarity_order.tsv` 和可选 `matrix_*.tsv` / `context_tree_*.nwk`。

侧翼区域相似性树反映区域组成或结构相似性，不能作为宿主基因组进化树。公式见 [ALPHA6.md](docs/ALPHA6.md)，其中旧版完整区域限制已由 [ALPHA15.md](docs/ALPHA15.md) 的新 GCT 策略更新。

## 功能注释

```bash
perl Gcluster.pl run -d tests/gbk -db tests/aioB.fasta \
  --functional-annotation all --arg-tool amrg \
  --functional-scope local --functional-extract-fasta \
  --legend-function -t 30 -o result_function
```

`--functional-annotation none|arg|vf|all` 分别表示不分析、耐药基因、毒力因子及两者，默认 `none`。ARG 默认采用内置 AMRG_TOOL，也可使用 `--arg-tool amrfinder` 调用可选的 AMRFinderPlus；VF 采用 AMRG_TOOL。`--functional-scope local|global` 独立于聚类范围，控制分析侧翼 CDS 还是全部已准备 CDS。`--amrg-arg-cutoff` 默认 `1e-5,90,90,30`，`--amrg-vf-cutoff` 默认 `1e-5,70,90,30`，依次为 E-value、一致性、覆盖度及最小比对长度。当前不包含金属抗性基因（MRG）分析。

功能注释直接复用已有 CDS，不重复基因预测；其结果是数据库或注释证据，不代表实验验证的功能。若需要产生新 ARG/VF 证据，应重新运行分析，而不是仅重绘。详见 [FUNCTIONAL_BACKENDS.md](docs/FUNCTIONAL_BACKENDS.md)。

## 可视化

### 侧翼区域展示与排序

```bash
# 全部侧翼区域，每个区域单独展示
perl Gcluster.pl plot -o result_local --display-mode all --page-size 100

# 全部 GCT 代表性区域，按相似性排序
perl Gcluster.pl plot -o result_local --display-mode representatives \
  --gct-limit 0 --sort similarity --page-size 25

# 仅展示丰度最高的前 30 种 GCT 代表区域
perl Gcluster.pl plot -o result_local --display-mode top --display-top 30 --sort frequency
```

| 参数 | 可选值或说明 |
|---|---|
| `--display-mode` | `auto`（默认）、`all`、`representatives`、`top` |
| `--display-top` | 默认 20，仅用于 `top` 模式 |
| `--gct-limit` | 默认 50；0 表示独立 GCT 概览图展示全部类型 |
| `--sort` | `auto`、`genome`、`phylogeny`、`similarity`、`frequency`、`reference`、`custom` |
| `--reference-region`、`--custom-order` | 参考区域 ID 或自定义区域排序文件（每行一个 ID） |
| `--collapse` | `auto`、`none`、`composition`、`structure`、`sequence`、`approximate` |
| `--collapse-threshold` | 默认 0.95，用于近似合并 |
| `--page-size` | 默认每页 100 行 |
| `--similarity-tree-display` | `representatives`（默认）或 `all` |

`--sort auto` 优先使用宿主树，没有宿主树则采用基因组排序（侧翼相似性树模式采用相似性排序）。`--sort phylogeny` 不可与 `--display-mode representatives/top` 组合。主图与独立 GCT 概览图的数量控制互相独立，显示合并不改变真实 GCT 丰度及家族定义。

### 家族着色与图例功能展示

```bash
perl Gcluster.pl plot -o result_local \
  --color-mode distinct --color-strategy frequency \
  --color-selection top --max-colored-families 30 \
  --color-frequency-unit genome --legend all --legend-function \
  --figure-formats svg,png,pdf
```

| 参数 | 可选值或默认值 |
|---|---|
| `--color-mode` | `distinct`（默认）、`palette`、`auto`、`custom`、`none`、`colorblind` |
| `--color-strategy` | `frequency`（默认）、`adjacency` |
| `--color-selection` | `auto`（默认）、`all`、`threshold`、`top`、`custom`、`none` |
| `--max-colored-families` | 配置默认 30；0 表示不限制（auto 策略除外） |
| `--min-color-gene-count` | 默认 2，按不同侧翼基因 ID 计数 |
| `--min-color-region-count`、`--min-color-genome-count` | 默认 0 |
| `--min-color-region-percent`、`--min-color-genome-percent`、`--min-family-color-frequency` | 默认 0 |
| `--color-frequency-unit` | `genome`（默认）、`region`、`all-genomes` |
| `--genome-frequency-denominator` | `represented`（默认，有提取区域的基因组）或 `all`（全部有效基因组） |
| `--color-singletons` | 默认关闭；开启后允许单基因侧翼家族着色 |
| `--highlight-genes`、`--highlight-families` | 逗号分隔的精确名称或 ID |
| `--family-colors`、`--palette`、`--color-config` | 自定义家族颜色 TSV、RGB 色库或样式配置 |
| `--legend` | `all`（默认，嵌入及独立图例）、`separate`、`none` |
| `--legend-label` | `counts`（默认）、`family`、`gene`、`product` |
| `--legend-function` / `--no-legend-function` | 展示 / 隐藏家族功能，默认关闭 |
| `--figure-formats` | 默认 `svg`；可指定 `svg,png,pdf`，PNG/PDF 需要可选 CairoSVG |

默认 `distinct` 使用高感知区分度配色，GOI 中心基因采用独立红色，未着色/单成员家族及未分配特征采用中性色。普通自动着色上限可调，多项筛选阈值按 AND 执行；显式颜色和高亮家族优先。家族过多时不能保证每种颜色均可肉眼区分。图形样式配置为 `config/figures/figure_colors.conf`。

`--legend-function` 开启后，优先使用已有具体 ARG/VF 参考功能标签，否则根据侧翼家族成员的有效 CDS product 推断代表性描述，必要时使用 gene 或一般注释。开启后，未着色及单成员家族也将逐个列出，图例可能变长。代表性描述不等同于经实验证实的生化功能；支持信息见 `09_Figures/family_functions.tsv`。图例仍按照侧翼基因组分布排名排列。关闭功能展示：

```bash
perl Gcluster.pl plot -o result_local --no-legend-function
```

## 已有结果复用与序列导出

| 子命令 | 功能 |
|---|---|
| `run` | 从输入开始执行完整流程 |
| `recluster` | 复用基因组准备、GOI 及区域结果，重新推断家族并更新依赖的统计和图形 |
| `similarity` | 重新计算相似性并更新相关图形 |
| `plot` | 复用已有结果，仅重新绘图 |
| `export` | 导出指定已有序列 |
| `check` | 检查软件依赖 |
| `serve` | 启动本地 Web 服务 |

请保留完整项目目录，特别是 `00_Project/tables/` 及 `parameters.json`，不要只保留图片。重新分析或绘图将更新对应结果目录，建议先备份。改变基因组注释、目标基因或区域提取参数需要重新 `run`。

```bash
# 不重复基因预测和侧翼提取，切换为 MMseqs2
perl Gcluster.pl recluster -o result_local \
  --cluster-tool mmseqs2 --cluster-scope local \
  --family-native-defaults -t 30

# 单独重新计算蛋白序列相似性
perl Gcluster.pl similarity -o result_local \
  --similarity-method protein --sort similarity

# 仅修改图例
perl Gcluster.pl plot -o result_local --legend-function
```

`--family-native-defaults` 重置先前保存的家族参数，再应用显式设置。改变全局家族成员后，依赖原全局家族的共享核心树不会自动重建；检查 `00_Project/recluster_tree_status.json`，若树已失效应重新 `run` 构树，不能将旧树作为新家族结果推断的树。单独重绘不会重新编号 HGF。

序列导出示例（ID 替换为结果中的实际编号）：

```bash
perl Gcluster.pl export -o result_local --gene GENE_ID --type faa --output gene.faa
perl Gcluster.pl export -o result_local --family HGF0000001 --type fna --output family.fna
perl Gcluster.pl export -o result_local --region R00000001 --type region --output context.fna
perl Gcluster.pl export -o result_local --gct GCT_ID --type region --output gct.fna
perl Gcluster.pl export -o result_local --genome G0000001 --type genome --output genome.fna
```

## 结果文件说明

| 目录 | 主要内容 |
|---|---|
| `00_Project/` | 运行参数、日志、内部工作表与来源记录 |
| `01_Genomes/` | 已准备的基因组、CDS、蛋白序列、注释来源与特征清单 |
| `02_Interested_Gene/` | GOI 命中、拷贝数、分布及序列 |
| `03_Genomic_Context/` | 侧翼区域坐标、基因与序列 |
| `04_Gene_Families/` | 家族成员、原生聚类结果、参数和基因组分布排名 |
| `05_Phylogeny/` | 可选宿主树、叶节点映射、核心基因及来源记录 |
| `06_Similarity/` | 相似性统计、排序、聚类树及可选矩阵 |
| `07_Context_Types/` | GCT 成员、结构签名及丰度 |
| `08_Statistics/` | 位置分布、共现、多样性及分层统计 |
| `09_Figures/` | 图形、图例、家族排名、颜色与功能描述 |
| `10_Report/` | 离线 HTML 报告，入口 `index.html` |
| `11_Functional_Annotation/` | 可选 ARG/VF 证据 |

根目录 `RESULTS.md` 与 `RESULTS.tsv` 列出实际生成的阶段。重点核查以下文件：

| 文件 | 用途 |
|---|---|
| `01_Genomes/annotation_provenance.tsv` | 核实注释来源、是否调用 Prodigal |
| `04_Gene_Families/homology_analysis_summary.json` | 核实实际 Local/Global 分析范围、聚类输入数及保留策略 |
| `04_Gene_Families/family_engine_parameters.json` | 聚类参数审计 |
| `04_Gene_Families/flank_family_genome_prevalence.tsv` | 侧翼排名、基因组数量及分母比例 |
| `04_Gene_Families/flank_family_members.tsv` | 非中心侧翼家族成员 |
| `05_Phylogeny/tree_family_provenance.json` | 核实核心基因是否共享全局家族（适用时） |
| `09_Figures/gene_family_colors.tsv` | 家族排名、颜色及功能 |
| `09_Figures/family_functions.tsv` | 家族功能描述及注释支持 |

具体生成哪些文件取决于启用的分析选项；单独重绘时侧翼排名表重新生成在 `09_Figures/`，不改动原始全局家族成员。

## 本地 Web 界面

```bash
perl Gcluster.pl serve --jobs jobs --host 127.0.0.1 --port 8080 --threads 16
```

本机浏览器打开 `http://127.0.0.1:8080`，Web 表单支持分析工具、聚类范围及家族功能图例等选项。默认上传上限为 512 MiB，排队/运行任务上限为 8，可通过 `--max-upload-mb` 和 `--max-queued-jobs` 调整。当前仅面向可信用户；公网部署前需额外实施身份验证、资源限制和安全审核。

## 常见问题

| 问题 | 处理方法 |
|---|---|
| 软件依赖缺失 | 激活对应环境，检查 `program_paths.conf` 并执行 `check --homology` |
| Prodigal 短序列错误 | 使用默认 `meta` 和 `auto`，检查注释来源，必要时重新运行 |
| 不清楚使用全局还是局部聚类 | 查看运行范围摘要或显式指定 `--cluster-scope` |
| 无法共享核心基因家族 | 选择支持全局的工具并指定 global，或改用 auto/independent |
| 侧翼区域显示 partial | 检查 GOI 及 contig 边界，不能把未测到的区域当作真实缺失 |
| 未显示全部 GCT | 设置 `--display-mode representatives --gct-limit 0`，检查分页及相似性计算上限 |
| plot 不允许修改相似性方法 | 使用 `similarity` 子命令 |
| PNG/PDF 未生成 | 检查 CairoSVG 和转换日志，SVG 为原生输出 |
| 图例过长 | 使用 `--no-legend-function` 或 `--legend separate`，按需限制自动着色 |
| 旧项目缺少内部工作文件 | 恢复完整项目或重新执行 `run` |

查询所有命令行选项：

```bash
perl Gcluster.pl --help
perl Gcluster.pl run --help
perl Gcluster.pl recluster --help
perl Gcluster.pl similarity --help
perl Gcluster.pl plot --help
perl Gcluster.pl export --help
perl Gcluster.pl check --help
perl Gcluster.pl serve --help
```

## 测试与引用

alpha.20 包含范围解析、相同序列不同 gene ID 保留、OrthoMCL taxon 独立输入、家族功能图例等自动化测试，见 [ALPHA20.md](docs/ALPHA20.md)。部分单元和合成数据测试使用模拟外部软件；尚不能保证所有真实工具组合、Conda 环境、大规模数据和公网部署均已验证。本版不是稳定发布版本。

发表研究时，建议报告 Gcluster 版本、实际外部软件版本、聚类范围、筛选参数、注释方式、GOI 参考序列、构树设置以及数据库版本。请引用原始 Gcluster 论文：*Bioinformatics* **36**, 3871–3873 (2020)，[DOI: 10.1093/bioinformatics/btaa212](https://doi.org/10.1093/bioinformatics/btaa212)，并引用实际使用的外部工具与数据库。

源码许可为 GPLv3，见 [COPYING](COPYING)。内置第三方二进制文件、参考序列和数据库保留各自许可条款；向 GitHub 公开发布前须核实这些资源的再分发权限。
