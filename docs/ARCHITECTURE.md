# Gcluster v2.0-alpha.7 代码架构

## 1. 设计原则

单机命令行和 Web 服务共用同一个分析引擎。外部工具通过 `program_paths.conf` 与 `Runner` 统一配置和调用。分析阶段只处理生物学数据，颜色、排序、显示合并和图形导出属于独立的展示阶段。项目存储为 JSONL、TSV、FASTA 和 Newick 等普通文件；没有 SQLite、MySQL、Redis 或其他数据库服务依赖。

## 2. 源码结构

```text
Gcluster-v2/
├── Gcluster.pl                  # 用户主入口；调用 Python CLI
├── bin/gcluster_cli.py              # 稳定的 Python 入口
├── program_paths.conf          # 第三方工具及公共资源路径唯一配置文件
├── config/figures/             # 活跃配色配置，与第三方路径分离
│   ├── colors_configure_file    # 原版 RGB 调色板
│   ├── figure_colors.conf       # 图形颜色及布局
│   └── family_colors.tsv        # 可选家族颜色覆盖
├── src/gcluster/
│   ├── cli/                    # 参数定义、校验、命令分发
│   ├── core/                   # 流程调度、统一工具调用、文件存储、项目操作、输出目录
│   ├── inputs/                 # 基因组解析、注释、GenomicDB 文件索引
│   ├── annotation/             # ARG/VF 功能注释和统计
│   ├── detection/              # GOI 搜索、竞争验证及 ERAST 候选
│   ├── context/                # 侧翼提取、区域相似度与排序
│   │   ├── similarity.py      # 统计、矩阵、层次聚类
│   │   └── sequence_similarity.py # 序列编辑距离与蛋白匹配
│   ├── homology/               # 同源家族推导及第三方结果格式转换
│   │   ├── families.py         # 统一家族接口和成员归属检查
│   │   ├── adapters.py         # 外部结果解析
│   │   ├── orthomcl_engine.py   # 统一调用配置的 BLASTP/DIAMOND/MCL
│   │   └── orthomcl/            # 正式非数据库版 Perl OrthoMCL
│   ├── phylogeny/              # 核心蛋白树、导入树及 pubAutoTree 适配
│   ├── statistics/             # GOI、GCT、家族和分层统计
│   ├── visualization/          # groups/colors/drawing/render/report：各自独立
│   └── service/                # 受信任用户的 Web 任务接口
├── src/gcluster/visualization/assets/                        # HTML、JS、CSS 源文件，离线报告生成时内嵌
├── config/deploy/                     # Nginx、systemd 示例
├── tests/                      # 合成测试、原版示例数据、真实工具联调入口
└── docs/                       # 使用、架构、变更和验证记录
```

alpha.6 删除 archive 及旧版辅助入口。Gcluster.pl 是唯一用户入口；原版 OrthoMCL 和色库继续由正式模块使用；原六种组成相似度公式由 context/similarity.py 实现。

## 3. 数据流

```text
CLI / Web -> core.pipeline
    -> inputs.genomes -> detection.search -> context.regions
    -> homology.families -> statistics.summary / extended -> [annotation.functional]
    -> context.similarity -> [phylogeny.tree]
    -> visualization.groups -> colors -> drawing -> report
```

`core.project` 负责 plot、similarity、export，对现有项目进行操作，不重复 GOI 搜索和家族聚类。`plot` 直接读取原项目统计结果，在临时目录中生成新图后替换展示文件；不复制整套统计数据。`similarity` 重新计算区域相似度并重绘。颜色表与有效配置统一输出在 `09_Figures`，不会改动 GCT、家族或 GOI 统计。

## 4. 结果目录所有权

| 目录 | 唯一主要用途 |
|---|---|
| 00_Project | 参数、日志、JSONL 工作数据、项目状态 |
| 01_Genomes | 基因组和基因 manifest、标准化 FASTA |
| 02_Interested_Gene | GOI 命中、分布、拷贝数、序列 |
| 03_Genomic_Context | 区域 manifest、region_features、区域 FASTA |
| 04_Gene_Families | 家族成员、原生算法输出及兼容家族表 |
| 05_Phylogeny | 可选宿主树及叶节点映射 |
| 06_Similarity | 相似度统计、排序、可选矩阵 |
| 07_Context_Types | GCT 成员、结构签名、分类统计和频率 |
| 08_Statistics | 家族位置、频率、共现、多样性及分层 |
| 09_Figures | 图形、颜色表、有效样式和展示分组 |
| 10_Report | HTML 结果浏览器 |
| 11_Functional_Annotation | 可选 ARG/VF 参考证据、区域/GCT 统计 |

新版移除了 08_Statistics 中与 02/03/07 重复的主要结果文件。旧版 alpha.2 项目已经存在的历史输出不会被重绘删除。旧版项目的 CDS-only JSONL 行可以被新版读取；若需 RNA 注释或实际新分析，则应从头运行。

生成 `RESULTS.tsv` 和 `RESULTS.md` 作为项目目录索引，用户优先打开 `10_Report/index.html`。00_Project 的 JSONL 数据不是数据库，但重绘与 CLI 导出依赖它，不能删除。可选模块未运行时不生成伪造的空结果。

## alpha.7 内置建树模块
`third_party/pubAutoTree/` 为正式运行依赖，不是历史归档。`src/gcluster/phylogeny/pubautotree.py` 负责模式配置、依赖检查、任务级输入/工作目录和结果回读；`tree.py` 负责统一叶节点验证及排序。Perl、Bash 与 Python 均读取根目录 `program_paths.conf`，不另设 pubAutoTree 路径配置。

### alpha.8: shared family pipeline

`homology/registry.py` -> `homology/shared_families.py` (plan, in-project fingerprints and membership validation) -> `phylogeny/core_selection.py` (single-copy occupancy, alignment and concatenation) -> `phylogeny/tree.py` (native IQ-TREE or pubAutoTree bridge). `Tree_Pipeline.pl --precomputed-core-dir` skips legacy annotation and family stages, retaining downstream phylogenetics. The web family selector derives its choices from the same registry. No cross-job cache, no SQL.

## Alpha.9 tree dispatch

`phylogeny/pubautotree.py` normalizes methods and validates effective profiles; `phylogeny/native.py` owns IQ-TREE2 settings. Both share `homology/shared_families.py` and `phylogeny/core_selection.py`. `--tree similarity` skips host phylogeny dispatch entirely and uses `context/similarity.py` and `visualization/similarity_figures.py`. Context tree status is stored alongside the metric, not as a genome tree, and updated on similarity recomputation.
