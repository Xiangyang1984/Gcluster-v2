# Gcluster v3 — alpha.15

本版本基于用户提供的 Gcluster-v3 / alpha.14 完整代码包修改。重点是把“全基因组准备”“同源家族重新推导”和“结果重新绘图”分成可独立执行的工作模式，并修正部分基因组/contig 边界导致代表性侧翼区域未进入相似性分析的问题。

## 1. 本版本新增与修正

### 1.1 可调节同源蛋白家族着色数量

着色配置由 `config/figures/figure_colors.conf` 和命令行共同控制。支持：

| 参数 | 含义 |
|---|---|
| `--min-color-gene-count N` | 家族至少包含 N 个不同的侧翼基因 ID |
| `--min-color-region-count N` | 家族至少出现在 N 个提取区域 |
| `--min-color-genome-count N` | 家族至少出现在 N 个不同基因组 |
| `--min-color-region-percent P` | 家族至少出现在 P% 的提取区域 |
| `--min-color-genome-percent P` | 家族至少出现在 P% 的分母基因组 |
| `--max-colored-families N` | 最多自动着色的普通家族数；0 表示不设上限（auto 模式除外） |
| `--color-selection all|threshold|top|auto|custom|none` | 家族筛选策略 |
| `--color-singletons` | 允许单例侧翼家族也分配颜色；默认单例保持中性色 |

`--min-color-gene-count` 统计的是不同侧翼基因 ID 数，不是家族出现次数；若要控制家族在多少个区域/基因组中出现，应同时使用 region/genome 参数。所有明确设置的阈值按 AND 关系执行。高亮家族和显式颜色覆盖优先于普通自动着色限制。

示例：最多着色 50 个满足阈值的高频家族：

```bash
perl Gcluster.pl plot -o test_out \
    --color-selection top \
    --max-colored-families 50 \
    --min-color-gene-count 2 \
    --min-color-region-count 5 \
    --min-color-genome-count 5
```

如果确实希望所有家族（包括单例）都着色：

```bash
perl Gcluster.pl plot -o test_out \
    --color-selection all \
    --max-colored-families 0 \
    --min-color-gene-count 1 \
    --color-singletons
```

大规模数据通常不建议无条件给所有家族着色；建议优先按基因组/区域出现频次筛选，并保留单例中性色。

### 1.2 对每个 GCT 代表区域进行相似性分析

旧版 `complete-regions` 逻辑只纳入 `left_missing=0` 且 `right_missing=0` 的完整区域。对碎片化组装而言，许多目标基因位于 contig 边缘，导致 3,053 个区域中仅少量完整区域进入分析。

新版默认：

```bash
--similarity-scope representatives
```

每种 GCT 选取一个确定性的代表区域，包含完整和部分缺失的代表区域。对 186 个 GCT 代表区域，完整两两比较数量为：

\[
\binom{186}{2}=17,205
\]

在 `--max-similarity-types` 和 `--max-matrix-regions` 允许范围内，将生成 186 × 186 的相似性矩阵、代表性区域相似性统计和聚类树。

主要输出：

- `region_similarity_summary.tsv`：代表区域数量、完整/部分区域数量、理论比较对数、实际比较对数及相似度分布。
- `region_similarity_representatives.tsv`：每种 GCT 的代表区域、丰度、边界缺失情况和平均相似度。
- `region_similarity_per_type.tsv`：每个 GCT 代表与其他代表的平均、最小和最大相似度。
- `region_similarity_per_region.tsv`：将对应 GCT 代表的相似性统计映射回每个成员区域。
- `region_similarity_order.tsv`：全部区域按代表 GCT 的相似性排序展开后的顺序。
- `matrix_*.tsv`：代表区域相似性矩阵。
- `context_tree_*.nwk`：代表区域相似性树（不是宿主基因组进化树）。

对结构相似性（structure、dice、1–10）采用边界感知策略：只比较两个代表中都实际观察到的侧翼方向；如果某一侧因 contig 边界而不完整，则使用该侧已观察基因的包含关系归一化，避免把未测到的基因直接当作真实缺失。`mean_shared_sides` 记录每个代表平均参与比较的侧翼方向数。蛋白质和核苷酸序列相似性仍按其序列级定义计算，并在结果中保留 `left_missing/right_missing` 供分层解释。

`--similarity-order mean`（默认）按照每个 GCT 代表与其他代表的平均相似度从高到低排序；`--similarity-order cluster` 使用平均连接层次聚类的叶序。前者适合按“整体相似程度”重排代表区域，后者适合查看聚类结构。

```bash
# 对已有完整项目重新计算所有 GCT 代表的相似性
perl Gcluster.pl similarity -o test_out \
    --similarity-scope representatives \
    --similarity-method structure \
    --similarity-order mean \
    --similarity-output full \
    --max-similarity-types 1500 \
    --max-matrix-regions 2000 \
    --sort similarity
```

旧版行为仍可选择：

```bash
--similarity-scope complete-regions
```

该模式只比较完整区域，主要用于与旧版结果对照；对于碎片化组装，不建议作为默认分析。

### 1.3 三种侧翼区域展示模式

新增 `--display-mode`：

| 模式 | 行为 |
|---|---|
| `all` | 每个提取区域单独展示，不合并 |
| `representatives` | 每种 GCT 只展示一个代表区域，行标签显示该 GCT 的成员数量 |
| `top` | 按 GCT 丰度选择前 N 种代表区域，每种仍只展示一个代表 |
| `auto` | 默认；沿用 `--collapse` 的既有行为 |

示例：

```bash
# 展示全部 3,053 个提取区域
perl Gcluster.pl plot -o test_out --display-mode all --page-size 100

# 合并展示全部 186 个 GCT 代表区域
perl Gcluster.pl plot -o test_out --display-mode representatives --page-size 25

# 仅展示丰度最高的前 30 种 GCT
perl Gcluster.pl plot -o test_out --display-mode top --display-top 30

# 独立 GCT 概览图不限制数量，绘制全部 GCT
perl Gcluster.pl plot -o test_out --gct-limit 0
```

`--display-top` 只在 `display-mode top` 时使用。`--gct-limit` 控制独立的 `Gcluster_GCT_representatives.svg` 概览图，不改变主图的展示模式。主图和独立概览图互相独立。

相似性树默认每个 GCT 只画一个代表区域；若确实需要展开所有成员，可设置：

```bash
--similarity-tree-display all
```

对于数千个成员区域，这会生成很高的 SVG；通常建议保持默认的 `representatives`。

### 1.4 Recluster-only：复用注释重新推导同源家族

新增：

```bash
perl Gcluster.pl recluster -o test_out \
    --cluster-scope local \
    --cluster-tool mmseqs2 \
    --family-identity 50 \
    --family-coverage 70 \
    -t 30
```

该命令要求项目中保留完整的：

```text
test_out/
└── 00_Project/
    ├── parameters.json
    ├── program_paths.conf
    ├── tables/
    │   ├── genome.jsonl
    │   ├── contig.jsonl
    │   ├── gene.jsonl
    │   ├── hit.jsonl
    │   ├── region.jsonl
    │   └── feature.jsonl
    └── logs/
```

它直接读取已保存的 CDS、蛋白质序列、GOI 命中和侧翼区域，不再运行：

- Prodigal/Prokka 基因预测；
- 基因组重新导入和注释；
- Interested gene 重新搜索；
- 上下游区域重新提取。

可选择：

- `--cluster-scope local`：仅对已提取侧翼区域中的蛋白质重新推导 HGF。
- `--cluster-scope global`：对所有已注释 CDS 蛋白质重新推导 HGF，再投影到侧翼区域。

支持现有注册表中的同源工具，包括 MMseqs2、Linclust、OrthoMCL、DIAMOND+MCL、Proteinortho、OrthoFinder3、Roary、Panaroo、PanTA、SonicParanoid、FastOMA、PanACoTA adapter、external adapter、import 和 exact（测试用）。

例如，全局 OrthoFinder：

```bash
perl Gcluster.pl recluster -o test_out \
    --cluster-scope global \
    --cluster-tool orthofinder3 \
    --orthofinder-mode mcl \
    -t 30
```

成功后会重新生成家族映射、GCT、统计、相似性分析、图形和 HTML 报告，并记录 `00_Project/recluster_history.tsv`。重新推导失败时会回滚内部 JSONL 表，避免保留半完成的家族映射。

**宿主进化树注意事项：** 如果本次使用 global 家族分析，且原宿主核心树使用 `tree_family_source=auto/shared` 复用了全局家族，旧宿主树可能失效。Recluster-only 不会静默地把旧树标记为新树；会在 `recluster_tree_status.json` 标记需重新运行完整分析来更新宿主树。独立于 Gcluster 全局 HGF 的宿主树不受此项影响。

### 1.5 Plot-only：只重新绘图

原有 `plot` 命令继续使用：

```bash
perl Gcluster.pl plot -o test_out \
    --display-mode representatives \
    --sort similarity \
    --page-size 25 \
    --gct-limit 0
```

也可以使用旧别名：

```bash
perl Gcluster.pl -o test_out --plot-only --collapse none
```

Plot-only 不重新计算同源家族和相似性。若要改变同源家族算法或相似性算法，应分别使用 `recluster` 或 `similarity`。

## 2. 推荐操作顺序

如果完整项目仍在服务器：

```bash
# 1. 选择同源工具和范围，重新推导家族（可选）
perl Gcluster.pl recluster -o test_out \
    --cluster-scope local --cluster-tool mmseqs2 \
    --family-identity 50 --family-coverage 70 -t 30

# 2. 对所有 GCT 代表进行两两相似性分析
perl Gcluster.pl similarity -o test_out \
    --similarity-scope representatives \
    --similarity-method structure \
    --similarity-order mean \
    --similarity-output full \
    --max-similarity-types 1500 \
    --max-matrix-regions 2000

# 3. 合并展示所有 GCT 代表区域
perl Gcluster.pl plot -o test_out \
    --display-mode representatives \
    --sort similarity \
    --page-size 25 \
    --gct-limit 0

# 4. 如需展示全部原始区域
perl Gcluster.pl plot -o test_out \
    --display-mode all --page-size 100
```

注意：只有保留 `00_Project/tables` 的完整项目才能执行 `recluster` 和原生 `plot`。仅包含 `04_Gene_Families`、`07_Context_Types`、`09_Figures` 等展示结果的精简压缩包不具备重新推导所需的数据。

## 3. 版本与兼容性

- 内部版本：`2.0.0-alpha.15`。
- 项目目录名：`Gcluster-v3`。
- 原始 alpha.14 项目目录和 TSV/FASTA/Newick 文件格式继续使用。
- 新增的相似性结果采用 `similarity_scope=representatives`；如需与旧版结果逐项对照，可显式选择 `complete-regions`。


## alpha.16 follow-up — OrthoMCL parameter compatibility

The OrthoMCL defaults and threading described in earlier alpha documentation
were not fully identical to the original Gcluster v1 defaults. This is corrected
in alpha.16. Use `docs/ALPHA16.md` and the top-level `README.md` as the current
source of truth. In particular, OrthoMCL now defaults to
`--orthomcl-cutoff 1e-5,0,50,0`, BLASTP, MCL inflation 1.5, one BLASTP thread
per parallel genome job, and one MCL thread.
