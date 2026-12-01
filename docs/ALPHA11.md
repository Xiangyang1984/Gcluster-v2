# alpha.11 — 大规模侧翼家族配色与展示

## 设计原则

全局家族归属不变；只统计全部已提取侧翼窗口中的非锚点成员，从原始色库重新分配颜色。重叠窗口中的同一 Gene ID 仅计一次独立成员。区域数和基因组数分别去重。着色规则不修改 GOI、同源家族、GCT、相似度、核心基因或功能注释分析表。

## 参数（run、plot、similarity 共用）

| 参数 | 随包配置默认 | 含义 |
|---|---|---|
| --color-selection | auto | all、threshold、top、auto、custom、none |
| --min-color-gene-count | 2 | 最少独立非锚点侧翼成员数 |
| --min-color-region-count | 0 | 最少出现区域数 |
| --min-color-genome-count | 0 | 最少出现基因组数 |
| --min-color-region-percent | 0 | 最少区域出现比例，0–100 |
| --min-color-genome-percent | 0 | 最少基因组出现比例，0–100 |
| --max-colored-families | 30 | 普通自动着色上限；0 为不限制（auto/top 另见下文） |
| --genome-frequency-denominator | represented | represented: 有提取区域的基因组；all: 所有有效基因组 |
| --color-frequency-unit | region | region、genome、all-genomes；用于排名和原频率参数；all-genomes 强制以所有有效基因组为分母 |
| --min-family-color-frequency | 0 | 原频率参数，保留 |
| --color-mode | palette | palette、distinct、colorblind、auto、custom、none |
| --color-strategy | frequency | frequency、adjacency |
| --highlight-genes | 空 | 逗号分隔精确基因名、locus、Gene ID 或功能分类标签（不区分大小写）；支持 AMRG 标签末尾 `__(gene)` 的完整名称 |
| --highlight-families | 空 | 逗号分隔侧翼家族 ID |
| --family-colors | config/figures/family_colors.tsv | 家族与指定 RGB 映射 |
| --legend-label | counts | family、counts、gene、product |

配置文件 `config/figures/figure_colors.conf` 提供同名设置。CLI 优先。所有明确设置的普通着色阈值同时满足（>=），然后按 `--color-frequency-unit` 的出现数量降序（相同按家族编号）选取；none 关闭普通家族配色。`all` 取消数量上限但仍遵守阈值；`threshold` 和 `top` 同样遵守阈值和上限，top 要求正数上限；custom 仅指定家族和高亮家族；auto 还施加自适应最低频率和上限。默认单独成员、未分组基因、GOI 不消耗普通色库。显式家族颜色和高亮家族优先，不计入普通上限；整个家族着色，不表示所有成员都具有同一耐药/毒力功能。未匹配的基因高亮名称记录于审计文件。ARG/VF 点标记独立于填充颜色。

自动规则按已提取区域数：1–20: 0%,40；21–100: 5%,35；101–500: 5%,30；501–1000: 10%,30；1001–10000: 10%,25；>10000: 10%,20。实际上限是该值与配置中正数上限的较小值（随包默认30）；0 时只用自适应上限。实际频率下限为显式旧频率阈值与自动下限的较大值，按排名单位计算。它是可视化策略，不是生物学核心基因定义。

`distinct`：从原色库采用 CIELAB 欧氏色差贪心最大化最小色差，候选色与背景/GOI 的色差至少20/15；`adjacency` 在 palette/distinct/colorblind 下，根据已赋色邻接家族的加权平均色差与全局最小色差（35%/65%）优化。它不是全局最优，也不能保证任意多颜色均可辨识。palette+frequency 保留原色库顺序。colorblind 使用有限的 Okabe–Ito 调色板，保留色排除后可用数可能少于8，耗尽后不再扩展，未着色原因记录为 palette_exhausted。distinct/palette 在允许扩展时可退回自动颜色，扩展颜色没有色差保证。建议控制普通着色家族数为20–30。手动指定颜色可突破上限，不保证互异。

## 使用示例

```bash
perl Gcluster.pl -d genomes -db interested_gene.fasta -o result -t 30 \
  --cluster-tool mmseqs2 --cluster-scope global \
  --tree pubAutoTree --pubautotree-method core --tree-family-source shared \
  --color-selection threshold --min-color-genome-count 50 \
  --min-color-genome-percent 5 --max-colored-families 30 \
  --color-frequency-unit genome --color-mode distinct --color-strategy adjacency \
  --functional-annotation all --collapse structure --legend all
```

```bash
perl Gcluster.pl -o result --plot-only --color-selection top \
  --max-colored-families 20 --color-frequency-unit genome \
  --color-mode distinct --color-strategy adjacency --highlight-genes blaNDM,rmpA \
  --figure-formats svg,png,pdf
```

不限制普通颜色数量（仍遵守原频率设置和其他明确阈值）：`--color-selection all --color-mode palette --color-strategy frequency`。

## 输出

`09_Figures/gene_family_colors.tsv`：每个非锚点侧翼家族的颜色、独立基因数、区域数、基因组数、两个比例、过滤原因、颜色来源和代表基因信息。`family_color_scope.json`：实际分母、自动阈值、上限、数量、未匹配高亮等。代表基因为侧翼成员最小 Gene ID，只描述该成员，不将产品注释推断到全部家族。

SVG、HTML 图例仅逐一列出实际着色家族；未着色普通家族、singleton、unassigned 合并成类别。独立图例为项目范围；主图图例为当前显示范围；HTML 图例为项目范围。完整颜色表仍保留。排序与分页共用颜色映射。

新增 `Gcluster_GCT_representatives.svg`（最多50个高频 GCT）、`GCT_representative_display.tsv`（所有 GCT）、`family_frequency_distribution.svg/tsv`（全部非锚点已分组家族）、`family_GCT_heatmap.svg/tsv`（最多50个 GCT × 40个家族；使用各 GCT 全部实际区域，包括不完整窗口，只表示观测出现比例）、`family_presence_heatmap.svg/tsv`（最多100个完整区域 × 40个高频家族；超限按区域编号均匀取样，不是全矩阵）。完整区域的全量稀疏存在缺失表仍在 `08_Statistics/region_family_presence_absence.tsv`。这些图不依赖着色阈值；改变基因组分母会改变描述性频率。观察频率包含不完整窗口，因此不能将其解释为真实生物学缺失；二值热图只用完整窗口。多目标任务 GCT 行以 target/GCT 区分，普通家族颜色在全项目共享。

网络版提交表单提供相同的筛选、配色、标签及高亮选项，也可上传家族颜色 TSV；公网部署要求认证反向代理。无新增依赖；沿用 gcluster2 和 program_paths.conf。真实外部生信软件与万级基因组性能未在本轮重新联调。
