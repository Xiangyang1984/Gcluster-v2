# Gcluster v2.0-alpha.6 — 相似度分析、排序和软件精简

## 1. 安装与帮助

新版不含 archive/，不再调用旧版辅助脚本。唯一用户入口为 Gcluster.pl。原版 GPLv3 许可、非数据库 OrthoMCL、RGB 色库、ARG/VF 模块、原六种组成公式及已有项目文件读取功能保留。所有第三方工具路径仍由 program_paths.conf 管理。只新增一个 Python 运行依赖 rapidfuzz，用于快速全局编辑距离计算；它不是一个外部可执行程序，不需要配置路径。Conda 安装清单已包含它，仍只创建或更新 gcluster2。

```bash
bash install.sh --core   # 已有 gcluster2 时更新同一环境
conda activate gcluster2
perl Gcluster.pl --version
perl Gcluster.pl         # 无参数输出帮助
perl Gcluster.pl run --help
perl Gcluster.pl similarity --help
perl Gcluster.pl plot --help
```

原有环境也可以直接补充 `conda install -n gcluster2 -c conda-forge rapidfuzz`，不需要创建新环境。安装器的实际 Conda 求解仍需要在目标机器完成。

## 2. 相似度定义

所有指标仅比较同一 GOI target 的完整侧翼区域；不完整区域保留显示但不作为零相似度处理。指标包含 GOI。基因/核苷酸区域已按 GOI 正向标准化。

- 1/dice: 2M/(A+B)，A、B 为家族成员数，M 为按家族匹配的拷贝数。
- 2: M/(A+B-M)；3: M/min(A,B)；4: M/max(A,B)；5: 家族集合 Jaccard；6: 方法1与5的平均值。保留 v1 公式；新版 ID、singleton 与缺失判定不同，不承诺所有旧数据得到完全相同输出。
- 7: 以 GOI 为锚点，上下游无方向 LCS；8: 有方向相邻家族对的 Dice；9: 有方向 LCS；10/structure: 0.4×Dice + 0.4×有方向LCS + 0.2×邻接Dice。
- nucleotide: S = 1 − d_edit(a,b)/max(len(a),len(b))。完整区域 DNA 的全局单位代价 Levenshtein 距离：替换、插入、删除各代价1。包含基因间区；不丢弃非匹配尾部。不是 BLASTN 局部比对 identity、百分比 ANI 或碱基比对列 identity。N 等模糊字符按实际字符比较（N 对 N 一致），低质量组装应预先过滤。
- protein: 对每个共享蛋白家族，计算所有成员实际氨基酸序列的上述全局编辑相似度，利用最大权重一对一匹配（Hungarian/linear_sum_assignment），跨家族不匹配。S = 2×所有匹配得分总和/(两个区域蛋白总数)。缺失、额外或不相似蛋白降低得分；RNA 与无蛋白 CDS 不进入蛋白分母；不直接使用方向/顺序，和核苷酸、structure 指标含义不同。终止星号去除。
- hybrid: 0.5×structure + 0.5×nucleotide。

DNA 去冗余使用实际完整区域序列；protein 使用每个家族的氨基酸序列多重集；hybrid 使用结构签名+DNA。相同 GCT 不等于 DNA 或蛋白相同。统计加权恢复原始区域对数；同型内部按 n(n−1)/2 计数，类型间按 n_i n_j 计数。相似性聚类本身对独特比较键进行不加权 average linkage，非所有原始区域的带权 UPGMA。序列指标的 unique_types 指比较键数，不一定等于 GCT 数。

## 3. 一键分析、独立统计和重绘

```bash
perl Gcluster.pl -d genomes -db interested_gene.faa -o Gcluster_DNA -t 30 \
    --cluster-tool orthomcl --orthomcl-search diamond \
    --similarity-method nucleotide --similarity-statistics composition,structure,nucleotide \
    --sort similarity --collapse none --legend all

perl Gcluster.pl similarity -o Gcluster_DNA --similarity-method protein \
    --similarity-statistics all --sort similarity

perl Gcluster.pl similarity -o Gcluster_DNA --similarity-method 1 --sort similarity

perl Gcluster.pl -o Gcluster_DNA --plot-only --sort similarity --legend all
```

`--similarity-statistics` 默认 composition,structure（此外总是计算选中的排序指标）；`all` 计算组成、结构、DNA、蛋白、hybrid；`selected` 只计算选定指标。默认的 `--sort auto` 优先宿主树，否则基因组顺序；要应用区域相似度聚类需明确指定 `--sort similarity`。`--collapse auto` 对结构类采用 structure，对序列类采用 none，避免默认隐藏不同序列；用户可显式选择 sequence/structure 等显示合并；显示合并不改变统计。近似合并使用选定指标、complete linkage 且仅比较完整区域。`--sort reference --reference-region R00000001` 以选定指标直接比较指定参考区域，不跨 target。

plot-only 允许修改颜色、排序、显示合并等，但拒绝改变相似度算法、矩阵输出、采样数量、随机种子及比较上限等设置；必须通过 similarity 子命令重新计算。新分析生成 similarity_settings.json，重绘优先读取此文件。旧项目仍可直接重绘；如需新指标、树/热图或新统计，使用 similarity 子命令。重算和绘图在临时目录准备成功后才替换原结果。

## 4. 大规模限制与输出

| 参数 | 默认 | 说明 |
|---|---:|---|
| max-similarity-types | 1500 | 结构独特比较键精确聚类上限 |
| max-sequence-types | 200 | 序列指标额外精确上限，取两者较小值 |
| similarity-samples | 100000 | 超出精确上限时随机配对观察数上限 |
| sequence-samples | 2000 | 序列指标额外抽样上限 |
| max-matrix-regions | 2000 | 完整区域矩阵维度上限 |
| seed | 42 | 可复现抽样种子 |

超过上限采用最多16个高频比较键的近似排序和随机配对抽样（有放回），不是精确层次聚类；不会输出虚假的完整矩阵或聚类树。可显式调高上限，计算时间/内存会增加；rapidfuzz 使用实际 CPU 编辑距离计算，目前这部分 Python 调度为串行，-t 不控制编辑距离线程。大规模真实性能尚未评估。`--similarity-output full` 对超限明确报错，summary 不生成完整矩阵，auto 在合适规模生成矩阵。

- 06_Similarity/ 主目录保存选定指标的 summary、distribution、order、per_region、per_type、matrix_*.tsv 和 context_tree_*.nwk（有条件）。metric_index.tsv 映射指标目录及排序主指标；all_metrics_summary.tsv 汇总各独立指标；metrics/<method>/ 保存附加指标独立结果。
- context_tree_index.tsv 和 *_members.tsv 记录树及实际比较键成员。树为区域相似性树，不是宿主进化树。
- 09_Figures/Gcluster_similarity_*.svg 直接将真实相似性树画在基因簇左侧，按 target 分图。完整区域≤5000时展开全部成员，大于此值使用比较键代表及数量标记；不包含不完整区域。它是独立于主分页图的联合图，使用同一配色及图例。
- heatmap_*.svg 和 <method>_heatmap_*.svg 使用实际矩阵，按相似性排序；区域超过150时绘制确定性子集，完整矩阵仍保留。没有矩阵则不伪造热图。
- similarity_distribution.svg 和 similarity_distribution_<method>.svg 为实际统计图；similarity_figure_notes.txt 记录主指标不能生成精确树或热图的情形。
- 10_Report/index.html 链接上述 SVG 文件。指定 --figure-formats svg,png,pdf 可统一转换；已有颜色和功能标记不受影响。

## 5. 网络版

```bash
perl Gcluster.pl serve --jobs ./jobs --port 8080 --threads 30
```

提交页面支持全部相似度指标、附加统计、矩阵输出、排序（含 reference、custom）和合并方式，服务器调用同一 CLI；参考/自定义排序要求合法 region ID（新任务通常建议 similarity）。网络版仍是受信任用户原型，不能直接匿名公开部署。服务器使用固定默认计算上限，CLI 可调整资源参数。当前测试验证页面实际 HTTP 访问和参数选项；并未用真实生物信息学第三方程序完成网络任务端到端测试。

## 6. 验证范围

见 TEST_RESULTS.txt。序列编辑距离用实际 RapidFuzz，蛋白匹配用实际 SciPy；合成基因组流程、手工可核对的序列差异、旧公式、参数拒绝、树与图例生成、网页选项已测试。外部 BLAST/DIAMOND/MCL 等依赖测试仍包含模拟程序；真实 Conda 求解、全部真实第三方工具、超大规模性能和公网安全未验证。不要将本版当作稳定正式发布版。
