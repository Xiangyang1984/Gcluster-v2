# Gcluster v2.0-alpha.3：变更及使用说明

本次在 alpha.2 完整源码上进行模块化重构，继续使用 Perl 入口和 Python 主分析流程。保留原分析功能及历史源码，恢复原版调色板，并将非数据库版 OrthoMCL 迁入正式模块。

## 1. 安装

```bash
unzip Gcluster-v2.0-alpha.3.zip
cd Gcluster-v2
conda env create -f environment.yml
conda activate gcluster2
perl Gcluster.pl check
```

如已安装 alpha.2 的环境，通常可以复用。所有外部程序的实际可执行路径、独立 Conda 环境及 GenomicDB/pubAutoTree 资源位置，继续统一设在 `program_paths.conf`。例如 `BLASTP=/usr/bin/blastp`、`MCL=/usr/bin/mcl`，或 `BLASTP_MODE=conda`、`BLASTP_ENV=blastenv`。不要把命令参数写入路径字段。SVG 与离线 HTML 不依赖 CairoSVG；需要 PNG/PDF 时安装 CairoSVG，并在同一配置文件设置 CAIROSVG 路径。其他可选聚类工具仅在选用时安装。

## 2. 一键分析

```bash
perl Gcluster.pl -d genomes -db interested_gene.fasta -o Gcluster_result -t 30
```

默认 DIAMOND 搜索、MMseqs2 局部家族推导、上下游各 15 个 CDS、原版调色板、完全相同结构合并。

## 3. 正式颜色配置

- `color_configure/colors_configure_file`：完整保留原版 RGB 色库，默认实际读取。历史重复颜色名按第一次定义使用，RGB 值去重后按文件顺序分配。
- `color_configure/figure_colors.conf`：可以编辑 GOI 填充/边框/标签、CDS、假基因、RNA 边框、singleton/unassigned/未着色填充、背景、标签、菌株名称、连线、字体、大小、行间距、箭头尺寸、边框宽度和部分布局参数。
- `color_configure/family_colors.tsv`：列 `family` 和 `color`，按当前项目的 HGF ID 精确指定颜色。支持 `#RRGGBB`、`R,G,B` 或原版颜色名；模板默认仅有表头，不填写虚构家族。

颜色模式 `palette`、`auto`、`custom`、`none`。`custom` 仅着色指定家族；`none` 禁用家族差异填充。GOI 锚点是单独的视觉角色，在所有模式下保留 GOI 专属颜色。家族图例中 GOI 锚点与其真实家族 ID 分别显示，避免修改生物学归属。`AUTO_EXTEND_PALETTE=F` 时不足的颜色采用未着色颜色并记录 `palette_exhausted`。

```bash
perl Gcluster.pl -o Gcluster_result --plot-only \
    --color-mode palette \
    --color-config color_configure/figure_colors.conf \
    --family-colors my_family_colors.tsv \
    --min-family-color-frequency 5 \
    --color-frequency-unit genome \
    --figure-formats svg,png,pdf
```

家族颜色频率阈值是 0–100 的百分比；`region` 的分母是所有已提取的展示候选区域（包括部分区域），`genome` 的分母是成功处理的全部基因组。它属于着色筛选，不等于 `08_Statistics` 仅基于完整区域的生物学统计。隐藏低频颜色不会改变其他仍可见家族的调色板位置。排序和合并不会改变配色。指定家族颜色优先于频率过滤（none 模式除外）。跨独立分析项目不保证 HGF ID 或颜色相同。

每次输出 `09_Figures/gene_family_colors.tsv`（颜色来源、频率及分母）和 `figure_style.json`（实际生效设置）。后续重绘会继承上次绘图参数，可再次指定配置文件或命令行参数覆盖。SVG、树联合图、图例与离线 HTML 使用同一套家族颜色。PNG/PDF 从对应 SVG 转换生成。统计图的条形颜色不是家族箭头配色的一部分。完整的 v1 图形参数接口保留在 `legacy/`；新版新增的参数是独立接口，不保证旧静态图逐像素一致。

RNA 默认不改变 alpha.2 CDS-only 分析；仅在指定 `--include-rna` 时，将已有 GenBank/GFF3 中的 RNA feature 纳入侧翼。RNA 没有蛋白质序列，作为独立 UNASSIGNED 元件呈现，不进行蛋白同源聚类；其加入可能改变区域/GCT 统计，不能将未分组的 RNA 当作不同 RNA 同源家族的证据。仅输入 FASTA 时 Prodigal 不预测 RNA；若需要 RNA，请提供适当注释。假基因和不完整 CDS 边框使用专用颜色。

## 4. 非数据库 OrthoMCL

正式源码 `gcluster/homology/orthomcl/OrthoMCL_analysis.pm`，由 `orthomcl_engine.py` 与 `run.pl` 调用。不需要安装标准数据库版 OrthoMCL 或 MySQL；BLAST+/DIAMOND 的序列索引仍是普通磁盘文件。

```bash
# 原始 BLASTP 相似性搜索 + 原版 OrthoMCL 图推导 + 并行 BLASTP 任务
perl Gcluster.pl -d genomes -db interested_gene.fasta -o Gcluster_orthomcl -t 30 \
    --cluster-tool orthomcl --cluster-scope local --orthomcl-search blastp \
    --orthomcl-cutoff 1e-5,0,50,0 --inflation 1.5

# 同一 OrthoMCL 推导算法，使用 DIAMOND 搜索后端（实验选项）
perl Gcluster.pl -d genomes -db interested_gene.fasta -o Gcluster_orthomcl_diamond -t 90 \
    --cluster-tool orthomcl --cluster-scope global --orthomcl-search diamond
```

这不是 `diamond-mcl`（后者直接构建加权相似性图，不等价于 OrthoMCL）。本版 BLAST/DIAMOND 搜索任务按原版方式每个任务使用 1 个线程，并行任务数不超过 `-t`；MCL 显式使用 `-te 1`，匹配原版默认单线程；不再依靠 shell `cat` 或命令拼接，支持含空格的输出路径；任何搜索线程失败或 MCL 文件缺少图节点时均终止，不输出貌似成功的家族结果。空同源关系图正常返回 singleton。中间比对结果最小 E-value 用单次遍历计算；部分重复查表被移除。原有图构建、正交/旁系推导仍是主要串行阶段，未宣称全部并行。

原版 OrthoMCL 的家族 coverage 定义为较短蛋白的覆盖比例，保持原有语义；它与 MMseqs2 双向覆盖及 GOI 双覆盖度筛选不同。alpha.16 将默认 cutoff 恢复为原始 Gcluster v1 的 `1e-5,0,50,0`，详见 `ALPHA16.md`。BLASTP 仍采用原流程的每条查询最多 100,000 个目标；DIAMOND 后端不设最大命中数。两个搜索算法的输出及家族划分可能不同，DIAMOND 模式不能视为逐位复现 v1。对所有真实数据的 v1/v2 家族一致性尚待验证。每个项目均保留原生结果及标准化 `all_orthomcl.out`。

## 5. 项目目录及验证

详细模块结构和结果目录见 `ARCHITECTURE.md`。用户可直接从 `RESULTS.md`、`RESULTS.tsv`、`10_Report/index.html` 查看结果。旧 alpha.2 项目中 GOI 和 GCT 的重复副本不再是新版的主输出；以 02/03/07 和 09 为准。

```bash
python tests/smoke_test.py
python tests/alpha2_test.py
python tests/alpha3_test.py
# 安装真实生物信息学工具后执行：
python tests/real_tools_test.py --config program_paths.conf --orthomcl
```

alpha.3 专项测试通过原版调色板解析、用户配色与重绘持久化、无重分析校验、SVG/PNG/PDF 文件生成、RNA 标记、旧 JSONL 行兼容、实际 Perl 图推导配合模拟 BLASTP/DIAMOND/MCL、线程错误传播、MCL 缺失成员检测。本地环境缺少真正的 Prodigal、DIAMOND、BLAST+、MCL、MMseqs2、MAFFT、IQ-TREE 等生物信息学工具，因而仍属于开发版。其他第三方适配器、实际 GenomicDB 与 pubAutoTree 联调及万级基因组性能尚未全面验证。网络服务仍为受信任用户、loopback 部署原型，不能直接匿名公开。
