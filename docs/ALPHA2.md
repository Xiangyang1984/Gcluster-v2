# Gcluster v2.0-alpha.2 — 本轮新增功能、配置和验证说明

本包是在 alpha.1 源码上实际修改的完整开发版本，保留 v1 Perl 入口与 legacy 目录。核心结果仍采用普通 TSV / JSONL / FASTA / Newick / SVG / HTML 文件；没有 SQLite、MySQL 或 Redis 安装要求。所有由 v2 主程序直接调用的第三方程序路径和外部资源路径由项目根目录 `program_paths.conf` 统一管理。外部软件本身的模型、运行库、内部依赖仍需按其官方文档配置。旧版 legacy 独立命令不等于新版接口。

## 1. 最小运行命令

```bash
conda env create -f environment.yml
conda activate gcluster2
# 编辑 program_paths.conf
perl Gcluster.pl check
perl Gcluster.pl -d genomes -db interested_gene.fasta
```

默认 DIAMOND 搜索、Prodigal 注释缺少 CDS 的 FASTA、MMseqs2 局部聚类、全部有效 GOI 拷贝、上下游各15个基因、按结构合并、相似度统计、SVG 和离线报告。目标 FASTA 可以有多条参考序列；默认属于同一目标家族。蛋白/核苷酸模糊时明确指定 `--query-type protein` 或 `--query-type nt`（后者要求 frame-1 CDS）。已有注释 GenBank 和内嵌 FASTA 的细菌 GFF3 可复用；GFF3 不带序列时不接受，避免暗中使用不匹配基因组。复杂跨原点、复合 CDS 只作为部分候选处理，不承诺完整复合基因定位。FASTA 文件未携带拓扑信息时按线性 contig 处理。

## 2. 目标基因精准识别

```bash
perl Gcluster.pl -d genomes -db goi.faa -o out_precise -t 30 \
  --query-type protein --identity 60 --query-coverage 90 --subject-coverage 90 \
  --negative-reference competing_homologs.faa --negative-score-ratio 1.0 \
  --hmm target.hmm --hit-mode all
```

`--negative-reference` 可选；竞争参考的高分命中标为 uncertain，不视为明确阴性。比对分数不能替代经实验证实的功能或系统发育证据，参考库应涵盖目标与容易混淆的旁系同源家族。`--hmm` 目前只支持单个目标家族。`--rescue`（默认）在未通过完整 CDS 识别的基因组中运行 TBLASTN，结果列在 `rescue_candidates.tsv`，不自动当作完整基因。`competitive_hits.tsv` 保留被竞争参考降级的命中。`--hit-mode best/unique` 只改变展示，不改变 GOI 分布统计。

## 3. 同源家族范围与第三方工具

```bash
perl Gcluster.pl -d genomes -db goi.faa -o out_local -t 30 --cluster-scope local --cluster-tool mmseqs2
perl Gcluster.pl -d genomes -db goi.faa -o out_global -t 90 --cluster-scope global --cluster-tool orthofinder3 --orthofinder-mode phylogenetic
perl Gcluster.pl -d genomes -db goi.faa -o out_mcl -t 30 --cluster-scope local --cluster-tool orthomcl
```

支持选择：mmseqs2、linclust、orthomcl、diamond-mcl、orthofinder3、roary、panaroo、panta、sonicparanoid、fastoma、panacota（管理员适配器）和 import。exact 仅供测试/完全一致序列分组。全基因组方法限定 global 模式；不同软件的家族语义及阈值不等价。内置 OrthoMCL 的 BLAST 并行和 MCL `-te` 已设置；其部分旧式内部逻辑仍需要真实数据验证。`family_assignment_status.tsv` 区分原生家族成员、未报告/单独处理成员和未翻译基因；未报告不等于已证实的孤立家族。外部聚类中无法识别的格式应报错，不应默认为聚类成功。

OrthoFinder：`--orthofinder-mode mcl` 使用 `-og` 早停，支持 `MCL_Orthogroups.tsv` 与旧 `Orthogroups.tsv`；`phylogenetic` 完整运行，读取 v3 早期 `N0.tsv` 或 v3.1+ `Orthogroups.tsv`。PanTA 调用包含线程、identity 和双向 coverage 参数。FastOMA 使用 Nextflow、species tree 和 OMAmer 数据库；将实际路径写入 `FASTOMA_WORKFLOW`、`FASTOMA_SPECIES_TREE`、`FASTOMA_OMAMER_DB`。软件的准确版本必须由实际联调确认；目前所有原生第三方执行仍未在构建环境中实测。

对于已安装软件但尚无可靠原生格式转换器，可以输出标准 TSV（表头 `gene`、`family`，gene 使用项目标准 ID），使用 `--cluster-tool import --family-file families.tsv`。需要一致的输入顺序/基因 ID，不能复用其他项目的家族文件而不先核对 manifest。

### ERAST

ERAST 是检索方法而非成熟的直系同源聚类方法。新增单独的辅助选项：

```ini
ERAST_HOME=/opt/ERAST
ERAST_MODEL=/data/erast/model
ERAST_PFAM_DB=/data/erast/pfamdb
ERAST_RERANKER=
ERAST_PYTHON=python3
ERAST_PYTHON_MODE=conda
ERAST_PYTHON_ENV=erast
```

```bash
perl Gcluster.pl -d genomes -db goi.faa -o out_erast --erast-advisory --erast-top 20
```

原生路径调用 upstream `pfam_scan.py`、`encode.py` 和 `predict.py`，按 `query` / `res` JSONL 格式提取候选。`--erast-max-pairs` 默认一千万，保护当前密集排序实现；模型/CPU/GPU 实际兼容性须实测。也可在统一配置中设置 `ERAST_ADAPTER=/absolute/executable`，接口为 `query.faa proteins.faa output.tsv threads`，输出表头 `reference gene rank`（TSV，可附 score）。排名不是经校准的功能判据，因此只输出 `erast_candidate_review.tsv`，不把前N名自动判为阳性或不确定。ERAST 代码与模型许可独立于 Gcluster，本包不分发模型或其上游代码。

参考上游接口（2026-11-29查阅）：
- https://github.com/OrthoFinderLab/OrthoFinder
- https://github.com/amromics/panta
- https://github.com/DessimozLab/FastOMA
- https://github.com/TencentAILabHealthcare/ERAST/tree/main/pipeline

## 4. 进化树和排序

```bash
perl Gcluster.pl -d genomes -db goi.faa -o out_tree -t 30 --tree core --core-percent 95
```

内部 core 模式全基因组 MMseqs2 + MAFFT + IQ-TREE2，需要另外安装 mafft、iqtree（确保 `IQTREE2` 指向可运行版本）。不会因为100%严格核心基因数量为0就自动终止，只要请求占位率的单拷贝核心家族有效并且每个基因组具有信息性序列。marker / ani / pubautotree 模式依赖实际部署的 pubAutoTree，指定 `PUBAUTOTREE_HOME` 以及相应 profile、结果路径；若上游以0状态返回失败标志文件，新版显式报错。宿主树和结构相似度树严格区分。

```bash
perl genome_similarity.pl -o out_local --similarity-method structure --sort similarity
perl Gcluster.pl -o out_local --plot-only --sort reference --reference-region R00000001
perl Gcluster.pl -o out_local --plot-only --sort custom --custom-order region_ids.txt
```

参考区域必须完整；同目标完整区域按相似度排序，其他区域在后。自定义排序文件必须包含所有待展示 Region_ID 且每个只出现一次。相似度上限内采用精确加权与UPGMA；超过上限使用随机配对统计和16个代表结构的近似排序，明确记录算法模式。随机配对统计允许重复采样，不是完整矩阵；逐区域抽样观测量可能很低，不应当作精确结果。

## 5. 大规模侧翼结构去冗余、统计与序列导出

```bash
perl Gcluster.pl -d genomes -db goi.faa -o out_large -t 90 \
  --flank-genes 20 --cluster-scope local --cluster-tool mmseqs2 \
  --collapse structure --sort frequency --similarity-output summary
perl Gcluster.pl -o out_large --plot-only --collapse approximate --collapse-threshold 0.95 --sort similarity
```

近似合并对完整结构采用 complete linkage，防止链式聚类把低于阈值的配对归入同组；超过设定的类型上限显式报错。不完整区域不纳入完整结构相似度和频率统计；多个目标不混在一起。SVG 仅载入当前页的代表区域，HTML 对成员分批读取、保存并渲染，完整成员映射仍在 TSV。对于非常大的合并组，HTML 会拆为多个成员页；静态 SVG 仍按真实合并组计数。大规模真实内存与时间须另测。

新增结果：
- `06_Similarity/region_similarity_per_region.tsv`：每区域均值、最小值、最大值和比较量；排除自身。
- `06_Similarity/region_similarity_per_type.tsv`：精确模式结构加权统计。
- `07_Context_Types/GCT_frequency.tsv`：完整结构类型频率及排名。
- `08_Statistics/family_extended_statistics.tsv`：区域/基因组双层频率、拷贝数、相对位置、方向、core/shell/cloud。
- `08_Statistics/region_family_presence_absence.tsv` 与 `region_family_copy_number.tsv`：稀疏长表，只包含完整区域的非零成员；只对完整区域清单中缺失的家族条目才可以填0。
- `08_Statistics/family_cooccurrence.tsv`、`context_accumulation.tsv`：共现与固定随机种子积累曲线。
- `--metadata` 可指定列名为 `name`、`taxonomy`、`habitat` 的 TSV；name 必须匹配基因组 manifest 的名称。产生 `stratified_GOI_distribution.tsv` 和 `stratified_GCT_distribution.tsv`，仅为描述性分层，不是富集检验。

浏览器点击基因箭头可下载单基因蛋白、CDS、完整侧翼 FASTA。命令行可按 family / gene / region / gct / genome 导出。全局模式的 family 导出包括该全局家族的成员；区域成员表在 `region_gene_families.tsv`。

## 6. 网络版、GenomicDB 和统一配置

```ini
GENOMICDB_FETCH=/data/ncbi_dataset/fetch.txt
GENOMICDB_ROOT=/data/ncbi_dataset
GENOMICDB_TAXON_INDEX=/data/taxon_index.tsv
# 或使用 NCBI assembly summary；该回退支持完整 organism 名称或属名
GENOMICDB_ASSEMBLY_SUMMARY=/data/assembly_summary_genbank.txt
```

使用分类索引时可以匹配 lineage 中的更高分类名称；使用 assembly summary 回退时只支持 organism 精确名或属名。分类选择与本地 fetch 版本号做交集；显式 accession 列表仍严格要求每条精确匹配。`taxon_selection.json` 记录元数据匹配数与本地匹配数。无需数据库迁移。

```bash
perl Gcluster.pl serve --jobs /data/Gcluster_jobs --port 8080 --threads 30 --max-queued-jobs 8 --max-upload-mb 512
```

仅监听本机；任务 UUID 独立目录、队列限制（包含运行中的任务）、ZIP 路径检查与并发打包锁。`deploy/` 提供 Nginx 与 systemd 示例。用户身份隔离、匿名公网防滥用、任务取消/重启恢复、存储配额和自动保留期未完全实现，因此当前只面向可信用户或受认证访问的开发部署。勿直接开放公网。真实 GenomicDB 文件格式与部署权限需要在目标服务器验证。

## 7. 安装验证

```bash
python tests/smoke_test.py
python tests/alpha2_test.py
# 安装并配置真实程序后执行（不使用 exact）
python tests/real_tools_test.py --config program_paths.conf
# 可选实际构建树
python tests/real_tools_test.py --config program_paths.conf --tree
# 真实 aioB 示例
perl Gcluster.pl -d tests/gbk -db tests/aioB.fasta -o Gcluster_aioB -t 30
```

构建环境无 Prodigal、DIAMOND、MMseqs2、BLAST、MCL、MAFFT、IQ-TREE2 等二进制，因此实际程序接口尚待联调。原生 ERAST、FastOMA、SonicParanoid、PanTA、Panaroo、Roary、OrthoFinder、pubAutoTree 未在本环境运行。源码测试通过并不代表实际生物学准确性或万级性能得到验证。尚未实现：任意失败阶段断点恢复、公共注释共享缓存、方法11核苷酸比对相似度（sequence collapse只判断完全一致）、严格跨项目稳定家族库、系统发育校正的统计检验、完整生产级Web权限隔离。全部属于明确的后续验证/开发项，而不是宣称已经完成的功能。
