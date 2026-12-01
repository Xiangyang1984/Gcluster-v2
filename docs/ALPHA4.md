# alpha.4 使用与变更说明

## 1. 根目录精简
Gcluster.pl 是唯一推荐的日常分析入口。bin/ 保存 CLI 和原辅助脚本；src/gcluster/ 是正式源码；config/ 保存 Conda 安装清单、图形配置和部署配置；resources/ 保存普通 FASTA 参考文件；archive/v1/ 保存历史代码，不参与新版主流程。所有第三方工具和参考资源路径统一从根目录 program_paths.conf 读取。不需要 SQLite、MySQL、Redis。

## 2. 统一安装
```bash
bash install.sh --all --dry-run
bash install.sh --all
conda activate ./envs/gcluster2
perl Gcluster.pl check
perl Gcluster.pl check --homology
```
安装器通过 conda create 自动创建各工具环境并写入同一配置文件。默认按依赖分组，是为了避免 Roary、OrthoFinder、SonicParanoid、GTDB-Tk 等互相制约。只安装核心：`bash install.sh --core`。选装：`bash install.sh --profiles roary orthofinder panta`。强行尝试单一环境：`bash install.sh --all --single-env --prefix /path/to/fresh_envs`。该模式未验证求解，不推荐作为唯一方案。现有环境不会删除或覆盖；若环境缺少包，使用新前缀或自行补齐。安装前配置会备份为 program_paths.conf.before_install。可通过 --conda 指定 Conda 可执行文件。真实求解、下载与运行仍需服务器验证。

## 3. 同源聚类
`--cluster-tool` 独立选择 mmseqs2、linclust、orthomcl、diamond-mcl、orthofinder3、roary、panaroo、panta、sonicparanoid、proteinortho、fastoma、panacota、external、import。exact 只用于测试。`--cluster-scope auto` 自动选择适用范围；前四种支持 local/global，其他原生工具采用 global 并投影到展示区域。显式不适用的范围不静默变更。FastOMA 需另设 FASTOMA_WORKFLOW、FASTOMA_SPECIES_TREE（叶节点为 Gcluster 的 Genome_ID）、FASTOMA_OMAMER_DB。PanACoTA 安装包可自动安装，但尚无验证过的原生分析适配器；设置 PANACOTA_ADAPTER 或先独立运行再导入。自定义工具设置 FAMILY_ADAPTER；接口参数依次为 proteomes 目录、all.faa、输出 TSV、线程数，TSV 列名 gene/family，使用原始 Gcluster gene ID。ERAST 使用 --erast-advisory，不作为同源家族划分工具；模型、Pfam、官方软件及运行环境须另行准备。原版 OrthoMCL 无数据库，BLASTP/DIAMOND 搜索和 MCL 线程支持保持。

## 4. 主图图例
默认 --legend all，每页 Gcluster_*.svg 包含实际箭头家族对应的颜色条；完整全项目图例另存 gene_family_legend.svg。树+区域图也含图例。PNG/PDF 由 SVG 转换。--legend separate 仅单独图例；--legend none 关闭。颜色仍读取 config/figures/colors_configure_file、figure_colors.conf、family_colors.tsv。ARG/VF 标记颜色分别 ARG_MARKER_COLOR、VF_MARKER_COLOR，可自定义。
```bash
perl Gcluster.pl -o result --plot-only --legend all --figure-formats svg,png,pdf
```

## 5. ARG/VF 功能注释
```bash
perl Gcluster.pl -d genomes -db interested_gene.fasta -o result -t 30 \
 --cluster-tool orthomcl --cluster-scope auto \
 --functional-annotation all --functional-scope local \
 --functional-identity 90 --functional-coverage 90 --sort similarity
```
原 AMRG_TOOL.zip 中的参考序列与 id_list 被原样纳入 resources/functional/ARG 和 VF（分别 8139、33977 条唯一记录，全部与映射表匹配）。这不是关系型数据库，不需要额外服务。已准备的 CDS 与参考核苷酸通过 BLASTN 比对，默认 identity >= 90%，CDS 和参考各自 coverage >=90%，E-value <= 1e-10。单 HSP 保守计算，不合并断裂命中；保留最佳并列参考和全部分类标签。多分类标签的统计不可简单相加。一个基因在同一种功能类别中只计一次。local 仅筛查展示区间；global 筛查已准备的全基因组 CDS，未筛查不当作阴性。ARG/VF 同时命中可以同时标记。标记不改变家族、GCT、侧翼相似度。合并图展示代表区域，展开后查看各成员功能状态。点击箭头可查看功能证据并下载原序列。参考同源命中不能证明真实表型，也不能替代点突变、调控或实验功能验证。此阶段复用 AMRG 参考数据与分类，重新实现 Gcluster 原生 CDS 注释，不是直接执行 AMRG_TOOL 原程序；AMRFinderPlus 安装配置可用但未成为原生后端。

`11_Functional_Annotation/` 主要输出：functional_hits.tsv、functional_label_summary.tsv、genome_functional_summary.tsv、region_functional_summary.tsv、GCT_functional_summary.tsv、functional_region_members.tsv、reference_provenance.tsv。参考来源和 SHA256 均记录。原数据库许可与引用需在公开发行前核查。

## 6. 网络版
`perl Gcluster.pl serve --jobs /data/gcluster_jobs --port 8080 --threads 30`。网络表单采用同一聚类注册表、auto 范围及 ARG/VF 选项。服务器工具和资源路径仅管理员修改。仅本地或受信任用户访问，尚不具备匿名公网正式发布要求。

## 7. 测试和局限
运行 `python tests/smoke_test.py`、`python tests/alpha2_test.py`、`python tests/alpha3_test.py`、`python tests/alpha4_test.py`。功能注释测试使用模拟 BLASTN 输出验证数据流、分类、SVG/HTML 与重绘；不代表真实生物学准确性。安装器测试只执行 dry-run。真实软件联调见 `tests/real_tools_test.py`，高级引擎、FastOMA、PanACoTA、ERAST、pubAutoTree 和大规模性能仍需验证。


> Historical alpha.4 implementation note: the native reference-matching backend described above was retired in alpha.13. Current functional analysis uses the original AMRG_TOOL for ARG/VF and optionally AMRFinderPlus as an ARG alternative only. See `docs/FUNCTIONAL_BACKENDS.md`.
