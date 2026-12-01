# alpha.8：统一同源家族推导及 pubAutoTree 建树

## 设计
Gcluster 负责统一基因准备和家族推导；建树模块筛选全基因组单拷贝核心家族。Python `core_selection.py` 生成核心比对及拼接文件，内置 pubAutoTree 通过 `--precomputed-core-dir` 进入下游流程，跳过旧版注释和 OrthoFinder/Roary。`--tree core` 同样使用共享家族，但以 MAFFT/IQ-TREE 建树。marker、ani 模式保持独立；GTDB-Tk 可能按其算法再次进行标记基因预测，不保证复用 Gcluster CDS。

## 参数
- `--tree-family-source auto`（默认）：Global + 同一工具和参数使用一次聚类；Local 或明确指定不同建树工具时另进行全基因组聚类，不重复 Gcluster 注释。
- `--tree-family-source shared`：强制共享；不兼容直接报错，不静默重算。
- `--tree-family-source independent`：明确单独计算全基因组家族，仍使用已准备基因。
- `--tree-cluster-tool auto`（默认）：与 `--cluster-tool` 一致，所有支持 global 的注册引擎均可选择。独立选择时使用共同的聚类参数；不是所有参数都适用于每个工具。FastOMA 仍需要已有物种树/模型，PanACoTA/external 需要适配器，import 需要完整 gene/family TSV；exact 仅测试。Web 不开放本地 import 文件路径或 exact 测试工具。
- `--core-percent 95`（默认）：至少 ceil(有效基因组数×95%)，至少两个基因组；任何一个基因组有多拷贝的家族均排除，部分/缺失序列不计入占位率。未找到合适核心家族或某基因组无有效核心比对时明确失败，不构造虚假树。
- 原 pubAutoTree profile 中 roary/orthofinder 和旧聚类 identity 字段仅用于其独立原始流程；Gcluster 集成建树不使用这些字段选择聚类算法。聚类使用统一蛋白序列，核苷酸建树使用相应 CDS；模型、SNP、重组等下游配置仍由 profile 控制。不同聚类算法不保证同一系统发育结果，必须做同源关系和核心比对质量评估。

## 示例
```bash
perl Gcluster.pl -d genomes -db interested_gene.fasta -o result -t 30 \
  --cluster-tool orthomcl --orthomcl-search diamond --cluster-scope global \
  --tree pubautotree --tree-family-source shared --core-percent 95 --sort phylogeny

perl Gcluster.pl -d genomes -db interested_gene.fasta -o result_local -t 30 \
  --cluster-tool mmseqs2 --cluster-scope local --tree pubautotree \
  --tree-cluster-tool orthofinder3 --tree-family-source auto

perl Gcluster.pl check --tree pubautotree --tree-cluster-tool orthomcl --orthomcl-search diamond
```

## 结果及检查
`04_Gene_Families/global_gene_families.tsv` 是 global 成员文件；在共享模式下 `family_cache.json` 记录输入 SHA256、有效基因组集合、工具命令、可获取的版本及参数、成员文件 SHA256。`05_Phylogeny/tree_family_provenance.json` 记录实际来源 `shared_global` 或 `independent_global`；`05_Phylogeny/core_selection/` 保存核心成员、筛选统计及拼接比对；`05_Phylogeny/core_families/` 仅在独立家族分析时生成；`05_Phylogeny/genome_tree.nwk` 与 `09_Figures/Gcluster_phylogeny.svg` 保存最终结果。缓存只在本次任务中复用，不跨项目，不支持任意阶段断点续跑。输入和缓存验证不等价于对各个第三方算法的生物学正确性验证。

## 测试与限制
本轮专项测试覆盖所有注册引擎的 global 共享计划、OrthoFinder 和 MMseqs2 共享流程、显式独立、local 独立全基因组流程、缓存篡改、单拷贝和占位率、Web 选项。真实 Python/Perl 流程使用模拟 OrthoFinder/MMseqs2/MUSCLE/RAxML-NG/IQ-TREE/MAFFT；并非实际第三方工具端到端验证。真实大型数据、全量 Conda 求解、各高级聚类工具仍需验证。内置 pubAutoTree 的旧脚本仍要求 ASCII 无空格路径。保留统一 Conda 环境和自带工具，不重复安装。原有下游算法、ARG/VF、相似度、图例等功能仍保留。
