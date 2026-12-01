# Gcluster v2.0-alpha.7：内置 pubAutoTree

## 安装与路径配置

将用户提供的 `pubAutoTree(5).zip` 中 Tree_Pipeline.pl、scripts、lib、local_tools、doc 等纳入 `third_party/pubAutoTree/`。删除其旧机器专用配置文件，改用 Gcluster 根目录 `program_paths.conf`；清理 .DS_Store、旧 jModelTest 日志及运行结果，不删除必要的程序资源。保留原始工具说明及许可证文件；第三方工具仍遵守各自许可证，正式公开分发前需复核各工具的再分发条件。

以下程序随包提供，不加入 Conda 安装清单：trimAl (trimal/readal/statal)、ClonalFrameML、ModelTest-NG、jModelTest 2.1.10、ProtTest 3.4.2（含相应 JAR、库和辅助文件）、Perl ProgramConfig/Para::Runner/Chi。Linux x86-64 可直接使用所带二进制；若其他平台或系统库不兼容，替换根配置对应路径即可。安装器不会覆盖这些配置项。

```bash
bash install.sh --dry-run
bash install.sh --profiles phylogeny --solve-only
bash install.sh --profiles phylogeny
conda activate gcluster2
perl Gcluster.pl check --tree pubautotree
```

`bash install.sh` 默认常用同源推导和外部 phylogeny 工具；`--profiles phylogeny` 安装核心、OrthoFinder 及 phylogeny 外部工具；`--profiles gtdbtk` 加入 GTDB-Tk；`--profiles r` 加入 tANI 所需 R 及 R 包；`--profiles phylogeny r gtdbtk` 一次安装三种模式需要的外部软件。所有模式均使用一个 gcluster2 环境，已有时使用 conda install。尚未实际求解该全集的依赖兼容性，不保证所有高级工具共存；先用 `--solve-only`。GTDB 数据不随程序分发，配置 `GTDBTK_DATA_PATH=/path/to/release`，必须匹配安装的 GTDB-Tk 版本。无 SQL 数据库服务。

## 建树模式

| 参数 | 方法 |
|---|---|
| `--tree none` | 不建树，默认 |
| `--tree core` | Gcluster 原有全基因组核心蛋白、MAFFT、IQ-TREE2 |
| `--tree pubautotree` | 内置 pubAutoTree：默认 OrthoFinder MCL 家族、指定占位率的单拷贝核心蛋白、MUSCLE、trimAl、RAxML-NG (LG+G) |
| `--tree marker` | 内置 pubAutoTree：GTDB-Tk BAC120/AR53 marker union、MUSCLE、trimAl、RAxML-NG (LG+G) |
| `--tree ani` | 内置 pubAutoTree：skani ANI 辅助结果、BLASTN tANI、R 距离树及 bootstrap |
| `--tree-file` | 导入用户树 |

```bash
perl Gcluster.pl -d genomes -db interested_gene.fasta -o result -t 30 \
    --tree pubautotree --core-percent 95 --sort phylogeny
perl Gcluster.pl check --tree marker
perl Gcluster.pl -d genomes -db interested_gene.fasta -o result_marker -t 30 \
    --tree marker --sort phylogeny
perl Gcluster.pl check --tree ani
perl Gcluster.pl -d genomes -db interested_gene.fasta -o result_ani -t 30 \
    --tree ani --sort phylogeny
```

默认 pubautotree 核心蛋白 profile：
`SNP#LG+G#LG+G#customedModel#T#F#orthofinder_protein#95#90#F#F#90#5#500#10000#aminoacid`

这里 `SNP` 是原 pubAutoTree 核心基因流程的分支代码，并不意味着默认只提取 SNP。最后一个字段 `aminoacid` 表示完整核心蛋白比对；如需要核苷酸 SNP 树，将根配置 `PUBAUTOTREE_PUBAUTOTREE_PROFILE` 设为 `SNP#GTR+G#LG+G#customedModel#T#F#orthofinder_protein#95#90#F#F#90#5#500#10000#nucleotide_SNP`（OrthoFinder 蛋白家族、核苷酸比对）。`--core-percent` 覆盖 profile 第8字段。第10字段为是否运行 ClonalFrameML，只有核苷酸核心基因模式允许开启；默认关闭。若需使用其过滤后树，需确认其产生结果，并设置对应 `_TREE` 相对路径；不会在过滤失败时伪造树。可选模型选择字段为 `customedModel`、`modelfinder`、`modeltest-ng`、`jmodeltest`、`prottest`、`jmodeltest-prottest`，必须与核酸/蛋白数据匹配。Roary 核心基因 profile 保留，但真实工具联调尚未完成。

## 结果与安全

`05_Phylogeny/inputs/` 为独立基因组 FASTA；`query_list.txt` 为 ANI 所需的绝对路径列表；`pubAutoTree_work/` 保存完整子任务及 `out_result/`；`pubautotree_settings.json` 保存实际 profile；`genome_tree.nwk` 为 Gcluster 验证后的树，`tree_mapping.tsv` 为叶节点映射。`09_Figures/Gcluster_phylogeny.svg` 为联合图。所有已通过输入准备的基因组用于建树，不限 GOI 阳性基因组。叶节点必须与有效基因组一一匹配；缺失、重复或不可识别时显式失败。零核心基因不会生成假树；保留子任务报告，Gcluster 建树阶段报告错误。网络版复用同一分析入口，增加核心占位率输入。

原 pubAutoTree 部分辅助脚本仍使用 shell 命令拼接，集成模式明确要求安装路径、结果路径为 ASCII 且无空格和 shell 特殊字符。任务输入文件采用标准化 ID，子任务的 cwd 为独立工作目录。Java 模型工具选择时使用任务级副本，避免写入共享安装目录。不要将未经授权的外部配置文件交给网络用户。

## 修改与验证

适配新版 OrthoFinder MCL_Orthogroups.tsv 及旧 Orthogroups.tsv，使用核心单拷贝家族实际 ID 数量判断可否继续，阈值按 ceil 计算（95% 占位率不是四舍五入）。修复默认蛋白模型、MSA 参数、tANI query list、R bootstrap 文件正则与数据标签处理、部分外部程序错误处理；仍需真实软件联调。实际 Perl 主流程+包内 trimAl 已通过模拟 Prodigal、OrthoFinder、MUSCLE、RAxML-NG 的端到端测试；ANI 为模拟子任务输出接口测试，GTDB-Tk 尚未真实运行。具体状态见 TEST_RESULTS.txt。原 alpha.6 的相似度、颜色、图例、ARG/VF、无数据库 OrthoMCL、网络版等代码保留。

