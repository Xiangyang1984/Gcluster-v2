# Gcluster v3 alpha.18 — 基因组格式自动识别及注释策略

## 默认参数

- `--annotation-mode auto`：根据每个输入文件的实际内容，选择已有 CDS 注释或 Prodigal 基因预测。GenBank/GFF3 文件只要有 CDS feature，即保留原有 CDS；同一文件内无 CDS 的 contig 保留其核苷酸序列，但不补充预测。FASTA 或完全没有 CDS feature 的 GenBank/GFF3 文件，预测所有 contig。
- `--prodigal-mode meta`：仅在需要运行 Prodigal 时生效。也支持 `single`。
- `--annotation-mode prodigal`：忽略所有原有 CDS 坐标、翻译及功能名称，对所有输入文件的全部 contig 重新预测蛋白编码基因。
- `--annotation-mode fill-missing`：可选的旧版行为，保留已有 CDS 并对无 CDS 的 contig 补充预测。

GenBank（LOCUS）、FASTA（>）、内嵌 FASTA 的 GFF3（##gff-version 3）通过首个非空内容行识别；文件扩展名仅用于整理展示名称。gzip 通过文件头魔数识别。允许 UTF-8 BOM。标准格式必须包含合法核苷酸序列。不能解析或没有有效翻译蛋白的基因组按原有流程标记失败，不静默混入新注释。缺少 translation 的有效 CDS 使用其已有坐标、codon_start 和 transl_table 翻译，而非重新预测。原有 pseudo/partial 处理规则不变。`--include-rna` 显式要求保留原有 RNA 注释时，即便强制 Prodigal 预测也保留这些 RNA 特征；Prodigal 仅预测蛋白编码基因。

## 命令

```bash
# 默认：GenBank 注释优先，未注释基因组使用 Prodigal meta
perl Gcluster.pl run -d genomes -db aioB.fasta -o result_auto -t 30

# 全部重新进行 Prodigal 基因预测
perl Gcluster.pl run -d genomes -db aioB.fasta -o result_prodigal -t 30 --annotation-mode prodigal

# 全部强制使用 single 模式（短序列可能失败）
perl Gcluster.pl run -d genomes -db aioB.fasta -o result_single -t 30 --annotation-mode prodigal --prodigal-mode single

# 仅补充没有 CDS 的 contig
perl Gcluster.pl run -d genomes -db aioB.fasta -o result_fill -t 30 --annotation-mode fill-missing
```

## 结果核查

新增 `01_Genomes/annotation_provenance.tsv`，逐个输入基因组记录识别格式、请求策略、实际策略、Prodigal 模式、contig 数量、有 CDS 的 contig 数量、原始 CDS 数量、保留 CDS 数量、计划送入 Prodigal 的 contig 数量、新预测 CDS 数量、处理状态及报错原因。`predicted_contigs` 是计划/提交给 Prodigal 的 contig 数量；若运行失败，应结合 `status` 和 `note` 判断，不代表预测成功。`prodigal_mode` 是配置参数，不代表工具实际调用。`effective_strategy=existing_annotation` 且 `predicted_contigs=0` 表示没有调用 Prodigal。基因组名称和来源可通过 `genome_manifest.tsv` 查询。`00_Project/parameters.json` 记录运行参数。

必须重新执行 `run` 才能改变注释策略；`recluster`、`similarity`、`plot` 不重新预测基因。后续 GOI 检索、同源家族聚类、共享核心基因选择及绘图继续使用同一份准备后的 CDS/蛋白数据。pubAutoTree core 共享预计算流程不变；marker/tANI 模式保留各自的独立流程。未改变 alpha.17 同源家族分析及绘图模块。

## 测试

`python tests/alpha18_test.py`：6 个专项测试（模拟 Prodigal，覆盖错后缀、无后缀、gzip+ BOM、已有 CDS、缺 CDS、强制预测、补充预测、混合输入、失败记录和 GFF3）。`python tests/alpha17_test.py`：2 个专项回归。`python tests/smoke_test.py`：4 项回归，包含纯 Python local/global 端到端测试。另使用实际 `tests/gbk` 的9个基因组验证预处理，全部成功，不调用 Prodigal，提取31,352条蛋白。真实 Prodigal/OrthoFinder/pubAutoTree 外部工具端到端尚未重新运行。
