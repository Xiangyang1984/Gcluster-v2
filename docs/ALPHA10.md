# alpha.10 — 侧翼区域独立配色

Global 模式仍然先进行全基因组同源家族推导，并将家族成员 ID 映射到指定 GOI 的侧翼区域。颜色分配是独立的展示步骤，不改变家族 ID、家族成员表、核心基因筛选、相似度或进化树。

每次绘图时，从整个项目实际提取的侧翼非锚点基因重新分配颜色。按侧翼区域（或含侧翼区域的基因组）出现次数降序排列，同频率按家族 ID 排序。默认 palette 从原 RGB 配置文件首个可用颜色开始，跳过保留的视觉角色颜色及有效的手动覆盖颜色。GOI 锚点使用独立 GOI_FILL_COLOR，只作为锚点出现的家族不占普通色库位置。全局存在而侧翼只出现一个不同 Gene_ID 的家族使用 SINGLETON_COLOR；同一个物理基因因窗口重叠出现多次不构成多成员家族。低频过滤家族及未分配家族不占普通颜色序号。手动指定的侧翼家族颜色优先于自动规则。只在锚点出现的家族颜色覆盖被忽略并记录；不在提取区域中的家族覆盖仍报错。

--color-frequency-unit region 分母为提取区域总数；genome 分母为包含提取区域的不同基因组数，不含没有 GOI 区域的基因组。统计包括不完整区域；分页及合并展示不会改变统计或重新分配颜色。所有 GOI、分页、宿主树/相似性树联合图及 HTML 使用同一份项目颜色映射。同一家族在不同独立项目或不同侧翼范围内的颜色不保证相同。

已有 alpha.9 项目可直接运行：

```bash
perl Gcluster.pl -o Gcluster_result --plot-only --color-mode palette --legend all
```

检查 09_Figures/gene_family_colors.tsv 的 flank_unique_genes、automatic_color_rank 字段及 family_color_scope.json。后者记录配色范围、分母、锚点家族及忽略的覆盖项。独立图例不再为仅作锚点的家族重复显示普通填充色。

测试：python tests/alpha10_test.py。使用纯 Python 精确匹配测试后端和已有 Newick 树测试结果关联及重绘，不需要真实外部聚类工具。
