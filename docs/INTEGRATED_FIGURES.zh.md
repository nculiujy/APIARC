# 联合分析的图：作用与读法

本文只讲联合分析（`0_stats`、`2_motif`、`4_common`）产出的 12 个 PDF：每张图画什么、回答哪个问题、
哪里容易读错。

路径与预览对应 `GSE140552` 这套结果：

```
result/Integrated/GSE140552__GSE140552/GRCm38-gencode/{0_stats,2_motif,4_common}/plots/
```

当前在跑的 `GSE85632__GSE95517` 换成
`result/Integrated/GSE85632__GSE95517/GRCm38-gencode/` 即可，文件名一致，页数不同（见第六节）。

每张图下面嵌的是该 PDF 的第一页，70 dpi PNG 放在 `docs/_figures/`，只用于看版式；多页图的其余页在
折叠块里。引用数字时仍以 PDF 和对应的表为准。

`1_enrichment` 与 `3_enhancer` 不出图，只有表（原因见第四节）。所有图用 base R 画，PDF 是矢量，
页面尺寸随比较数和基因数变化，页数不是固定的。

---

## 一、0_stats：差异结合与差异表达的关系（5 个文件，各 1 页）

这五张图读的是 `0_stats/tables/stats_summary.tsv` 里的行，图上的 OR、CI、n 都能在表里查到同一个数。

### `fig4_evidence.pdf`

2×2 四面板，一页给出三条证据：

- 左上：H3 重叠的 odds ratio 森林图，x 轴为 OR（对数轴），竖向虚线是 OR = 1，实心点表示 95% CI 不跨 1。
- 右上：`promoter` 区域按结合变化方向（`diff_down` / `diff_up`）分组的 RNA `log2FC` 箱线，叠加单基因散点。
- 左下：`promoter` 的十分位剂量响应，x 是该十分位的平均 ChIP `log2FC`，y 是对应基因的平均 RNA `log2FC`，
  竖线是 RNA 均值的 CI。
- 右下：`promoter` 的 ChIP 与 RNA `log2FC` 散点，不按方向过滤；少于 10 个基因时写 `too few genes`，点数 > 2 时加一条线性拟合。

用途：不翻表就能判断"结合变化有没有伴随表达变化"。某个面板样本不足时会写
`too few genes` / `no decile data` / `no test available`，那不是画错，是该分层没有可画的行。

<img src="_figures/fig4_evidence.png" width="620">

### `fig4_forest.pdf`

`all`、`promoter`、`distal` 三个分层的 OR 森林图并排。蓝实心点表示 CI 不跨 1，空心表示跨 1。
用途：看关联在分层后是否还成立，以及启动子和远端哪一端更强。

行数等于该分层有检验的比较数。没有共同基因的比较不成行，所以三栏的行数可以不一样。

<img src="_figures/fig4_forest.png" width="620">

### `fig4_distribution_promoter.pdf` / `fig4_distribution_distal.pdf`

箱线加抖动散点，y 是 RNA `log2FC`，两组分别是结合下降（`diff_down`）和结合上升（`diff_up`）的区域所对应的基因。
用途：看方向是否成对——结合下降的那批基因，表达是不是也偏低。

箱体用该分层全部差异结合基因（`diff_up` 与 `diff_down` 都在），不再按 RNA 是否显著过滤；点的个数就是参与统计的基因数。

<img src="_figures/fig4_distribution_promoter.png" width="480">

<img src="_figures/fig4_distribution_distal.png" width="480">

### `fig4_dose_response.pdf`

每个面板一个 `mark × comparison × region_type`。把区域按 ChIP `log2FC` 分十分位，x 是各十分位的平均 ChIP `log2FC`，
y 是这些区域对应基因的平均 RNA `log2FC`，竖线是 y 的 CI，折线把十分位连起来。
用途：看剂量-反应的形状，单调上升、单调下降还是平的。

x 跨度接近 0 的比较（没有差异结合）会被剔除，所以面板数少于"比较数 × 分层数"。
缺面板说明该比较没有差异结合区域，不是流程报错。

<img src="_figures/fig4_dose_response.png" width="620">

---

## 二、2_motif：把 motif 落到基因（1 个文件，11 页）

### `tf_gene_network.pdf`

每页一个 `mark × comparison × region_type × category`（`category` 是 `diff_up` 或 `diff_down`）。
左列是 TF（来自 `robust = true` 的 motif 矩阵），右列是基因（只取 `common_genes.tsv` 里 `concordant = true` 的），
边表示该基因的关联区域在中心 200 bp 窗口内被 FIMO 命中过该 motif，且命中区域数不少于 `min_hit_regions`（默认 2）。
边宽按该 TF 在该基因上的最佳 FIMO p 值。每页最多 12 个 TF、24 个基因，超出的部分看表。

用途：把"这批区域富集了 HSF motif"变成"哪些基因的哪条区域上有位点"，是区域级 motif 与基因级结果的连接点。

读的时候注意：

- 边只说明位点存在，不说明调控发生；证据等级在表里写作 `region_hit`。
- 同一个 motif 在所有边上的 q 值相同（q 属于矩阵），所以能比较的是边宽，不是边的有无。
- 没有边就不生成页面，页数等于"有边的 key 数"。

<img src="_figures/tfnet_p01.png" width="460">

<details>
<summary>其余 10 页（p02–p11）</summary>

<img src="_figures/tfnet_p02.png" width="460">
<img src="_figures/tfnet_p03.png" width="460">
<img src="_figures/tfnet_p04.png" width="460">
<img src="_figures/tfnet_p05.png" width="460">
<img src="_figures/tfnet_p06.png" width="460">
<img src="_figures/tfnet_p07.png" width="460">
<img src="_figures/tfnet_p08.png" width="460">
<img src="_figures/tfnet_p09.png" width="460">
<img src="_figures/tfnet_p10.png" width="460">
<img src="_figures/tfnet_p11.png" width="460">

</details>

每页标题第二行给出 mark、比较、区域与方向，页序以 PDF 为准。

---

## 三、4_common：共同基因层（6 个文件，34 页）

### `scatter_change.pdf`

每页左右两栏分别是 `promoter` 和 `distal`，按比较分页。x 是 ChIP 平均 `log2FC`，y 是 RNA `log2FC`；
实心蓝点是同向上升，实心红点是同向下降，空心灰点是方向不一致（`concordant = false`）；图例给三类计数。
底部两行是 Spearman rho：`rho (all genes)` 与 `rho (common)`。

用途：看共同基因落在哪个象限，以及整体相关有多强。

注意 `rho (common)` 是在两个变量都被用来筛选之后算的，不能当作相关性检验，引用时用 `rho (all genes)`。
图上第二行注释也是这个意思。

<img src="_figures/scatter_p01.png" width="620">

<details>
<summary>其余 3 页（p02–p04）</summary>

<img src="_figures/scatter_p02.png" width="620">
<img src="_figures/scatter_p03.png" width="620">
<img src="_figures/scatter_p04.png" width="620">

</details>

### `line_expression.pdf`

x 是样本条件，按表达矩阵的列顺序排（GSE140552 为 `veh`、`TGFb2h`、`TGFb12h`；GSE85632 为 `24h_DOX`、`no_DOX`），
y 是 `log2(normalized counts + 1)`。粗线是 ChIP up / down 两组的中位数，色带是该组的四分位距，灰虚线是全基因的中位数。
组内基因多于 1 个才画色带；`concordant` 基因少于 5 个时只写一行提示。

用途：看共同基因在时间轴上是否随结合变化同向移动，以及两组是否分得开。

<img src="_figures/line_p01.png" width="620">

<details>
<summary>其余 3 页（p02–p04）</summary>

<img src="_figures/line_p02.png" width="620">
<img src="_figures/line_p03.png" width="620">
<img src="_figures/line_p04.png" width="620">

</details>

### `heatmap_expression.pdf`

每页一个 `region_type`。行是 `concordant` 基因里表达变化最大的前 N 个（默认 100），按表达谱做层次聚类；
列是样本，顺序与表达矩阵一致（GSE140552 为 `veh`/`TGFb2h`/`TGFb12h` 各两个重复）；
颜色是 z-score（蓝低、白中、橙高），左侧色条标 ChIP up / down。

用途：检查共同基因是否分成"随诱导上升"和"随诱导下降"两块，以及有没有明显离群样本。

标题写的是 `top 100 of N concordant genes`。行数少于 100 说明该组合本来就只有这么多基因，不是被截断。

<img src="_figures/heat_p01.png" width="460">

<details>
<summary>其余 7 页（p02–p08）</summary>

<img src="_figures/heat_p02.png" width="460">
<img src="_figures/heat_p03.png" width="460">
<img src="_figures/heat_p04.png" width="460">
<img src="_figures/heat_p05.png" width="460">
<img src="_figures/heat_p06.png" width="460">
<img src="_figures/heat_p07.png" width="460">
<img src="_figures/heat_p08.png" width="460">

</details>

### `box_signal.pdf`

每页左右两栏是 `promoter` 和 `distal`。x 是该比较实际测到的时间点，y 是 `log2(normalized counts + 1)`；
蓝箱是 ChIP up 的区域，红箱是 ChIP down 的区域，点是单条区域。只画该比较覆盖的时间点。

用途：确认共同基因对应的区域在 ChIP 信号上确实有变化。没有这张图，共同基因看起来只是"表达和结合各自显著"，
看不出信号强弱是否随时间走。

<img src="_figures/box_p01.png" width="620">

<details>
<summary>其余 3 页（p02–p04）</summary>

<img src="_figures/box_p02.png" width="620">
<img src="_figures/box_p03.png" width="620">
<img src="_figures/box_p04.png" width="620">

</details>

### `enrichment_bar.pdf`

每页一个 key（`mark × comparison × region_type`）。横向条是显著 term（FDR < 0.05），条长是 `-log10(FDR)`，
颜色按 ontology 区分（BP 橙、KEGG 蓝，出现 MF/CC 时另有配色），条末数字是命中的基因数，按 FDR 排序取前 `max_bar_terms`（默认 20）个。

用途：比较 term 之间的富集强度。二部图只能看出"谁连谁"，看不出哪个 term 更强，这张图补的就是强弱。

<img src="_figures/ebar_p01.png" width="560">

<details>
<summary>其余 6 页（p02–p07）</summary>

<img src="_figures/ebar_p02.png" width="560">
<img src="_figures/ebar_p03.png" width="560">
<img src="_figures/ebar_p04.png" width="560">
<img src="_figures/ebar_p05.png" width="560">
<img src="_figures/ebar_p06.png" width="560">
<img src="_figures/ebar_p07.png" width="560">

</details>

### `network.pdf`

每页一个 key。左边是 term（标签带 `[BP]` / `[KEGG]` 前缀），右边是基因，边表示该基因属于该 term，
边宽按 `-log10(FDR)`。每页 term 按 ontology 分别限额，基因也有上限，完整边表在
`4_common/tables/network_edges.tsv`。

用途：看哪些基因把哪些 term 连起来。两个基因共享一个 term 时，在这张图上是一个"V"形，
比在表里比对两行更直观。

<img src="_figures/net_p01.png" width="460">

<details>
<summary>其余 6 页（p02–p07）</summary>

<img src="_figures/net_p02.png" width="460">
<img src="_figures/net_p03.png" width="460">
<img src="_figures/net_p04.png" width="460">
<img src="_figures/net_p05.png" width="460">
<img src="_figures/net_p06.png" width="460">
<img src="_figures/net_p07.png" width="460">

</details>

---

## 四、没有图的两个阶段

`1_enrichment` 只产出 `go_kegg.tsv`（每个区域集的 term、OR、CI、FDR）和 `differential_vs_static.tsv`
（同一 term 在 diff 集与 static 集的 OR/FDR 并排）。`3_enhancer` 只产出 `links` 与 `distance_bins.tsv`
（按 TSS 距离分箱的 OR、CI、FDR）。

这两步的结论是数值，表格比图更直接；联合分析的图集中在"结合 → 表达"这条链上，
富集与距离的强度如果需要展示，引用对应的表即可。

---

## 五、图与数据表的对应

| 图 | 主要数据表 |
|---|---|
| `fig4_evidence.pdf`、`fig4_forest.pdf` | `0_stats/tables/stats_summary.tsv` |
| `fig4_distribution_*.pdf` | `0_stats/tables/gene_table.tsv`（基因级长表） |
| `fig4_dose_response.pdf` | `0_stats/tables/dose_response.tsv` |
| `tf_gene_network.pdf` | `2_motif/tables/tf_gene_edges.tsv`、`tf_gene_summary.tsv` |
| `scatter_change.pdf`、`line_expression.pdf`、`heatmap_expression.pdf`、`box_signal.pdf` | `4_common/tables/common_genes.tsv`、`signal_by_region.tsv` |
| `enrichment_bar.pdf` | `4_common/tables/go_kegg_common.tsv` |
| `network.pdf` | `4_common/tables/network_edges.tsv`、`network_nodes.tsv` |

---

## 六、读图注意

1. 页数随数据变。缺页通常表示该 key 没有通过门槛的项（没有共同基因、没有显著 term、没有 motif 命中），
   脚本对这些情况写一行灰字或直接不生成页面，不报错。
2. 图只画通过门槛的集合：富集至少 10 个基因、motif 至少 50 个区域。所以 `promoter` 端常有图，
   `diff_up` 的 promoter 端常常整段没有——门槛使然，不是漏画。
3. 两张网络图都是二部图，边表示"属于"或"命中"，不代表调控关系或强度。
4. `0_stats` 的图与 `stats_summary.tsv` 是同一批数字；图上的 OR、n、FDR 都能在表里定位到行。
5. 本文预览与页数按 GSE140552（11 页 TF 网络、7 页 term 网络、7 页富集条形、8 页热图）。
   `GSE85632__GSE95517` 下页数少得多：`0_stats` 各 1 页、TF 网络 1 页、`scatter`/`line`/`box` 各 1 页
   （左右两栏写在同一页）、热图 2 页、term 网络与富集条形各 1 页。换数据集后先 `pdfinfo` 看页数。

---

## 七、生成与重跑

| 图 | 规则 | 脚本 |
|---|---|---|
| `0_stats/plots/*.pdf` | `integrated_figures` | `workflow/scripts/Integrated/stats/0_4_plots.R` |
| `2_motif/plots/tf_gene_network.pdf` | `integrated_motif_figures` | `workflow/scripts/Integrated/motif/tf_gene_figures.R` |
| `4_common/plots/{scatter,line,heatmap,box}*.pdf` | `integrated_common_figures` | `workflow/scripts/Integrated/common/common_figures.R` |
| `4_common/plots/{network,enrichment_bar}.pdf` | `integrated_common_network` | `workflow/scripts/Integrated/common/network_figures.R` |

单独重画某一张，把对应规则名给 `snakemake` 即可；这些规则只读表，不重算统计，所以改图不会改动任何数值。

页面预览的 PNG 由 PDF 以 70 dpi 重新渲染：

```
pdftoppm -png -r 70 -singlefile <pdf> docs/_figures/<name>
pdftoppm -png -r 70 <pdf> /tmp/p     # 多页，再按页序重命名为 <prefix>_p01.png
```
