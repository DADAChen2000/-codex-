# GEO 工作流可调整阈值参数地图

这份文档只说明：哪些参数可以调、在哪里调、调了会影响什么、改完以后应该从哪个 `run_mode` 继续。

真正运行时，请修改：

```text
D:/R/GEO_transcriptome_pipeline/config/config.yaml
```

不要直接修改 `R/*.R`。

## 1. 最重要的原则

这个工作流里的大多数“阈值”都集中在 `config/config.yaml`。

最常改的是两类：

- 差异基因筛选阈值：控制哪些基因被标记为 `up/down/stable`。
- GO/KEGG 富集阈值：控制哪些通路被认为显著富集。

差异基因阈值会影响后面的富集分析，因为富集分析使用的是：

```text
change != "stable" 的差异基因
```

所以如果差异基因太少，GO/KEGG 往往也会很少或没有结果。

## 2. 差异基因筛选阈值

位置：

```yaml
# 4. DEG THRESHOLDS
deg_filter_mode: "relaxed_fdr"
logFC_cutoff: 0.5
p_cutoff: 0.1
p_value_type: "adj.P.Val"
use_adjusted_p: true
```

实际控制筛选的是：

```yaml
logFC_cutoff
p_cutoff
p_value_type
```

`p_value_type` 才是真正决定使用原始 P 值还是校正 P 值的字段。`use_adjusted_p` 应该和 `p_value_type` 保持一致：使用 `adj.P.Val` 时写 `true`，使用 `P.Value` 时写 `false`。

## 3. p_value_type 怎么理解

### 3.1 使用 FDR / 校正 P 值

```yaml
p_value_type: "adj.P.Val"
use_adjusted_p: true
```

含义：

- 使用多重检验校正后的 P 值；
- 更严格；
- 假阳性风险更低；
- 小样本 GEO 中可能结果较少，但比 raw `P.Value` 更稳健。

结果表述：

```text
FDR-controlled DEGs
FDR 控制下的差异基因
relaxed FDR DEGs
宽松 FDR 筛选结果
```

### 3.2 使用原始 P 值

```yaml
p_value_type: "P.Value"
use_adjusted_p: false
```

含义：

- 使用原始 P 值；
- 更宽松；
- 更容易得到候选基因；
- 假阳性风险更高。

结果表述：

```text
candidate DEGs
nominally significant DEGs
候选差异基因
名义显著差异基因
```

不要把 raw `P.Value` 结果说成 FDR 结果。只有 `adj.P.Val` 才是 FDR / 校正 P 值。

## 4. 三种推荐 DEG 筛选口径

### 4.1 strict_fdr：正式、严格

```yaml
deg_filter_mode: "strict_fdr"
logFC_cutoff: 1
p_cutoff: 0.05
p_value_type: "adj.P.Val"
use_adjusted_p: true
```

适合：

- 正式报告；
- 想降低假阳性；
- 样本数较多、差异较强的数据。

缺点：

- 小样本 GEO 中可能 0 个 DEG。

### 4.2 relaxed_fdr：默认推荐，宽松 FDR

```yaml
deg_filter_mode: "relaxed_fdr"
logFC_cutoff: 0.5
p_cutoff: 0.1
p_value_type: "adj.P.Val"
use_adjusted_p: true
```

适合：

- 仍想使用 FDR；
- 但严格 FDR 结果太少；
- 用于候选基因筛选；
- 作为 GEO 小样本候选分析的默认折中方案。

解释：

- 比 `strict_fdr` 更宽松；
- 比 `nominal_p` / raw `P.Value` 更稳健；
- 可以称为 relaxed FDR DEGs 或宽松 FDR 筛选结果。

### 4.3 nominal_p：候选筛选

```yaml
deg_filter_mode: "nominal_p"
logFC_cutoff: 1
p_cutoff: 0.05
p_value_type: "P.Value"
use_adjusted_p: false
```

适合：

- GEO 小样本探索；
- 候选基因筛选；
- 通路线索发现。

风险：

- 假阳性更多；
- 不能当作严格统计结论。

## 5. logFC_cutoff 怎么理解

`logFC_cutoff` 是 log2 倍数变化阈值。

常用写法：

```yaml
logFC_cutoff: 1
```

表示至少 2 倍变化，因为：

```text
2^1 = 2
```

其他常见选择：

```yaml
logFC_cutoff: 0.585
```

约等于 1.5 倍变化。

```yaml
logFC_cutoff: 0.5
```

约等于 1.41 倍变化。

如果 DEG 太少，可以考虑把 `logFC_cutoff` 从 `1` 调到 `0.5` 或 `0.585`。但阈值越宽松，候选基因越多，假阳性风险也越高。

## 6. 改差异基因阈值后怎么重新运行

如果只改这些：

```yaml
deg_filter_mode
logFC_cutoff
p_cutoff
p_value_type
use_adjusted_p
```

通常不需要重新下载 GEO，也不需要重新做表达矩阵整理。

设置：

```yaml
run_mode: "from_deg"
result_dir_override: "results/<GSE_ID>_<date>"
```

然后运行：

```r
source("run_pipeline.R")
```

它会重新生成：

```text
tables/deg_all.csv
tables/deg_filtered.csv
tables/deg_up.csv
tables/deg_down.csv
figures/volcano.png
figures/deg_heatmap.png
tables/go_result.csv
tables/kegg_result.csv
```

## 7. GO/KEGG 富集分析阈值

位置：

```yaml
# 9. ENRICHMENT SETTINGS
run_go: true
run_kegg: true
go_ontology: "ALL"
readable: true
enrich_pvalue_cutoff: 0.1
enrich_qvalue_cutoff: 0.25
```

实际用于 `clusterProfiler::enrichGO()` 和 `clusterProfiler::enrichKEGG()` 的是：

```yaml
enrich_pvalue_cutoff
enrich_qvalue_cutoff
```

含义：

- `enrich_pvalue_cutoff`：富集分析的 P 值阈值；
- `enrich_qvalue_cutoff`：富集分析的 q value 阈值，类似 FDR 控制；
- 数值越小越严格；
- 数值越大越宽松。

当前默认值是：

```yaml
enrich_pvalue_cutoff: 0.1
enrich_qvalue_cutoff: 0.25
```

更常见的严格口径可以是：

```yaml
enrich_pvalue_cutoff: 0.05
enrich_qvalue_cutoff: 0.2
```

默认放宽到 `0.1` 和 `0.25`，是为了让 GEO 小样本候选分析更容易得到富集线索。

## 8. GO/KEGG 结果太少时怎么调

先判断原因。

### 8.1 如果差异基因本身太少

优先调整 DEG 阈值，例如：

```yaml
run_mode: "from_deg"
logFC_cutoff: 0.5
p_value_type: "adj.P.Val"
p_cutoff: 0.1
```

因为富集分析的输入来自差异基因。

### 8.2 如果差异基因不少，但 GO/KEGG 仍然少

可以只调整富集阈值：

```yaml
run_mode: "from_enrichment"
enrich_pvalue_cutoff: 0.1
enrich_qvalue_cutoff: 0.25
```

或更宽松一点：

```yaml
enrich_pvalue_cutoff: 0.1
enrich_qvalue_cutoff: 0.3
```

注意：富集阈值越宽松，结果越多，但可信度下降。

### 8.3 如果 GO 有结果但 KEGG 没结果

不一定是代码错。

常见原因：

- KEGG 通路数据库比 GO 小；
- 输入基因太少；
- ENTREZID 转换失败；
- 物种 `kegg_organism` 设置错误；
- 数据本身没有显著 KEGG 通路。

## 9. 只改 GO/KEGG 阈值后怎么重新运行

如果只改：

```yaml
enrich_pvalue_cutoff
enrich_qvalue_cutoff
go_ontology
run_go
run_kegg
readable
```

可以设置：

```yaml
run_mode: "from_enrichment"
result_dir_override: "results/<GSE_ID>_<date>"
```

这样不会重新做 DEG，只会重新做富集和报告。

## 9.1 在第一次提示词中指定阈值

以后你可以在一开始就告诉 AI 助手你想用什么阈值，例如：

```text
请帮我分析 GSEXXXXX。阈值使用 relaxed_fdr：
logFC_cutoff = 0.5
p_cutoff = 0.1
p_value_type = adj.P.Val
use_adjusted_p = true
GO/KEGG 使用 enrich_pvalue_cutoff = 0.1，enrich_qvalue_cutoff = 0.25。
请先 precheck，不要直接 full。
```

AI 助手应该：

- 先 reset config；
- 设置用户指定的阈值；
- 运行 precheck；
- 不因为用户指定了阈值就跳过平台、分组和注释检查；
- 后续总结时明确写出使用的阈值。

## 10. GO ontology 参数

```yaml
go_ontology: "ALL"
```

可选：

```yaml
"BP"
"CC"
"MF"
"ALL"
```

含义：

- `BP`：Biological Process，生物过程；
- `CC`：Cellular Component，细胞组分；
- `MF`：Molecular Function，分子功能；
- `ALL`：全部。

如果想更聚焦，可以用：

```yaml
go_ontology: "BP"
```

## 11. RNA-seq counts 的低表达过滤阈值

位置：

```yaml
filter_low_expression: true
min_count: 10
min_cpm: 1
min_samples: 2
```

这些主要用于：

```yaml
data_type: "rnaseq_counts"
```

对普通 GEO 芯片表达矩阵通常不生效。

含义：

- `min_count`：至少多少 raw count；
- `min_cpm`：至少多少 CPM；
- `min_samples`：至少几个样本达到上面的要求。

如果 RNA-seq counts 低表达过滤后基因太少，可以调低：

```yaml
min_count: 5
min_cpm: 0.5
min_samples: 2
```

如果是芯片数据，一般不要管这几个。

## 12. QC 和作图参数

位置：

```yaml
top_variable_genes: 1000
heatmap_scale: "row"
show_rownames: false
show_colnames: false
volcano_label_top_n: 10
figure_width: 8
figure_height: 6
save_png: true
save_pdf: true
```

这些只影响图，不改变统计结果。

### 12.1 top_variable_genes

控制 QC 热图使用标准差最大的多少个基因。

```yaml
top_variable_genes: 1000
```

如果图太密，可以改小：

```yaml
top_variable_genes: 500
```

### 12.2 volcano_label_top_n

控制火山图标注几个最显著的基因。

```yaml
volcano_label_top_n: 10
```

如果标签太乱，可以改成：

```yaml
volcano_label_top_n: 5
```

如果不想标注：

```yaml
volcano_label_top_n: 0
```

### 12.3 figure_width / figure_height

控制图的宽高。

```yaml
figure_width: 8
figure_height: 6
```

如果热图挤，可以加大：

```yaml
figure_width: 10
figure_height: 8
```

## 13. 一般不建议随便改的参数

这些不是普通阈值，不建议为“结果太少”而随便改：

```yaml
log2_transform: "auto"
annotation_method: "auto"
annotation_package: "auto"
gene_id_type: "auto"
orgdb_package: "org.Hs.eg.db"
kegg_organism: "hsa"
```

它们影响数据解释、ID 注释和物种数据库。

只有在 precheck、annotation_check 或报错明确提示时再改。

## 14. 参数修改速查表

| 目的 | 改哪里 | 常见修改 | 推荐 run_mode |
|---|---|---|---|
| DEG 太少 | `logFC_cutoff`, `p_value_type`, `p_cutoff` | `logFC_cutoff: 0.5` 或 `p_value_type: "P.Value"` | `from_deg` |
| DEG 太多 | `logFC_cutoff`, `p_value_type`, `p_cutoff` | 使用 `adj.P.Val` 或提高 `logFC_cutoff` | `from_deg` |
| 想正式报告 | `p_value_type` | `p_value_type: "adj.P.Val"` | `from_deg` |
| 想候选筛选 | `p_value_type` | `p_value_type: "P.Value"` | `from_deg` |
| GO/KEGG 太少但 DEG 不少 | `enrich_pvalue_cutoff`, `enrich_qvalue_cutoff` | `0.1`, `0.25` | `from_enrichment` |
| GO/KEGG 太多 | `enrich_pvalue_cutoff`, `enrich_qvalue_cutoff` | `0.05`, `0.2` 或更严格 | `from_enrichment` |
| 火山图标签太乱 | `volcano_label_top_n` | `5` 或 `0` | `from_deg` |
| 热图太密 | `top_variable_genes`, `figure_width`, `figure_height` | `500`, `10`, `8` | `from_qc` 或 `from_deg` |
| RNA-seq counts 保留基因太少 | `min_count`, `min_cpm`, `min_samples` | 调低一点 | `full` 或 `from_qc` 视流程而定 |

## 15. 我的建议

如果你是为了 GEO 候选基因筛选，当前默认起点是：

```yaml
deg_filter_mode: "relaxed_fdr"
logFC_cutoff: 0.5
p_cutoff: 0.1
p_value_type: "adj.P.Val"
use_adjusted_p: true
```

如果要更严格，建议同时跑一版：

```yaml
deg_filter_mode: "strict_fdr"
logFC_cutoff: 1
p_cutoff: 0.05
p_value_type: "adj.P.Val"
use_adjusted_p: true
```

然后在结果里区分：

```text
严格 FDR 结果
候选筛选结果
```

如果 `relaxed_fdr` 仍然结果太少，再考虑临时切换到 `nominal_p` 做探索性候选筛选，并在结果里写清楚 raw P 值假阳性风险更高。
