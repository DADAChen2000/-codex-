# GEO Analysis Decision Rules

这份文件保存判断规则。`AGENTS.md` 只放硬规则；这里放更详细的解释。

## 1. 平台选择

必须查看：

```text
metadata/platform_candidates.csv
```

如果只有一个平台，可以继续，但仍要报告 GPL 编号、样本数和 feature 数。

如果有多个平台，必须问用户。不要默认选第一个。

优先参考：

- 用户研究目标
- 样本数最多的平台
- 是否为目标物种
- 是否有可用注释包
- GEO 页面和原文说明

## 2. 分组判断

必须查看：

```text
metadata/sample_metadata_raw.csv
metadata/group_column_candidates.csv
metadata/group_check.csv
```

不能只依赖关键词。必须结合：

- title
- source_name_ch1
- characteristics_ch1
- GEO 页面
- 原文方法

如果自动分组不可靠，建议使用 `manual_group_file`。

reset 模板默认不应预设分组关键词。分组关键词必须基于当前 GSE 的 `sample_metadata_raw.csv` 和 `group_column_candidates.csv` 来填写。

如果样本数很少、样本来源复杂、或分组描述不清楚，优先建议人工确认或使用 `manual_group_file`。

## 3. 宽泛关键词

以下关键词容易误分组：

```text
human
cell
sample
treated
patient
normal
control
disease
tumor
cancer
case
```

不是绝对不能用，但必须提醒用户，并检查 `group_check.csv`。

如果关键词太宽泛，AI 助手必须提醒用户可能误分组，并建议改用更具体关键词或 `manual_group_file`。

## 4. 样本数风险

建议提醒：

- 任一组样本数 < 3：统计稳定性较弱。
- 任一组样本数 = 1：标记为高风险。
- 组间样本数差异很大：解释时要谨慎。

样本数少本身不是自动中断条件。对于 GEO 候选基因筛选，`n < 3` 或 `n = 1` 时可以继续分析，但结果应写成候选基因或探索性线索，不要夸大为稳定的正式结论。

## 5. 复杂设计风险

如果样本信息中出现以下信息，必须暂停：

```text
paired
matched
patient
batch
time
dose
before
after
treated
untreated
cell line
tissue
stage
subtype
sex
age
```

当前默认流程只适合：

```r
design <- model.matrix(~ Group)
```

复杂设计需要专门设计矩阵。

复杂设计可以先做探索性二分组分析，用于观察候选线索；但必须明确风险。正式分析需要修改设计矩阵，不能只改分组关键词。

## 6. 注释判断

必须查看：

```text
metadata/annotation_info.txt
metadata/annotation_ids_preview.csv
```

关键字段：

```text
annotation_package_loaded
selected_keytype
keytype_overlap_rows
keytype_overlap_ratio
overlap_rows
overlap_ratio
```

建议规则：

- `overlap_rows = 0`：必须停止。
- `overlap_ratio < 0.2`：建议停止并排查注释。
- `overlap_ratio < 0.5`：必须警告并让用户确认。
- `selected_keytype` 明显不符合平台 ID 类型：暂停排查。

## 7. symbol 为空

`feature_id` 有值但 `symbol` 为空，通常表示该 feature 未能匹配到 gene symbol。

这不是表达矩阵缺失，也不一定是流程错误。

但这类 feature 通常不能进入 GO/KEGG，因为缺少可转换的基因 ID。

## 8. 差异基因数量异常

需要提醒用户：

- DEG = 0：可能阈值过严、分组错误、样本太少或数据差异弱。
- DEG 极多：可能阈值太宽、分组错误、批次效应或数据未正确标准化。
- 只用 `P.Value` 会比 `adj.P.Val` 宽松，假阳性风险更高。

DEG 筛选口径建议分三类：

```yaml
deg_filter_mode: "strict_fdr"
logFC_cutoff: 1
p_cutoff: 0.05
p_value_type: "adj.P.Val"
use_adjusted_p: true
```

严格 FDR 控制，适合正式分析，但小样本 GEO 中可能没有 DEG。

```yaml
deg_filter_mode: "relaxed_fdr"
logFC_cutoff: 0.5
p_cutoff: 0.1
p_value_type: "adj.P.Val"
use_adjusted_p: true
```

仍使用校正后 P 值，但更宽松，可用于候选筛选。

```yaml
deg_filter_mode: "nominal_p"
logFC_cutoff: 1
p_cutoff: 0.05
p_value_type: "P.Value"
use_adjusted_p: false
```

使用 raw P.Value，适合候选基因筛选和探索性通路分析，但假阳性风险更高。

当前默认使用 `relaxed_fdr`。它使用 `adj.P.Val`，比 `strict_fdr` 更宽松，比 raw `P.Value` 更稳健，适合作为 GEO 候选基因筛选的折中方案。

如果使用 `P.Value`，不要说成 FDR 控制结果，可以称为候选差异基因、名义显著差异基因、candidate DEGs 或 nominally significant DEGs。如果使用 `adj.P.Val`，才可以称为 FDR-controlled DEGs。`relaxed_fdr` 可以称为 relaxed FDR DEGs 或宽松 FDR 筛选结果。

## 9. 富集结果为空

GO/KEGG 为空不一定是代码错误。

常见原因：

- 差异基因太少
- ENTREZID 转换失败
- 物种设置错误
- 阈值过严
- 数据本身无显著富集

必须检查：

```text
metadata/enrichment_input_info.txt
tables/go_result.csv
tables/kegg_result.csv
```

## 10. Warning 判断

通常可解释为非致命：

```text
select() returned 1:many mapping between keys and columns
fortify(... by = x ...)
```

需要认真处理：

```text
object not found
no such file
cannot open URL
failed
there is no package called
annotation overlap_rows = 0
no available ENTREZID
empty plot object
```

如果只是 Pandoc 不可用导致 `report.html` 渲染失败，不代表 DEG、tables、figures 都失败。应检查 `metadata/report_render_error.txt`，并确认结果表和图片是否已经生成。

## 11. GSE14789 经验

GSE14789 这类情况可以作为规则参考：

- `Normal = 1`、`Disease = 3` 时，不因样本数少自动中断，但必须标记为高风险。
- 严格 FDR 结果为 0 DEG 时，不代表流程失败。
- 如果用户目标是候选基因筛选，可以选择 `nominal_p` 口径。
- raw P 结果只能作为候选线索，不等同于严格 FDR 结果。
- 报告失败如果只是 Pandoc 问题，不代表 DEG、tables、figures 失败。
