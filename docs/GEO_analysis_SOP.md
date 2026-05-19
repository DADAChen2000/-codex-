# GEO Analysis SOP

这是给用户看的操作说明。AI 助手硬规则见项目根目录 `AGENTS.md`，详细判断规则见 `docs/decision_rules.md`。

## 1. 新 GSE 的安全起点

换新 GSE 时，先把：

```text
config/config_reset_template.yaml
```

复制为：

```text
config/config.yaml
```

然后至少修改：

```yaml
gse_id: "GSEXXXXX"
species: "human"
kegg_organism: "hsa"
orgdb_package: "org.Hs.eg.db"
```

如果是小鼠：

```yaml
species: "mouse"
kegg_organism: "mmu"
orgdb_package: "org.Mm.eg.db"
```

第一次保持：

```yaml
run_mode: "precheck"
result_dir_override: ""
eset_index: "auto"
gpl_number: "auto"
group_source_column: "auto"
control_keywords: []
treatment_keywords: []
annotation_method: "auto"
annotation_package: "auto"
```

这里的 `control_keywords: []` 和 `treatment_keywords: []` 表示新 GSE 开始时暂时不自动猜分组。正确流程是先运行 precheck，再查看样本信息后填写关键词。

## 2. 第一次运行 precheck

在 RStudio 中打开 `.Rproj` 后运行：

```r
source("run_pipeline.R")
```

或者在项目根目录下运行。

precheck 后看：

```text
results/<GSE_ID>_<date>/metadata/geo_overview.txt
results/<GSE_ID>_<date>/metadata/platform_candidates.csv
results/<GSE_ID>_<date>/metadata/sample_metadata_raw.csv
results/<GSE_ID>_<date>/metadata/group_column_candidates.csv
```

## 3. 平台选择

看：

```text
platform_candidates.csv
```

确认：

- 有几个平台
- 每个平台 GPL 编号
- 每个平台样本数
- 每个平台 feature 数
- 是否能找到注释包

如果只有一个平台，可以填写：

```yaml
eset_index: 1
gpl_number: "GPLxxxx"
```

如果多个平台，不要随便选，要结合研究目的和样本信息确认。

## 4. 分组确认

看：

```text
sample_metadata_raw.csv
group_column_candidates.csv
```

选择合适的分组列，例如：

```yaml
group_source_column: "title"
```

设置关键词：

关键词必须基于当前 GSE 的样本信息填写。不要在没有看 `sample_metadata_raw.csv` 和 `group_column_candidates.csv` 前乱填。

关键词可以写成一行：

```yaml
control_keywords: ["Normal", "Control"]
treatment_keywords: ["Disease", "Tumor"]
```

也可以写成多行：

```yaml
control_keywords:
  - "Normal"
  - "Control"
treatment_keywords:
  - "Disease"
  - "Tumor"
```

如果自动分组不可靠，用手动分组文件：

```yaml
manual_group_file: "data/manual_group.csv"
```

宽泛关键词容易误分组，例如：

```text
human
cell
sample
treated
control
disease
tumor
cancer
```

如果样本数很少，或分组描述不清楚，优先人工确认或使用 `manual_group_file`。

格式：

```csv
sample_id,Group
GSMxxxxxx,Normal
GSMyyyyyy,Disease
```

## 5. 排除不用的样本

如果只想排除少数样本：

```yaml
exclude_samples:
  - "GSMxxxxxx"
  - "GSMyyyyyy"
```

如果只想保留指定样本：

```yaml
include_samples:
  - "GSM111111"
  - "GSM222222"
  - "GSM333333"
```

改完样本后必须重新检查 `group_check.csv`。

## 6. 运行到 group_check

设置：

```yaml
run_mode: "full"
stop_after_download: false
stop_after_group_check: true
stop_after_annotation_check: true
```

运行：

```r
source("run_pipeline.R")
```

然后检查：

```text
metadata/group_check.csv
metadata/group_info.txt
```

确认每个样本分组正确后再继续。

## 7. 运行到 annotation_check

确认分组后设置：

```yaml
stop_after_group_check: false
stop_after_annotation_check: true
```

运行：

```r
source("run_pipeline.R")
```

然后检查：

```text
metadata/annotation_info.txt
metadata/annotation_ids_preview.csv
```

重点看：

```text
annotation_package_loaded
selected_keytype
keytype_overlap_rows
keytype_overlap_ratio
overlap_rows
overlap_ratio
```

如果 `overlap_rows = 0`，不要继续。

## 8. 完整运行

分组和注释都确认后：

```yaml
stop_after_group_check: false
stop_after_annotation_check: false
stop_after_qc: false
```

运行：

```r
source("run_pipeline.R")
```

主要结果：

```text
report/report.html
tables/deg_all.csv
tables/deg_filtered.csv
tables/deg_up.csv
tables/deg_down.csv
tables/go_result.csv
tables/kegg_result.csv
figures/
```

## 9. 修改阈值

常用参数：

```yaml
deg_filter_mode: "relaxed_fdr"
logFC_cutoff: 0.5
p_cutoff: 0.1
p_value_type: "adj.P.Val"
use_adjusted_p: true
enrich_pvalue_cutoff: 0.1
enrich_qvalue_cutoff: 0.25
```

这是当前默认推荐口径：宽松 FDR。它使用 FDR / 校正 P 值，比 `strict_fdr` 更宽松，比 raw `P.Value` 更稳健，适合作为 GEO 候选基因筛选的折中方案。

如果想探索更多候选基因，可以临时改用 raw P 值：

```yaml
deg_filter_mode: "nominal_p"
p_value_type: "P.Value"
use_adjusted_p: false
```

当前建议把 DEG 筛选口径分成三类：

```yaml
deg_filter_mode: "strict_fdr"
logFC_cutoff: 1
p_cutoff: 0.05
p_value_type: "adj.P.Val"
use_adjusted_p: true
```

适合正式分析，但小样本 GEO 中可能没有 DEG。

```yaml
deg_filter_mode: "relaxed_fdr"
logFC_cutoff: 0.5
p_cutoff: 0.1
p_value_type: "adj.P.Val"
use_adjusted_p: true
```

当前默认推荐。仍使用 FDR，但阈值更宽松，可用于候选筛选。可以称为 relaxed FDR DEGs 或宽松 FDR 筛选结果。

```yaml
deg_filter_mode: "nominal_p"
logFC_cutoff: 1
p_cutoff: 0.05
p_value_type: "P.Value"
use_adjusted_p: false
```

适合候选基因筛选和探索性通路分析，但假阳性风险更高。正式报告更推荐优先使用 FDR / `adj.P.Val`。

`p_value_type` 才是真正决定使用 `P.Value` 还是 `adj.P.Val` 的字段；`use_adjusted_p` 应该和它保持一致。`P.Value` 结果不能说成 FDR 结果，只有 `adj.P.Val` 才是 FDR / 校正 P 值。

默认 GO/KEGG 富集阈值也改为相对宽松：

```yaml
enrich_pvalue_cutoff: 0.1
enrich_qvalue_cutoff: 0.25
```

更常见的严格口径可以是：

```yaml
enrich_pvalue_cutoff: 0.05
enrich_qvalue_cutoff: 0.2
```

如果 DEG 本身很少，应优先调整 DEG 阈值，而不是只放宽 GO/KEGG 阈值；如果 DEG 已经不少但富集结果少，再考虑调整富集阈值。

### 在第一次提示词中指定阈值

以后可以在一开始告诉 AI：

```text
请帮我分析 GSEXXXXX。阈值使用 relaxed_fdr：
logFC_cutoff = 0.5
p_cutoff = 0.1
p_value_type = adj.P.Val
use_adjusted_p = true
GO/KEGG 使用 enrich_pvalue_cutoff = 0.1，enrich_qvalue_cutoff = 0.25。
请先 precheck，不要直接 full。
```

AI 应该先 reset config，再设置这些阈值，然后运行 precheck；不能因为用户指定了阈值就跳过平台、分组和注释检查。后续结果总结时必须写清楚本次使用的阈值。

只改阈值时不需要重新下载 GEO：

```yaml
run_mode: "from_deg"
result_dir_override: "results/<GSE_ID>_<date>"
```

## 10. 解释结果时必须确认方向

如果：

```yaml
group_levels:
  - "Normal"
  - "Disease"
```

则：

```text
logFC > 0 表示 Disease 相对 Normal 高表达
logFC < 0 表示 Disease 相对 Normal 低表达
```

## 11. 复杂设计提醒

当前默认流程是简单二分组：

```r
design <- model.matrix(~ Group)
```

如果是配对、多时间点、多剂量、多处理组、批次效应、细胞系和组织混合，不要直接当作正式二分组结果解释。

复杂设计可以先做探索性二分组分析，用来粗略寻找候选线索，但必须明确写出风险。正式分析需要修改设计矩阵，不能只改 `control_keywords` 和 `treatment_keywords`。

小样本也是风险提醒，不是自动中断条件。任一组 `n < 3` 时统计稳定性较弱；任一组 `n = 1` 时属于高风险。对于 GEO 候选基因筛选可以继续，但结果应称为候选线索或探索性结果。

## 12. 结果总结时看什么

至少总结：

- GSE 编号
- GPL 平台
- 物种
- 样本数和分组
- 差异分析方法
- 比较方向
- 阈值
- 上调/下调基因数
- GO/KEGG 是否有结果
- 报告路径
- warning 和风险点

如果使用 `P.Value`，结果应称为候选差异基因或名义显著差异基因，不要说成 FDR 控制结果。如果严格 FDR 为 0，但 nominal P 有结果，可以双轨报告：

```text
严格 FDR 结果：0 DEG
当前候选筛选口径：若干 candidate DEGs
富集分析基于候选基因，解释需要谨慎
```

如果 `report.html` 因 Pandoc 不可用而失败，不代表 DEG、tables、figures 失败。先检查：

```text
metadata/report_render_error.txt
tables/
figures/
```

GSE14789 的经验：`Normal = 1`、`Disease = 3` 时不中断流程，但要提醒高风险；严格 FDR 为 0 不代表流程失败，可以根据研究目的改用 `nominal_p` 做候选筛选。
