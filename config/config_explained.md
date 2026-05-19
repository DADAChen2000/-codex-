# config.yaml 配置说明

这个文件用于解释 `config.yaml` 里每一块参数的作用。真正运行时，R 读取的是 `config.yaml`，不是这个说明文件。

## 配置文件的顺序有没有影响？

一般没有影响。

`config.yaml` 不是 R 脚本，R 脚本不是按“第几行”读取它，而是按参数名读取，例如 `gse_id`、`run_mode`、`logFC_cutoff`。

但是有几个例外：

1. 同一个参数不要写两次，例如不要出现两个 `gse_id`。
2. YAML 缩进有意义，列表下面的 `- xxx` 不要随便取消缩进。
3. `group_levels` 的顺序有意义：第一个是对照组，第二个是处理组/疾病组。
4. `result_dir_override` 很重要，换新 GSE 时必须清空。

## 你每次换新 GSE 最常修改的参数

```yaml
gse_id: "GSE_NEW"
species: "human"
kegg_organism: "hsa"
orgdb_package: "org.Hs.eg.db"
run_mode: "precheck"
result_dir_override: ""
```

如果是小鼠：

```yaml
species: "mouse"
kegg_organism: "mmu"
orgdb_package: "org.Mm.eg.db"
```

## 第一次跑新 GSE 时推荐这样

```yaml
run_mode: "precheck"
result_dir_override: ""
eset_index: "auto"
gpl_number: "auto"
group_source_column: "auto"
annotation_method: "auto"
annotation_package: "auto"
manual_group_file: ""
manual_annotation_file: ""
```

先运行：

```r
source("run_pipeline.R")
```

然后看：

```text
results/<GSE_ID>_<date>/metadata/platform_candidates.csv
results/<GSE_ID>_<date>/metadata/sample_metadata_raw.csv
results/<GSE_ID>_<date>/metadata/group_column_candidates.csv
```

## 平台参数

```yaml
eset_index: 1
gpl_number: "GPL6244"
```

如果一个 GSE 有多个 GPL 平台，不能直接沿用上一个 GSE 的平台。要先看 `platform_candidates.csv`，再填写 `eset_index` 或 `gpl_number`。

## 分组参数

```yaml
group_source_column: "title"
control_keywords:
  - "human"
treatment_keywords:
  - "osteosarcoma"
```

自动分组只是辅助。正式分析前必须打开 `group_check.csv`，确认每个 GSM 样本分组是否正确。

如果自动分组不可靠，建议写手动分组文件：

```csv
sample_id,Group
GSM801862,Disease
GSM801869,Normal
```

然后在配置里写：

```yaml
manual_group_file: "data/manual_group.csv"
```

## 差异基因阈值

最常改的是这三行：

```yaml
deg_filter_mode: "relaxed_fdr"
logFC_cutoff: 0.5
p_cutoff: 0.1
p_value_type: "adj.P.Val"
use_adjusted_p: true
```

含义：

- `logFC_cutoff: 1` 表示至少 2 倍变化。
- `logFC_cutoff: 0.5` 表示约 1.41 倍变化。
- `logFC_cutoff: 0.585` 表示至少 1.5 倍变化。
- `p_cutoff: 0.05` 表示 P 值或 FDR 的筛选线。
- `p_value_type: "adj.P.Val"` 表示用 FDR / 校正后 P 值，比较严格。
- `p_value_type: "P.Value"` 表示用原始 P 值，比较宽松，适合候选筛选。
- `p_value_type` 是真正决定使用 `P.Value` 还是 `adj.P.Val` 的字段。
- `use_adjusted_p` 应该和 `p_value_type` 保持一致。

三种常见口径：

```yaml
deg_filter_mode: "strict_fdr"
logFC_cutoff: 1
p_cutoff: 0.05
p_value_type: "adj.P.Val"
use_adjusted_p: true
```

严格 FDR 控制，适合正式分析，但小样本 GEO 中可能没有差异基因。

```yaml
deg_filter_mode: "relaxed_fdr"
logFC_cutoff: 0.5
p_cutoff: 0.1
p_value_type: "adj.P.Val"
use_adjusted_p: true
```

当前默认方案。仍使用 FDR，但比 strict_fdr 更宽松，也比 raw `P.Value` 更稳健，适合作为 GEO 候选基因筛选的折中口径。

```yaml
deg_filter_mode: "nominal_p"
logFC_cutoff: 1
p_cutoff: 0.05
p_value_type: "P.Value"
use_adjusted_p: false
```

使用原始 P 值，适合候选基因和通路线索探索，但假阳性风险更高。不要把这类结果写成 FDR 控制结果。

如果只是改阈值，不需要重新下载 GEO。可以设置：

```yaml
run_mode: "from_deg"
result_dir_override: "results/GSE32395_2026-05-17"
```

## 富集分析阈值

```yaml
enrich_pvalue_cutoff: 0.1
enrich_qvalue_cutoff: 0.25
```

这两个只影响 GO/KEGG 富集结果，不会改变差异基因筛选结果。

当前默认放宽到 `0.1` 和 `0.25`，是为了让 GEO 小样本候选分析更容易得到富集线索。更常见的严格口径是：

```yaml
enrich_pvalue_cutoff: 0.05
enrich_qvalue_cutoff: 0.2
```

如果 GO/KEGG 结果太少，先看差异基因数量：

- 差异基因太少：优先调整 `logFC_cutoff`、`p_cutoff`、`p_value_type`，然后用 `run_mode: "from_deg"`。
- 差异基因不少但富集结果太少：可以放宽 `enrich_pvalue_cutoff` 或 `enrich_qvalue_cutoff`，然后用 `run_mode: "from_enrichment"`。

例如：

```yaml
enrich_pvalue_cutoff: 0.1
enrich_qvalue_cutoff: 0.25
```

阈值越宽松，结果越多，但可信度会下降。

## 在第一次提示词中指定阈值

可以一开始就告诉 AI 助手使用哪套阈值，例如：

```text
请帮我分析 GSEXXXXX。阈值使用 relaxed_fdr：
logFC_cutoff = 0.5
p_cutoff = 0.1
p_value_type = adj.P.Val
use_adjusted_p = true
GO/KEGG 使用 enrich_pvalue_cutoff = 0.1，enrich_qvalue_cutoff = 0.25。
请先 precheck，不要直接 full。
```

但即使一开始指定了阈值，也不能跳过 precheck、平台选择、分组确认和注释检查。

## RNA-seq counts 低表达过滤阈值

```yaml
filter_low_expression: true
min_count: 10
min_cpm: 1
min_samples: 2
```

这些主要用于 `data_type: "rnaseq_counts"`。如果是芯片数据，通常不用管这几个。

如果 RNA-seq counts 过滤后基因太少，可以适当调低：

```yaml
min_count: 5
min_cpm: 0.5
min_samples: 2
```

## 图形参数

这些参数只影响图，不改变统计结果：

```yaml
top_variable_genes: 1000
volcano_label_top_n: 10
figure_width: 8
figure_height: 6
```

- `top_variable_genes`：QC 热图显示多少个高变基因。
- `volcano_label_top_n`：火山图标注几个基因。
- `figure_width` / `figure_height`：图片大小。

更完整的参数地图见：

```text
docs/threshold_parameters_guide.md
```

## 一般不建议随便改的参数

```yaml
log2_transform: "auto"
annotation_method: "auto"
gene_id_type: "auto"
```

这些参数和数据格式、平台注释有关。只有在 precheck 或报错提示明确要求时再改。
