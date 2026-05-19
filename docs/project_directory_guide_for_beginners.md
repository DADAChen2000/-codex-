# GEO 转录组工作流文件夹说明书

这份说明是给非程序员使用者看的。目标是：打开 `D:/R/GEO_transcriptome_pipeline` 时，知道每个文件夹是做什么的、哪些文件可以改、哪些文件不要碰、结果在哪里看。

你可以把这个项目理解成一个“半自动分析机器”：

```text
config.yaml 负责告诉机器：我要分析谁、怎么分组、阈值是多少
run_pipeline.R 负责按顺序启动分析
R/ 里面是机器内部零件
results/ 里面是每次分析出来的结果
docs/ 里面是说明书
```

## 1. 总览：这个文件夹里每一块是什么

```text
D:/R/GEO_transcriptome_pipeline/
├── config/        你最常改的配置文件
├── R/             工作流脚本，通常不要手动改
├── data/          下载或手动放入的数据
├── results/       每次分析生成的结果
├── report/        报告模板
├── docs/          使用说明和规则文档
├── tests/         测试脚本，普通使用不用管
├── renv/          R 包环境，普通使用不用管
├── run_pipeline.R 主启动脚本
├── README.md      项目说明
├── AGENTS.md      给 Codex 看的操作规则
└── GEO_transcriptome_pipeline.Rproj  RStudio 项目文件
```

## 2. 你最常接触的文件

### 2.1 `config/config.yaml`

这是最重要的文件。

它相当于分析流程的“表单”或“医嘱单”。

你通常只需要改这里，不需要改 R 脚本。

常见修改包括：

- GSE 编号；
- 物种；
- 平台 GPL；
- 分组列；
- control / treatment 关键词；
- 是否排除某些样本；
- 差异分析阈值；
- GO/KEGG 富集阈值；
- 运行模式。

路径：

```text
D:/R/GEO_transcriptome_pipeline/config/config.yaml
```

你可以改，但要小心。

### 2.2 `run_pipeline.R`

这是启动按钮。

在 RStudio 里运行：

```r
source("run_pipeline.R")
```

就会根据 `config.yaml` 开始分析。

路径：

```text
D:/R/GEO_transcriptome_pipeline/run_pipeline.R
```

一般不要改它。

### 2.3 `results/`

这里保存每次分析结果。

例如：

```text
results/GSE7305_2026-05-17/
results/GSE32395_2026-05-17/
results/GSE14789_2026-05-17/
```

每个 GSE 一般会有一个自己的结果文件夹。

这里面的结果不要随便删除。除非你确认已经不需要了。

### 2.4 `docs/`

这里是说明书文件夹。

现在比较重要的有：

```text
docs/GEO_analysis_SOP.md
docs/decision_rules.md
docs/threshold_parameters_guide.md
docs/project_directory_guide_for_beginners.md
```

其中：

- `GEO_analysis_SOP.md`：标准操作流程；
- `decision_rules.md`：平台、分组、注释、warning 的判断规则；
- `threshold_parameters_guide.md`：阈值参数地图；
- `project_directory_guide_for_beginners.md`：当前这份文件夹说明书。

## 3. 哪些文件可以改，哪些不要改

## 3.1 可以改，而且经常要改

```text
config/config.yaml
```

这是你最主要的操作入口。

你每次换新 GSE、改分组、改阈值，基本都在这里改。

## 3.2 可以看，但不一定要改

```text
config/config_explained.md
docs/GEO_analysis_SOP.md
docs/decision_rules.md
docs/threshold_parameters_guide.md
README.md
```

这些是说明文档。看不懂代码时，优先看这些。

## 3.3 一般不要改

```text
run_pipeline.R
R/*.R
report/report.Rmd
renv/
renv.lock
```

这些相当于“机器内部结构”。

如果只是换 GSE、换分组、改阈值，不需要改这些。

只有明确发现脚本 bug，或者你要求 Codex 增加功能时，才考虑修改。

## 4. `config/` 文件夹说明

```text
config/
├── config.yaml
├── config_reset_template.yaml
└── config_explained.md
```

### 4.1 `config.yaml`

当前真正运行使用的配置。

每次运行 `source("run_pipeline.R")` 时，R 读取的就是它。

你最常改这个。

### 4.2 `config_reset_template.yaml`

换新 GSE 前的安全模板。

它的作用是把旧 GSE 的信息清空，避免把旧平台、旧分组、旧注释套到新数据上。

换新 GSE 时，通常做法是：

```text
先备份当前 config.yaml
再用 config_reset_template.yaml 覆盖 config.yaml
然后填写新的 GSE 编号和基础信息
```

### 4.3 `config_explained.md`

配置文件解释。

当你不知道 `p_value_type`、`result_dir_override`、`gpl_number` 是什么意思时，可以先看它。

## 5. `R/` 文件夹说明

`R/` 里面是整个工作流的具体步骤。

普通使用时不用打开，也不用修改。

但你可以知道每一步大概在做什么：

```text
R/00_install_packages.R
```

安装需要的 R 包。

```text
R/01_utils.R
```

工具函数。很多脚本都会调用它。

```text
R/02_geo_precheck.R
```

GEO 预检查。回答：

- 这个 GSE 能不能下载；
- 有几个平台；
- 每个平台多少样本；
- 哪些列可能是分组信息；
- 注释包能不能找到。

```text
R/03_download_geo.R
```

正式下载或读取 GEO 数据，并选择指定平台。

```text
R/04_prepare_expression_and_group.R
```

整理表达矩阵和分组。

它会生成：

```text
group_check.csv
expression_check.txt
```

```text
R/05_probe_or_gene_annotation.R
```

探针或基因注释。

它会判断芯片平台用什么注释包、什么 ID 类型。

```text
R/06_qc_visualization.R
```

画 QC 图：

- 箱线图；
- PCA；
- 样本相关性热图；
- 高变基因热图。

```text
R/07_differential_analysis.R
```

差异分析。

芯片默认用 limma。

```text
R/08_deg_visualization.R
```

根据阈值筛选差异基因，画火山图和差异基因热图。

真正判断 `up/down/stable` 的地方在这里。

```text
R/09_enrichment_analysis.R
```

GO/KEGG 富集分析。

```text
R/10_render_report.R
```

生成 `report.html`。

如果报告失败但 DEG 表和图片已经生成，通常是 Pandoc 问题，不一定是分析失败。

## 6. `results/` 文件夹说明

每次分析结果都在这里。

典型结构：

```text
results/GSEXXXXX_2026-05-18/
├── config_used.yaml
├── logs/
├── metadata/
├── data/
├── tables/
├── figures/
└── report/
```

## 6.1 `config_used.yaml`

本次分析实际使用的配置。

非常重要。

以后如果你想知道“这个结果当时到底用了什么阈值、什么分组”，就看它。

## 6.2 `metadata/`

过程记录和检查文件。

你经常需要看这里。

常见文件：

```text
platform_candidates.csv
sample_metadata_raw.csv
group_column_candidates.csv
group_check.csv
annotation_info.txt
annotation_ids_preview.csv
deg_info.txt
deg_filter_info.txt
enrichment_input_info.txt
report_render_error.txt
```

这些文件不是最终结果，而是帮助你判断“流程有没有跑对”。

## 6.3 `tables/`

结果表。

最常看：

```text
deg_all.csv
deg_filtered.csv
deg_up.csv
deg_down.csv
go_result.csv
kegg_result.csv
```

含义：

- `deg_all.csv`：所有基因的差异分析结果；
- `deg_filtered.csv`：按当前阈值筛出来的差异基因；
- `deg_up.csv`：上调基因；
- `deg_down.csv`：下调基因；
- `go_result.csv`：GO 富集结果；
- `kegg_result.csv`：KEGG 富集结果。

## 6.4 `figures/`

图片结果。

常见：

```text
boxplot_expression.png
pca.png
sample_correlation_heatmap.png
top_variable_heatmap.png
volcano.png
deg_heatmap.png
go_barplot.png
go_dotplot.png
kegg_barplot.png
kegg_dotplot.png
```

## 6.5 `report/`

最终 HTML 报告。

```text
report/report.html
```

如果这个文件没有生成，不一定代表分析失败。

先看：

```text
metadata/report_render_error.txt
tables/
figures/
```

## 7. 最需要你人工确认的文件

每次新 GSE，不要只看最终结果。

至少看这几个：

## 7.1 平台确认

```text
metadata/platform_candidates.csv
```

看：

- 有几个 GPL 平台；
- 每个平台多少样本；
- 每个平台多少 feature；
- 有没有注释包。

如果多个平台，不能默认选第一个。

## 7.2 样本信息

```text
metadata/sample_metadata_raw.csv
```

这是 GEO 原始样本信息。

看：

- 每个 GSM 是什么样本；
- 是疾病组还是正常组；
- 是组织还是细胞系；
- 有没有时间点、剂量、配对、批次。

## 7.3 分组候选列

```text
metadata/group_column_candidates.csv
```

看哪些列可能适合分组。

自动分组只是辅助，不是最终判断。

## 7.4 最终分组检查

```text
metadata/group_check.csv
```

这是最关键的文件之一。

你必须确认每个样本分组是对的。

## 7.5 注释检查

```text
metadata/annotation_info.txt
metadata/annotation_ids_preview.csv
```

看：

- 使用了哪个注释包；
- selected_keytype 是什么；
- overlap_ratio 高不高；
- symbol 缺失多不多。

注意：注释匹配好，不代表分组一定对。

## 8. 最常修改的配置区域

打开：

```text
config/config.yaml
```

你最常改这些部分。

## 8.1 换新 GSE

```yaml
gse_id: "GSEXXXXX"
result_dir_override: ""
run_mode: "precheck"
```

## 8.2 物种

人：

```yaml
species: "human"
kegg_organism: "hsa"
orgdb_package: "org.Hs.eg.db"
```

小鼠：

```yaml
species: "mouse"
kegg_organism: "mmu"
orgdb_package: "org.Mm.eg.db"
```

## 8.3 平台

```yaml
eset_index: 1
gpl_number: "GPLxxxx"
```

多平台时，必须先看 `platform_candidates.csv`。

## 8.4 分组

```yaml
group_source_column: "title"
control_keywords:
  - "Normal"
treatment_keywords:
  - "Disease"
```

如果自动分组不可靠，用：

```yaml
manual_group_file: "data/manual_group_GSEXXXXX.csv"
```

## 8.5 排除或保留样本

排除样本：

```yaml
exclude_samples:
  - "GSMxxxxxx"
```

只保留指定样本：

```yaml
include_samples:
  - "GSM111111"
  - "GSM222222"
```

改完必须重新看 `group_check.csv`。

## 8.6 差异基因阈值

```yaml
deg_filter_mode: "relaxed_fdr"
logFC_cutoff: 0.5
p_cutoff: 0.1
p_value_type: "adj.P.Val"
use_adjusted_p: true
```

这是当前默认推荐口径：宽松 FDR。它比 strict_fdr 更容易得到候选基因，又比 raw `P.Value` 更稳健。

想正式严格一些：

```yaml
deg_filter_mode: "strict_fdr"
logFC_cutoff: 1
p_cutoff: 0.05
p_value_type: "adj.P.Val"
use_adjusted_p: true
```

想探索候选基因：

```yaml
deg_filter_mode: "nominal_p"
logFC_cutoff: 1
p_cutoff: 0.05
p_value_type: "P.Value"
use_adjusted_p: false
```

## 8.7 GO/KEGG 阈值

```yaml
enrich_pvalue_cutoff: 0.1
enrich_qvalue_cutoff: 0.25
```

这是当前默认值。更严格的常见口径是：

```yaml
enrich_pvalue_cutoff: 0.05
enrich_qvalue_cutoff: 0.2
```

## 9. 哪些参数不建议乱改

这些不要为了“结果多一点”随便改：

```yaml
log2_transform: "auto"
annotation_method: "auto"
annotation_package: "auto"
gene_id_type: "auto"
orgdb_package: "org.Hs.eg.db"
kegg_organism: "hsa"
```

它们不是普通阈值，而是和数据类型、注释、物种有关。

乱改可能会让结果方向完全错。

## 10. 运行模式怎么理解

```yaml
run_mode: "precheck"
```

只做预检查。新 GSE 第一次用这个。

```yaml
run_mode: "full"
```

完整分析。

```yaml
run_mode: "from_deg"
```

从差异基因筛选之后重跑。

适合：

- 改 `logFC_cutoff`；
- 改 `p_cutoff`；
- 改 `p_value_type`；
- 重新画火山图；
- 重新做富集。

```yaml
run_mode: "from_enrichment"
```

只重新做富集和报告。

适合：

- 改 `enrich_pvalue_cutoff`；
- 改 `enrich_qvalue_cutoff`；
- 改 `go_ontology`。

## 11. 新手最安全操作流程

## 11.1 新 GSE

```text
1. 备份 config.yaml
2. 用 config_reset_template.yaml 重置 config.yaml
3. 修改 gse_id
4. run_mode: "precheck"
5. 运行 source("run_pipeline.R")
6. 看 platform_candidates.csv
7. 看 sample_metadata_raw.csv
8. 看 group_column_candidates.csv
9. 确认平台和分组
10. 再继续 full
```

## 11.2 只改差异基因阈值

```text
1. 修改 logFC_cutoff / p_cutoff / p_value_type
2. 设置 run_mode: "from_deg"
3. 设置 result_dir_override 为旧结果目录
4. 运行 source("run_pipeline.R")
```

## 11.3 只改 GO/KEGG 阈值

```text
1. 修改 enrich_pvalue_cutoff / enrich_qvalue_cutoff
2. 设置 run_mode: "from_enrichment"
3. 设置 result_dir_override 为旧结果目录
4. 运行 source("run_pipeline.R")
```

## 12. 如果你不知道该不该改

可以直接问 Codex：

```text
请帮我看 D:/R/GEO_transcriptome_pipeline/config/config.yaml。
我现在想让差异基因多一点，但不想重新下载 GEO。
请告诉我应该改哪些字段，哪些字段不要改，并说明应该用什么 run_mode。
```

或者：

```text
GO/KEGG 结果太少。
请先判断是差异基因太少，还是富集阈值太严格。
不要直接帮我乱改参数，先解释原因。
```

## 13. 一句话记忆

```text
config/ 是我填表的地方；
R/ 是机器内部，不要乱动；
results/ 是结果；
metadata/ 是检查过程；
tables/ 是结果表；
figures/ 是图片；
docs/ 是说明书。
```
