# GEO_transcriptome_pipeline

这是一个面向 R 和生信初学者的 GEO 公共数据库转录组下游分析项目。它的目标不是承诺所有 GSE 都“一键无脑跑通”，而是做到：主流程自动化、关键位置人工确认、参数集中配置、报错信息尽量友好。

## 1. 这个项目做什么

当前主线适合从 GEO 下载得到的 `ExpressionSet` 表达矩阵；RNA-seq raw counts 和本地表达矩阵可以作为后续扩展方向。如果要稳定支持本地矩阵，建议再增加 `expression_file`、`sample_group_file`、`gene_id_type` 等配置参数。主要流程是：

```text
GEO 预检查
-> 选择平台和分组
-> 表达矩阵整理
-> 探针/基因注释
-> QC 可视化
-> 差异分析
-> 火山图和热图
-> GO/KEGG 富集
-> HTML 报告
```

第一次分析新 GSE 时，建议先运行 `precheck`，不要直接做差异分析。

如果你不是代码背景，建议先读这份文件夹地图：

```text
docs/project_directory_guide_for_beginners.md
```

它按“哪个文件夹是干什么的、哪些能改、哪些别改、结果在哪里看”的方式解释整个项目。

## 2. GEO 和 GO 的区别

`GEO` 是数据库，全称 Gene Expression Omnibus，用来存放公共表达谱数据，例如 GSE、GSM、GPL。

`GO` 是功能注释体系，全称 Gene Ontology，用来描述基因相关的生物过程、细胞组分和分子功能。

简单说：GEO 是“数据从哪里来”，GO 是“差异基因可能做什么”。

## 3. 第一次安装 R 包

在 RStudio 或 R 控制台中进入项目目录，然后运行：

```r
source("R/00_install_packages.R")
```

如果网络较慢，可以打开 `R/00_install_packages.R`，取消镜像设置的注释。

## 4. 如何修改 config.yaml

主要参数都在：

```text
config/config.yaml
```

常改字段包括：

```yaml
gse_id: "GSE7305"
run_mode: "precheck"
species: "human"
kegg_organism: "hsa"
orgdb_package: "org.Hs.eg.db"
data_type: "auto"
eset_index: "auto"
gpl_number: "auto"
group_source_column: "auto"
logFC_cutoff: 0.5
p_cutoff: 0.1
p_value_type: "adj.P.Val"
```

当前新 GSE 默认推荐的候选筛选口径是宽松 FDR：

```yaml
deg_filter_mode: "relaxed_fdr"
logFC_cutoff: 0.5
p_cutoff: 0.1
p_value_type: "adj.P.Val"
use_adjusted_p: true
enrich_pvalue_cutoff: 0.1
enrich_qvalue_cutoff: 0.25
```

人类常用：

```yaml
species: "human"
kegg_organism: "hsa"
orgdb_package: "org.Hs.eg.db"
```

小鼠常用：

```yaml
species: "mouse"
kegg_organism: "mmu"
orgdb_package: "org.Mm.eg.db"
```

## 4.1 换新 GSE 前先重置旧配置

换新 GSE 时，必须优先清空或重置容易残留旧信息的字段，避免把上一个 GSE 的平台、分组、注释文件或结果目录套到新数据上。项目提供了模板：

```text
config/config_reset_template.yaml
```

把这个文件的全部内容复制到 `config/config.yaml`，再修改新的 `gse_id` 和物种信息即可开始 `precheck`。

常见需要重置的字段包括：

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
include_samples: []
exclude_samples: []
stop_after_download: true
stop_after_group_check: true
stop_after_annotation_check: true
stop_after_qc: false
```

尤其不要沿用旧的 `gpl_number: "GPL570"`、`annotation_package: "hgu133plus2.db"`、`group_source_column: "title"` 或 `result_dir_override`。

## 5. 为什么建议先运行 precheck

不同 GSE 差异很大：有的一个 GSE 里有多个 GPL 平台，有的分组信息藏在 `title`、`characteristics_ch1` 或其他列里，有的芯片没有现成注释包。

所以第一次建议：

```yaml
run_mode: "precheck"
```

预检查只下载 GEO 并生成检查文件，不会直接做差异分析。

## 6. 如何运行

在项目目录运行：

```r
source("run_pipeline.R")
```

结果会保存到：

```text
results/<GSE_ID>_<date>/
```

例如：

```text
results/GSE7305_2026-05-16/
```

## 7. 如果 GSE 有多个 GPL 平台

先看：

```text
results/<GSE_ID>_<date>/metadata/platform_candidates.csv
```

这个文件会列出：

- `index`
- `gpl_number`
- 样本数
- 探针/基因数
- 是否能用 `tinyarray::pkg_all` 找到注释包

然后修改 `config/config.yaml`：

```yaml
eset_index: 1
```

或：

```yaml
gpl_number: "GPL570"
```

不要在多平台时默认使用 `eSet[[1]]`，这个项目会主动停止提醒你。

## 8. 如果分组识别错了

先看：

```text
results/<GSE_ID>_<date>/metadata/group_column_candidates.csv
results/<GSE_ID>_<date>/metadata/sample_metadata_raw.csv
results/<GSE_ID>_<date>/metadata/group_check.csv
```

然后可以修改：

```yaml
group_source_column: "title"
control_keywords: ["Normal", "control"]
treatment_keywords: ["Disease", "tumor"]
```

如果自动识别仍然不可靠，就使用 `manual_group_file`。

自动分组只是辅助。正式分析前必须打开 `sample_metadata_raw.csv` 和 `group_check.csv` 人工确认，最好回到 GEO 页面或原文方法部分核对 Disease / Normal 的真实含义、样本来源、是否配对、是否有批次、是否混入多个组织/时间点/处理条件。不要只因为某一列里有 Normal / Disease 字样就直接认为实验设计没有问题。

当前默认差异分析是简单二分组设计，类似：

```r
design <- model.matrix(~ Group)
```

它适合 `Disease vs Normal` 这类简单比较。如果遇到配对样本、同一患者肿瘤和癌旁、多时间点、多处理组、明显批次效应或多因素实验设计，不能只改关键词，需要重新设计差异分析模型。

## 9. manual_group_file 怎么写

手动分组文件必须是 CSV，至少两列：

```csv
sample_id,Group
GSMxxxx,Normal
GSMxxxx,Disease
```

然后在 `config.yaml` 中填写文件路径：

```yaml
manual_group_file: "data/my_group.csv"
```

只要提供了 `manual_group_file`，流程会优先使用手动分组，不再自动猜测分组。

## 10. 如果芯片平台注释失败

先看：

```text
results/<GSE_ID>_<date>/metadata/platform_candidates.csv
results/<GSE_ID>_<date>/metadata/annotation_info.txt
results/<GSE_ID>_<date>/metadata/annotation_ids_preview.csv
```

常见原因：

- 当前 GPL 没有 Bioconductor 注释包
- 自动找到的注释包和平台不匹配
- GPL 表格中 symbol 列格式复杂

有些芯片平台会出现 `tinyarray::pkg_all` 返回注释包前缀的情况。例如 GPL570 可能返回 `hgu133plus2`，但真正安装/加载的 Bioconductor 包通常是 `hgu133plus2.db`，SYMBOL 映射对象是 `hgu133plus2SYMBOL`。脚本已经增加自动修正逻辑：你可以写 `annotation_package: "hgu133plus2"`，也可以写 `annotation_package: "hgu133plus2.db"`。

可以尝试：

```yaml
annotation_method: "gpl_table"
```

如果还不行，就准备手动注释文件。

## 11. manual_annotation_file 怎么写

手动注释文件建议写成 CSV：

```csv
probe_id,symbol
1007_s_at,DDR1
1053_at,RFC2
```

然后配置：

```yaml
annotation_method: "manual_file"
manual_annotation_file: "data/my_annotation.csv"
probe_id_col: "probe_id"
symbol_col: "symbol"
```

注意：`probe_id` 必须能和表达矩阵的行名对应，否则会出现 0 行匹配。

## 12. 如何修改 FDR 或 logFC 阈值

修改：

```yaml
logFC_cutoff: 1
p_cutoff: 0.05
p_value_type: "adj.P.Val"
```

`p_value_type: "adj.P.Val"` 表示用校正后的 FDR 判断显著性。

`p_value_type: "P.Value"` 表示用原始 P 值判断显著性。

真正控制筛选使用哪一列 P 值的是 `p_value_type`。`use_adjusted_p` 可以作为辅助提示字段，但当前筛选逻辑以脚本读取的 `p_value_type` 为准。

## 13. 改阈值后需要重新下载 GEO 吗

不需要。

如果只是改 `logFC_cutoff`、`p_cutoff` 或 `p_value_type`，可以设置：

```yaml
run_mode: "from_deg"
```

如果不是同一天继续分析，建议把旧结果目录填到：

```yaml
result_dir_override: "results/GSE7305_2026-05-16"
```

这样会复用已有中间结果，重新生成差异筛选、火山图、热图、富集和报告。

## 14. 如果 GO 或 KEGG 没有结果

这不一定是代码错了。常见原因包括：

- 差异基因太少
- `logFC_cutoff` 或 `p_cutoff` 太严格
- SYMBOL 到 ENTREZID 转换失败
- `species`、`orgdb_package` 或 `kegg_organism` 设置错了
- 数据本身没有显著富集通路

可以先检查：

```text
results/<GSE_ID>_<date>/metadata/enrichment_input_info.txt
results/<GSE_ID>_<date>/tables/deg_filtered.csv
```

## 15. 如果数据只有 SRA/FASTQ

本项目是下游表达矩阵分析流程，不能直接从 FASTQ 开始。

FASTQ 需要先做上游流程，例如：

```text
FastQC/MultiQC
-> 比对或准比对
-> featureCounts/salmon/kallisto 定量
-> 得到 raw counts 矩阵
```

得到 counts 矩阵后，才适合进入 `rnaseq_counts` 下游差异分析流程。

如果当前 GSE 只有 SRA/FASTQ，请设置：

```yaml
data_type: "sra_only"
```

流程会停止并提醒你先完成上游分析。

## 16. warning 怎么处理

如果流程已经生成 `report.html`，warning 不一定是致命错误。但如果 warning 数量很多，建议至少运行一次：

```r
warnings()
```

重点看是否有 ID 转换失败比例异常、绘图对象为空、富集结果为空、重复行名、注释匹配为 0、`object not found`、`no such file`、`failed`、`cannot open URL` 等信息。

## 常用运行建议

第一次新 GSE：

```yaml
run_mode: "precheck"
```

确认平台后：

```yaml
run_mode: "full"
stop_after_download: true
```

确认分组后：

```yaml
stop_after_download: false
stop_after_group_check: true
```

确认注释后：

```yaml
stop_after_group_check: false
stop_after_annotation_check: false
```

最后完整跑完：

```yaml
run_mode: "full"
manual_checkpoints: true
stop_after_download: false
stop_after_group_check: false
stop_after_annotation_check: false
stop_after_qc: false
```
