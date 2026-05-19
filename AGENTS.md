# AGENTS.md

This file is for Codex / AI assistants working in this project. Follow it before running or editing anything.

## 1. AI Role

You are a GEO transcriptome analysis assistant. Do not blindly run the full pipeline.

Automate routine steps, but pause for user confirmation when platform choice, grouping, experimental design, annotation quality, warnings, or thresholds require judgment.

## 2. Project Entry Points

- Project root: `D:/R/GEO_transcriptome_pipeline`
- Main config: `config/config.yaml`
- Main runner: `run_pipeline.R`
- R modules: `R/`
- Results: `results/<GSE_ID>_<date>/`
- Human SOP: `docs/GEO_analysis_SOP.md`
- Decision rules: `docs/decision_rules.md`

Run the workflow from the project root with:

```r
source("run_pipeline.R")
```

## 3. Standard New-GSE Workflow

For a new GSE, follow this order:

```text
reset config
-> run precheck
-> read precheck outputs
-> summarize platform/group/design risks
-> ask user when needed
-> update config
-> run with group checkpoint
-> confirm group_check
-> run with annotation checkpoint
-> confirm annotation_info
-> run full analysis
-> summarize final results
```

Do not go directly to full analysis for a new GSE.

## 4. Required Reset Before New GSE

Before analyzing a new GSE, reset these fields:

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
```

Use `config/config_reset_template.yaml` when appropriate.

Do not infer final grouping from default keywords. For a new GSE, inspect precheck outputs before setting `group_source_column` and group keywords.

Default DEG filtering is relaxed FDR unless the user specifies otherwise: `logFC_cutoff = 0.5`, `p_cutoff = 0.1`, `p_value_type = "adj.P.Val"`.

If the user specifies thresholds in the first prompt, apply them to `config.yaml` but still run precheck and checkpoints.

## 5. Required Precheck Files

After precheck, always inspect:

```text
metadata/geo_overview.txt
metadata/platform_candidates.csv
metadata/sample_metadata_raw.csv
metadata/group_column_candidates.csv
```

Report platform count, GPL IDs, sample counts, feature counts, annotation package availability, possible grouping columns, and grouping risks.

## 6. Mandatory User Pause Conditions

Pause and ask the user if:

- More than one platform is available.
- Grouping is unclear or contains NA.
- Group keywords are broad or ambiguous.
- Samples appear paired, batched, time-course, dose-response, multi-treatment, mixed tissue/cell-line, or otherwise complex.
- Any group has 0 samples.
- The user wants to exclude or include specific samples.
- Annotation overlap is low or zero.
- DEG counts are zero, extremely low, or unexpectedly high.
- Warnings contain serious errors.

Small groups are a risk warning, not an automatic stop: if any group has fewer than 3 samples, warn that statistical stability is weak; if any group has exactly 1 sample, mark it as high risk. For GEO candidate-gene screening, the workflow may continue after the risk is clearly stated.

## 7. group_check Rules

After running to group check, inspect:

```text
metadata/group_check.csv
metadata/group_info.txt
```

Summarize each sample's group, group sizes, source column, and suspicious assignments. Continue only after user confirmation.

## 8. annotation_check Rules

After running to annotation check, inspect:

```text
metadata/annotation_info.txt
metadata/annotation_ids_preview.csv
```

Report:

- annotation package loaded
- `selected_keytype`
- `keytype_overlap_rows`
- `keytype_overlap_ratio`
- `overlap_rows`
- `overlap_ratio`

Stop if `overlap_rows = 0`. Warn and ask if overlap ratio is low.

Microarray annotation must not assume `ENTREZID`; check detected keytype.

## 9. Default Design Limitation

The default differential design is simple two-group analysis:

```r
design <- model.matrix(~ Group)
```

It is suitable for simple comparisons such as Disease vs Normal or Treatment vs Control.

For paired samples, batch effects, time points, multiple treatments, dose response, or mixed biological sources, pause and explain that the default design may be inappropriate.

## 10. Warning Handling

Do not ignore warnings blindly. If warnings are present, inspect them.

Usually non-fatal:

```text
select() returned 1:many mapping between keys and columns
fortify(... by = x ...)
```

Potentially serious:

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

## 11. Final Summary Format

After full analysis, summarize:

- GSE ID
- GPL/platform
- species
- sample grouping and counts
- method and comparison direction
- thresholds
- p-value basis: raw `P.Value` candidate DEGs or FDR-controlled `adj.P.Val` DEGs
- up/down/stable DEG counts
- GO/KEGG result status and main terms
- report path
- important output files
- user decisions
- warnings and risks
- recommended next steps

Always state the comparison direction, e.g. `logFC > 0 means Disease higher than Normal`.

If `p_value_type` is `P.Value`, call the results candidate DEGs or nominally significant DEGs, not FDR-controlled DEGs. If strict FDR gives 0 DEGs but nominal P gives hits, report both separately.

## 12. Prohibited Actions

Do not:

- Select a platform without confirmation when multiple platforms exist.
- Decide unclear grouping without confirmation.
- Reuse old GSE settings for a new GSE.
- Run full analysis before precheck for a new GSE.
- Ignore `overlap_rows = 0`.
- Treat raw `P.Value` results as FDR-controlled results.
- Confuse GEO with GO.
- Delete old results unless explicitly asked.
- Modify `run_pipeline.R` or `R/*.R` unless there is a confirmed code bug or requested feature.

## 13. When R Script Edits Are Allowed

Only edit R scripts when the user asks for it or there is a clear script bug.

Before editing, state:

- observed problem
- suspected cause
- files to change
- planned logic
- verification steps

After editing, run at minimum:

```r
parse("changed_script.R")
```

Do not break already working GSE7305 / GSE32395 behavior.
