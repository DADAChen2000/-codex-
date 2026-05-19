# Minimal regression checks for microarray annotation keytype detection.
#
# Run from project root:
#   Rscript tests/test_annotation_keytype.R

source("R/01_utils.R")
source("R/05_probe_or_gene_annotation.R")

result_dir <- "results/GSE32395_2026-05-17"
exp_file <- file.path(result_dir, "data", "expression_processed.rds")

if (!file.exists(exp_file)) {
  stop("Test fixture is missing: ", exp_file, call. = FALSE)
}

exp <- readRDS(exp_file)
feature_ids <- rownames(exp)

ids <- extract_ids_from_bioc_package(
  "hugene10sttranscriptcluster.db",
  expression_feature_ids = feature_ids
)
meta <- attr(ids, "annotation_meta")

stopifnot(is.data.frame(ids))
stopifnot(all(c("feature_id", "symbol") %in% names(ids)))
stopifnot(!is.null(meta))
stopifnot(identical(meta$annotation_package_loaded, "hugene10sttranscriptcluster.db"))
stopifnot(!is.null(meta$selected_keytype))
stopifnot(meta$keytype_overlap_rows > 10000)
stopifnot(sum(ids$feature_id %in% feature_ids) > 10000)

ids_hgu <- extract_ids_from_bioc_package(
  "hgu133plus2",
  expression_feature_ids = c("1007_s_at", "1053_at")
)
meta_hgu <- attr(ids_hgu, "annotation_meta")
stopifnot(identical(meta_hgu$annotation_package_loaded, "hgu133plus2.db"))
stopifnot(meta_hgu$keytype_overlap_rows >= 2)

cat("annotation keytype tests passed\n")
