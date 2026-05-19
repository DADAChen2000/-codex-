# =========================================================
# 07_differential_analysis.R
#
# 这个脚本做什么：
#   根据数据类型选择 limma、edgeR、DESeq2 或 limma-voom 做差异分析。
#
# 输入：
#   data/expression_processed.rds
#   data/group.rds
#   data/annotation_ids.rds
#   config.yaml 中的 data_type、deg_method、contrast 等参数。
#
# 输出：
#   tables/deg_all.csv
#   data/deg.rds
#   metadata/deg_info.txt
# =========================================================

source("R/01_utils.R")
source("R/05_probe_or_gene_annotation.R")

choose_deg_method <- function(data_type, cfg) {
  method <- cfg$deg_method %||% "auto"
  if (!is_auto(method)) {
    return(method)
  }
  if (identical(data_type, "microarray")) {
    "limma"
  } else if (identical(data_type, "rnaseq_counts")) {
    "edgeR"
  } else {
    friendly_stop(paste0("无法为数据类型选择差异分析方法：", data_type), fields = c("data_type", "deg_method"))
  }
}

validate_deg_method <- function(data_type, method) {
  if (identical(data_type, "microarray") && !(method %in% c("limma"))) {
    friendly_stop(
      paste0("microarray 默认且推荐使用 limma；当前 deg_method = ", method, " 不适合芯片表达矩阵。"),
      fields = c("data_type", "deg_method")
    )
  }
  if (identical(data_type, "rnaseq_counts") && !(method %in% c("edgeR", "DESeq2", "limma_voom"))) {
    friendly_stop(
      paste0("rnaseq_counts 可选 edgeR、DESeq2 或 limma_voom；当前 deg_method = ", method, " 不支持。"),
      fields = c("data_type", "deg_method")
    )
  }
}

run_limma_microarray <- function(exp, group) {
  load_required_package("limma")
  design <- stats::model.matrix(~ group)
  colnames(design) <- make.names(colnames(design))
  if (ncol(design) < 2) {
    friendly_stop("limma 设计矩阵少于 2 列，请检查 Group 是否包含两个组。")
  }
  fit <- limma::lmFit(exp, design)
  fit <- limma::eBayes(fit)
  deg <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "none")
  deg$feature_id <- rownames(deg)
  deg
}

run_edgeR_counts <- function(counts, group) {
  load_required_package("edgeR")
  counts <- round(counts)
  design <- stats::model.matrix(~ group)
  colnames(design) <- make.names(colnames(design))
  y <- edgeR::DGEList(counts = counts, group = group)
  y <- edgeR::calcNormFactors(y)
  y <- edgeR::estimateDisp(y, design)
  fit <- edgeR::glmQLFit(y, design)
  qlf <- edgeR::glmQLFTest(fit, coef = 2)
  deg <- as.data.frame(edgeR::topTags(qlf, n = Inf, adjust.method = "BH"))
  deg$feature_id <- rownames(deg)
  deg$P.Value <- deg$PValue
  deg$adj.P.Val <- deg$FDR
  deg
}

run_deseq2_counts <- function(counts, group) {
  load_required_package("DESeq2")
  counts <- round(counts)
  col_data <- data.frame(Group = group)
  rownames(col_data) <- names(group)
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = counts,
    colData = col_data,
    design = ~ Group
  )
  dds <- DESeq2::DESeq(dds)
  group_levels <- levels(group)
  res <- DESeq2::results(dds, contrast = c("Group", group_levels[2], group_levels[1]))
  deg <- as.data.frame(res)
  deg$feature_id <- rownames(deg)
  deg$logFC <- deg$log2FoldChange
  deg$P.Value <- deg$pvalue
  deg$adj.P.Val <- deg$padj
  deg
}

run_limma_voom_counts <- function(counts, group) {
  load_required_package("edgeR")
  load_required_package("limma")
  counts <- round(counts)
  design <- stats::model.matrix(~ group)
  colnames(design) <- make.names(colnames(design))
  y <- edgeR::DGEList(counts = counts, group = group)
  y <- edgeR::calcNormFactors(y)
  v <- limma::voom(y, design, plot = FALSE)
  fit <- limma::lmFit(v, design)
  fit <- limma::eBayes(fit)
  deg <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "none")
  deg$feature_id <- rownames(deg)
  deg
}

merge_annotation_to_deg <- function(deg, ids) {
  if (is.null(ids) || nrow(ids) == 0 || !("feature_id" %in% names(ids))) {
    return(deg)
  }
  ids_use <- ids[!duplicated(ids$feature_id), , drop = FALSE]
  merge(deg, ids_use, by = "feature_id", all.x = TRUE, sort = FALSE)
}

run_differential_analysis <- function(cfg, paths) {
  stop_if_sra_only(cfg)
  exp <- read_rds_or_stop(file.path(paths$data_dir, "expression_processed.rds"))
  group <- read_rds_or_stop(file.path(paths$data_dir, "group.rds"))
  ids <- read_rds_or_stop(
    file.path(paths$data_dir, "annotation_ids.rds"),
    "请先运行探针/基因注释步骤。"
  )
  data_type <- read_data_type_used(paths, cfg)
  method <- choose_deg_method(data_type, cfg)
  validate_deg_method(data_type, method)

  group <- droplevels(group)
  if (length(levels(group)) != 2) {
    friendly_stop("当前差异分析脚本只支持二分组，请确保 Group 只有两个 levels。", fields = c("group_levels"))
  }
  if (!identical(colnames(exp), names(group))) {
    friendly_stop("差异分析阶段发现表达矩阵列名和 Group 名称不一致。")
  }

  if (identical(method, "limma")) {
    deg <- run_limma_microarray(exp, group)
  } else if (identical(method, "edgeR")) {
    deg <- run_edgeR_counts(exp, group)
  } else if (identical(method, "DESeq2")) {
    deg <- run_deseq2_counts(exp, group)
  } else if (identical(method, "limma_voom")) {
    deg <- run_limma_voom_counts(exp, group)
  } else {
    friendly_stop(paste0("不支持的 deg_method：", method), fields = c("deg_method"))
  }

  deg <- merge_annotation_to_deg(deg, ids)
  if (nrow(deg) == 0) {
    friendly_stop("差异分析结果为 0 行。请检查表达矩阵、分组和注释。")
  }

  write_csv(deg, file.path(paths$tables_dir, "deg_all.csv"))
  save_rds(deg, file.path(paths$data_dir, "deg.rds"))

  group_levels <- levels(group)
  write_text(
    c(
      paste0("data_type: ", data_type),
      paste0("deg_method: ", method),
      paste0("contrast: ", group_levels[2], "_vs_", group_levels[1]),
      paste0("coef: 2"),
      paste0("coef_2_meaning: ", group_levels[2], " vs ", group_levels[1]),
      paste0("logFC_positive_means: ", group_levels[2], " 表达更高"),
      paste0("logFC_negative_means: ", group_levels[2], " 表达更低"),
      paste0("result_rows: ", nrow(deg))
    ),
    file.path(paths$metadata_dir, "deg_info.txt")
  )

  log_msg(paths, "差异分析完成：", method)
  invisible(deg)
}
