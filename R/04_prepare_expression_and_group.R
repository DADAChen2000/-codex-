# =========================================================
# 04_prepare_expression_and_group.R
#
# 这个脚本做什么：
#   从 ExpressionSet 提取表达矩阵和样本信息，检查表达矩阵，
#   根据 config.yaml 或 manual_group_file 构建 Group。
#
# 输入：
#   data/eset.rds
#   config.yaml 中的数据类型、分组、样本筛选、log2/过滤参数。
#
# 输出：
#   data/expression_raw.rds
#   data/expression_processed.rds
#   data/group.rds
#   metadata/group_check.csv
#   metadata/expression_check.txt
# =========================================================

source("R/01_utils.R")

resolve_data_type <- function(cfg, exp) {
  if (!is_auto(cfg$data_type)) {
    return(cfg$data_type)
  }

  # GEOquery 得到的 ExpressionSet 多数是芯片或整理后的表达矩阵。
  # 不轻易把 ExpressionSet 自动判定为 RNA-seq counts，避免把已标准化数据误当 counts。
  r <- safe_range(exp)
  if (!is.na(r[[2]]) && r[[2]] > 1000 && all(abs(exp - round(exp)) < 1e-6, na.rm = TRUE)) {
    return("rnaseq_counts")
  }
  "microarray"
}

prepare_microarray_expression <- function(exp, cfg, paths) {
  exp <- apply_log2_policy(exp, cfg, paths)
  if (nrow(exp) == 0) {
    friendly_stop("表达矩阵预处理后变成 0 行。请检查 log2_transform 或数据类型设置。")
  }
  exp
}

prepare_rnaseq_counts <- function(exp, cfg, paths) {
  load_required_package("edgeR")

  if (any(exp < 0, na.rm = TRUE)) {
    friendly_stop(
      "RNA-seq counts 矩阵中存在负值，这不符合 raw counts 数据特征。",
      fields = c("data_type", "log2_transform")
    )
  }
  if (!all(abs(exp - round(exp)) < 1e-6, na.rm = TRUE)) {
    friendly_stop(
      paste0(
        "data_type = rnaseq_counts，但表达矩阵不是整数 counts。\n",
        "如果这是 TPM/FPKM/logCPM 等已标准化矩阵，不适合直接用 edgeR/DESeq2 的 raw counts 流程。"
      ),
      fields = c("data_type", "deg_method")
    )
  }

  counts <- round(exp)
  if (!as_config_bool(cfg$filter_low_expression, TRUE)) {
    return(counts)
  }

  min_count <- as.numeric(cfg$min_count %||% 10)
  min_cpm <- as.numeric(cfg$min_cpm %||% 1)
  min_samples <- as.integer(cfg$min_samples %||% 2)
  cpm_mat <- edgeR::cpm(counts)
  keep <- rowSums(counts >= min_count) >= min_samples | rowSums(cpm_mat >= min_cpm) >= min_samples

  before <- nrow(counts)
  counts <- counts[keep, , drop = FALSE]
  after <- nrow(counts)

  write_text(
    c(
      paste0("filter_low_expression: true"),
      paste0("min_count: ", min_count),
      paste0("min_cpm: ", min_cpm),
      paste0("min_samples: ", min_samples),
      paste0("genes_before_filter: ", before),
      paste0("genes_after_filter: ", after)
    ),
    file.path(paths$metadata_dir, "rnaseq_count_filter_info.txt")
  )

  if (after == 0) {
    friendly_stop(
      "低表达过滤后没有基因保留下来。请检查 counts 矩阵或调低 min_count/min_cpm/min_samples。",
      fields = c("filter_low_expression", "min_count", "min_cpm", "min_samples")
    )
  }

  counts
}

run_prepare_expression_and_group <- function(cfg, paths) {
  load_required_package("Biobase")
  stop_if_sra_only(cfg)

  eSet <- read_rds_or_stop(
    file.path(paths$data_dir, "eset.rds"),
    "请先运行 run_mode = full，或先执行 03_download_geo.R。"
  )

  exp <- Biobase::exprs(eSet)
  pd <- Biobase::pData(eSet)

  if (nrow(exp) == 0 || ncol(exp) == 0) {
    friendly_stop(
      "ExpressionSet 中的表达矩阵行数或列数为 0，不能继续下游分析。",
      fields = c("data_type")
    )
  }
  if (is.null(rownames(exp)) || any(!nzchar(rownames(exp)))) {
    friendly_stop("表达矩阵缺少行名，无法作为探针 ID 或基因 ID 继续分析。")
  }
  if (is.null(colnames(exp)) || any(!nzchar(colnames(exp)))) {
    friendly_stop("表达矩阵缺少列名，无法与样本信息匹配。")
  }
  if (anyNA(exp)) {
    friendly_stop(
      "表达矩阵中存在 NA。请先检查原始数据，或在进入流程前处理缺失值。",
      fields = c("data_type")
    )
  }

  aligned <- align_expression_and_pd(exp, pd)
  exp <- aligned$exp
  pd <- aligned$pd

  subsetted <- subset_samples_by_config(exp, pd, cfg)
  exp <- subsetted$exp
  pd <- subsetted$pd

  data_type_used <- resolve_data_type(cfg, exp)
  if (identical(data_type_used, "sra_only")) {
    stop_if_sra_only(list(data_type = "sra_only"))
  }

  expression_check <- c(
    paste0("data_type_used: ", data_type_used),
    paste0("dim_expression: ", paste(dim(exp), collapse = " x ")),
    paste0("range_expression: ", paste(signif(safe_range(exp), 5), collapse = " to ")),
    paste0("has_NA: ", anyNA(exp)),
    paste0("has_negative_value: ", any(exp < 0, na.rm = TRUE)),
    paste0("rownames_pd_equal_colnames_exp_before_group: ", identical(rownames(pd), colnames(exp)))
  )
  write_text(expression_check, file.path(paths$metadata_dir, "expression_check.txt"))
  write_text(paste0("data_type_used: ", data_type_used), file.path(paths$metadata_dir, "data_type_used.txt"))

  group <- make_group_from_pd(pd, cfg, paths)
  names(group) <- rownames(pd)

  if (!identical(names(group), colnames(exp))) {
    friendly_stop("Group 的样本顺序和表达矩阵列名不一致。")
  }

  if (identical(data_type_used, "microarray")) {
    exp_processed <- prepare_microarray_expression(exp, cfg, paths)
  } else if (identical(data_type_used, "rnaseq_counts")) {
    exp_processed <- prepare_rnaseq_counts(exp, cfg, paths)
  } else {
    friendly_stop(
      paste0("暂不支持的数据类型：", data_type_used),
      fields = c("data_type")
    )
  }

  group_source <- attr(group, "source") %||% ""
  group_source_value <- if (group_source %in% names(pd)) as.character(pd[[group_source]]) else rep("", nrow(pd))
  group_check <- data.frame(
    sample_id = rownames(pd),
    Group = as.character(group),
    group_source = group_source,
    group_source_value = group_source_value,
    stringsAsFactors = FALSE
  )
  write_csv(group_check, file.path(paths$metadata_dir, "group_check.csv"))

  write_text(
    c(
      paste0("group_source: ", group_source),
      paste0("group_levels: ", paste(levels(group), collapse = ", ")),
      paste0("group_counts: ", paste(names(table(group)), as.integer(table(group)), sep = "=", collapse = "; ")),
      "",
      "解释：levels 的第 1 个水平是对照组，第 2 个水平是处理/疾病组。limma 的 coef=2 将表示第 2 组 vs 第 1 组。"
    ),
    file.path(paths$metadata_dir, "group_info.txt")
  )

  save_rds(exp, file.path(paths$data_dir, "expression_raw.rds"))
  save_rds(exp_processed, file.path(paths$data_dir, "expression_processed.rds"))
  save_rds(group, file.path(paths$data_dir, "group.rds"))
  save_rds(pd, file.path(paths$data_dir, "sample_metadata_used.rds"))

  log_msg(paths, "表达矩阵和分组整理完成。")
  invisible(list(exp = exp_processed, group = group, pd = pd, data_type = data_type_used))
}
