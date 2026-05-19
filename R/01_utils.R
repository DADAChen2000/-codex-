# =========================================================
# 01_utils.R
#
# 这个脚本做什么：
#   保存整个 GEO 转录组分析流程会反复用到的工具函数。
#
# 输入：
#   config/config.yaml
#   各步骤产生的 rds/csv 文件
#
# 输出：
#   不直接产生核心分析结果；为其他脚本提供函数。
# =========================================================

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0) y else x
}

is_auto <- function(x) {
  length(x) == 1 && !is.na(x) && tolower(as.character(x)) == "auto"
}

is_blank <- function(x) {
  is.null(x) || length(x) == 0 || all(is.na(x)) || all(trimws(as.character(x)) == "")
}

as_config_bool <- function(x, default = FALSE) {
  if (is.null(x)) {
    return(default)
  }
  if (is.logical(x)) {
    return(isTRUE(x))
  }
  tolower(as.character(x)) %in% c("true", "t", "yes", "y", "1")
}

as_chr_vec <- function(x) {
  if (is.null(x)) {
    character(0)
  } else {
    as.character(unlist(x, use.names = FALSE))
  }
}

project_root <- function() {
  normalizePath(".", winslash = "/", mustWork = TRUE)
}

resolve_project_path <- function(path, root = project_root()) {
  if (is_blank(path)) {
    return("")
  }
  path <- as.character(path)
  if (grepl("^[A-Za-z]:[/\\\\]", path) || startsWith(path, "/")) {
    return(normalizePath(path, winslash = "/", mustWork = FALSE))
  }
  normalizePath(file.path(root, path), winslash = "/", mustWork = FALSE)
}

load_required_package <- function(package, install_hint = TRUE) {
  if (!requireNamespace(package, quietly = TRUE)) {
    hint <- if (install_hint) {
      paste0(
        "\n可以先运行：source('R/00_install_packages.R')\n",
        "如果是芯片平台专属注释包，也可以运行：BiocManager::install('", package, "')"
      )
    } else {
      ""
    }
    stop(
      paste0("缺少 R 包：", package, hint),
      call. = FALSE
    )
  }
  suppressPackageStartupMessages(
    library(package, character.only = TRUE)
  )
  invisible(TRUE)
}

read_config <- function(config_file = "config/config.yaml") {
  load_required_package("yaml")
  if (!file.exists(config_file)) {
    stop("找不到配置文件：", config_file, call. = FALSE)
  }
  cfg <- yaml::read_yaml(config_file)

  if (is_blank(cfg$gse_id)) {
    stop("config.yaml 中必须填写 gse_id，例如 GSE7305。", call. = FALSE)
  }

  valid_modes <- c("precheck", "full", "from_qc", "from_deg", "from_enrichment")
  if (!(cfg$run_mode %in% valid_modes)) {
    stop(
      "run_mode 只能是：",
      paste(valid_modes, collapse = ", "),
      call. = FALSE
    )
  }

  valid_types <- c("auto", "microarray", "rnaseq_counts", "sra_only")
  if (!(cfg$data_type %in% valid_types)) {
    stop(
      "data_type 只能是：",
      paste(valid_types, collapse = ", "),
      call. = FALSE
    )
  }

  cfg
}

init_result_dirs <- function(cfg, root = project_root()) {
  date_tag <- as.character(Sys.Date())
  if (!is_blank(cfg$result_dir_override %||% "")) {
    result_dir <- resolve_project_path(cfg$result_dir_override, root)
  } else {
    result_dir <- file.path(root, cfg$output_dir %||% "results", paste0(cfg$gse_id, "_", date_tag))
  }

  paths <- list(
    root = root,
    result_dir = result_dir,
    metadata_dir = file.path(result_dir, "metadata"),
    data_dir = file.path(result_dir, "data"),
    tables_dir = file.path(result_dir, "tables"),
    figures_dir = file.path(result_dir, "figures"),
    report_dir = file.path(result_dir, "report"),
    logs_dir = file.path(result_dir, "logs")
  )

  for (p in unlist(paths[c("result_dir", "metadata_dir", "data_dir", "tables_dir", "figures_dir", "report_dir", "logs_dir")])) {
    dir.create(p, recursive = TRUE, showWarnings = FALSE)
  }

  paths
}

copy_config_used <- function(paths, config_file = "config/config.yaml") {
  file.copy(config_file, file.path(paths$result_dir, "config_used.yaml"), overwrite = TRUE)
}

log_msg <- function(paths, ..., level = "INFO") {
  text <- paste0("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] [", level, "] ", paste(..., collapse = ""))
  message(text)
  if (!is.null(paths$logs_dir)) {
    cat(text, "\n", file = file.path(paths$logs_dir, "pipeline.log"), append = TRUE)
  }
}

friendly_stop <- function(message, files = NULL, fields = NULL) {
  extra <- character(0)
  if (!is.null(files) && length(files) > 0) {
    extra <- c(extra, "建议先打开这些文件检查：", paste0("  - ", files))
  }
  if (!is.null(fields) && length(fields) > 0) {
    extra <- c(extra, "建议修改 config.yaml 中这些字段：", paste0("  - ", fields))
  }
  stop(paste(c(message, extra), collapse = "\n"), call. = FALSE)
}

write_text <- function(lines, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  writeLines(as.character(lines), con = file, useBytes = TRUE)
}

write_csv <- function(x, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, file = file, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}

read_csv_simple <- function(file) {
  if (!file.exists(file)) {
    stop("找不到文件：", file, call. = FALSE)
  }
  utils::read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
}

save_rds <- function(x, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(x, file)
}

read_rds_or_stop <- function(file, hint = NULL) {
  if (!file.exists(file)) {
    msg <- paste0("找不到需要的中间文件：", file)
    if (!is.null(hint)) {
      msg <- paste0(msg, "\n", hint)
    }
    stop(msg, call. = FALSE)
  }
  readRDS(file)
}

safe_range <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) == 0) {
    return(c(NA_real_, NA_real_))
  }
  range(x, na.rm = TRUE)
}

has_keyword <- function(text, keywords) {
  text <- paste(as.character(text), collapse = " ")
  keywords <- as_chr_vec(keywords)
  keywords <- keywords[nzchar(trimws(keywords))]
  if (length(keywords) == 0 || is.na(text)) {
    return(FALSE)
  }
  any(vapply(keywords, function(k) grepl(k, text, ignore.case = TRUE, fixed = TRUE), logical(1)))
}

matched_keywords <- function(values, keywords) {
  values <- paste(as.character(values), collapse = " || ")
  keywords <- as_chr_vec(keywords)
  keywords <- keywords[nzchar(trimws(keywords))]
  hits <- keywords[vapply(keywords, function(k) grepl(k, values, ignore.case = TRUE, fixed = TRUE), logical(1))]
  paste(unique(hits), collapse = ";")
}

classify_group_text <- function(values, cfg) {
  control_keywords <- as_chr_vec(cfg$control_keywords)
  treatment_keywords <- as_chr_vec(cfg$treatment_keywords)
  control_label <- cfg$control_label %||% "Control"
  treatment_label <- cfg$treatment_label %||% "Treatment"

  out <- rep(NA_character_, length(values))
  for (i in seq_along(values)) {
    text <- values[[i]]
    hit_control <- has_keyword(text, control_keywords)
    hit_treatment <- has_keyword(text, treatment_keywords)

    if (hit_control && !hit_treatment) {
      out[[i]] <- control_label
    } else if (hit_treatment && !hit_control) {
      out[[i]] <- treatment_label
    } else if (hit_control && hit_treatment) {
      out[[i]] <- "AMBIGUOUS"
    } else {
      out[[i]] <- NA_character_
    }
  }
  out
}

scan_group_columns <- function(pd, cfg) {
  char_cols <- names(pd)[vapply(pd, function(x) is.character(x) || is.factor(x), logical(1))]
  if (length(char_cols) == 0) {
    return(data.frame(
      column_name = character(0),
      unique_value_examples = character(0),
      matched_control_keywords = character(0),
      matched_treatment_keywords = character(0),
      missing_count = integer(0),
      control_count = integer(0),
      treatment_count = integer(0),
      ambiguous_count = integer(0),
      unassigned_count = integer(0),
      stringsAsFactors = FALSE
    ))
  }

  rows <- lapply(char_cols, function(col) {
    values <- as.character(pd[[col]])
    group_guess <- classify_group_text(values, cfg)
    examples <- unique(values[!is.na(values) & nzchar(values)])
    examples <- examples[seq_len(min(length(examples), 6))]
    data.frame(
      column_name = col,
      unique_value_examples = paste(examples, collapse = " | "),
      matched_control_keywords = matched_keywords(values, cfg$control_keywords),
      matched_treatment_keywords = matched_keywords(values, cfg$treatment_keywords),
      missing_count = sum(is.na(values) | !nzchar(values)),
      control_count = sum(group_guess == cfg$control_label, na.rm = TRUE),
      treatment_count = sum(group_guess == cfg$treatment_label, na.rm = TRUE),
      ambiguous_count = sum(group_guess == "AMBIGUOUS", na.rm = TRUE),
      unassigned_count = sum(is.na(group_guess)),
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows)
}

choose_auto_group_column <- function(candidates) {
  reliable <- candidates[
    candidates$control_count > 0 &
      candidates$treatment_count > 0 &
      candidates$ambiguous_count == 0 &
      candidates$unassigned_count == 0,
    ,
    drop = FALSE
  ]

  if (nrow(reliable) == 1) {
    return(reliable$column_name[[1]])
  }
  NA_character_
}

make_group_from_pd <- function(pd, cfg, paths) {
  manual_group_file <- resolve_project_path(cfg$manual_group_file %||% "", paths$root)

  if (!is_blank(manual_group_file)) {
    if (!file.exists(manual_group_file)) {
      friendly_stop(
        paste0("manual_group_file 已填写，但找不到文件：", manual_group_file),
        fields = c("manual_group_file")
      )
    }
    group_df <- read_csv_simple(manual_group_file)
    required_cols <- c("sample_id", "Group")
    if (!all(required_cols %in% names(group_df))) {
      friendly_stop(
        "manual_group_file 必须包含两列：sample_id, Group。",
        files = manual_group_file,
        fields = c("manual_group_file")
      )
    }
    group_df$sample_id <- as.character(group_df$sample_id)
    group_df$Group <- as.character(group_df$Group)
    group_vec <- group_df$Group[match(rownames(pd), group_df$sample_id)]
    source_desc <- paste0("manual_group_file: ", manual_group_file)
  } else {
    if (is_auto(cfg$group_source_column)) {
      candidates <- scan_group_columns(pd, cfg)
      write_csv(candidates, file.path(paths$metadata_dir, "group_column_candidates.csv"))
      chosen_col <- choose_auto_group_column(candidates)
      if (is.na(chosen_col)) {
        friendly_stop(
          paste0(
            "无法可靠自动识别分组。请先检查 group_column_candidates.csv 和 sample_metadata_raw.csv。\n",
            "常见处理方式：指定 group_source_column，调整 control_keywords/treatment_keywords，或提供 manual_group_file。"
          ),
          files = c(
            file.path(paths$metadata_dir, "group_column_candidates.csv"),
            file.path(paths$metadata_dir, "sample_metadata_raw.csv")
          ),
          fields = c("group_source_column", "control_keywords", "treatment_keywords", "manual_group_file")
        )
      }
    } else {
      chosen_col <- as.character(cfg$group_source_column)
      if (!(chosen_col %in% names(pd))) {
        friendly_stop(
          paste0("group_source_column = ", chosen_col, "，但样本信息表中没有这一列。"),
          files = file.path(paths$metadata_dir, "sample_metadata_raw.csv"),
          fields = c("group_source_column")
        )
      }
    }

    group_vec <- classify_group_text(as.character(pd[[chosen_col]]), cfg)
    group_vec[group_vec == "AMBIGUOUS"] <- NA_character_
    source_desc <- chosen_col
  }

  group_levels <- as_chr_vec(cfg$group_levels)
  if (length(group_levels) < 2) {
    group_levels <- c(cfg$control_label, cfg$treatment_label)
  }
  group <- factor(group_vec, levels = group_levels)

  if (any(is.na(group))) {
    group_check <- data.frame(
      sample_id = rownames(pd),
      Group = as.character(group),
      stringsAsFactors = FALSE
    )
    write_csv(group_check, file.path(paths$metadata_dir, "group_check.csv"))
    friendly_stop(
      "分组结果中存在 NA，不能继续差异分析。请检查关键词、分组列或手动分组文件。",
      files = c(
        file.path(paths$metadata_dir, "group_check.csv"),
        file.path(paths$metadata_dir, "group_column_candidates.csv"),
        file.path(paths$metadata_dir, "sample_metadata_raw.csv")
      ),
      fields = c("group_source_column", "control_keywords", "treatment_keywords", "manual_group_file")
    )
  }

  if (length(unique(group)) < 2) {
    friendly_stop(
      "分组结果少于 2 组，不能做二分组差异分析。",
      files = file.path(paths$metadata_dir, "group_check.csv"),
      fields = c("group_source_column", "group_levels", "manual_group_file")
    )
  }

  attr(group, "source") <- source_desc
  group
}

align_expression_and_pd <- function(exp, pd) {
  common_samples <- intersect(colnames(exp), rownames(pd))
  if (length(common_samples) == 0) {
    friendly_stop("表达矩阵列名和样本信息行名没有交集，无法匹配样本。")
  }
  exp <- exp[, common_samples, drop = FALSE]
  pd <- pd[common_samples, , drop = FALSE]
  list(exp = exp, pd = pd)
}

subset_samples_by_config <- function(exp, pd, cfg) {
  include_samples <- as_chr_vec(cfg$include_samples)
  exclude_samples <- as_chr_vec(cfg$exclude_samples)

  keep <- colnames(exp)
  if (length(include_samples) > 0) {
    missing_include <- setdiff(include_samples, keep)
    if (length(missing_include) > 0) {
      friendly_stop(
        paste0("include_samples 中这些样本不在表达矩阵里：", paste(missing_include, collapse = ", ")),
        fields = c("include_samples")
      )
    }
    keep <- include_samples
  }
  if (length(exclude_samples) > 0) {
    keep <- setdiff(keep, exclude_samples)
  }
  if (length(keep) < 2) {
    friendly_stop("样本筛选后少于 2 个样本，不能继续分析。", fields = c("include_samples", "exclude_samples"))
  }
  list(exp = exp[, keep, drop = FALSE], pd = pd[keep, , drop = FALSE])
}

guess_log2_transform <- function(exp) {
  r <- safe_range(exp)
  if (is.na(r[[1]]) || is.na(r[[2]])) {
    return(list(do_log2 = FALSE, reason = "表达矩阵没有有限数值，无法判断 log2 转换。"))
  }
  if (r[[1]] < 0) {
    return(list(
      do_log2 = FALSE,
      reason = "表达矩阵存在负值，不能直接 log2(exp + 1)。通常这说明数据已经过某种归一化或中心化，请人工检查。"
    ))
  }
  if (r[[2]] > 50) {
    return(list(
      do_log2 = TRUE,
      reason = paste0("表达值最大值为 ", signif(r[[2]], 4), "，明显偏大，自动执行 log2 转换。")
    ))
  }
  list(
    do_log2 = FALSE,
    reason = paste0("表达值范围约为 ", paste(signif(r, 4), collapse = " 到 "), "，看起来可能已经是 log2 后数据。")
  )
}

apply_log2_policy <- function(exp, cfg, paths) {
  policy <- cfg$log2_transform %||% "auto"
  offset <- as.numeric(cfg$log2_offset %||% 1)
  r <- safe_range(exp)
  note <- ""

  if (is_auto(policy)) {
    guess <- guess_log2_transform(exp)
    do_log2 <- guess$do_log2
    note <- guess$reason
  } else {
    do_log2 <- as_config_bool(policy)
    note <- paste0("根据 config.yaml 中 log2_transform = ", policy, " 执行。")
  }

  if (do_log2) {
    if (!is.na(r[[1]]) && r[[1]] < 0) {
      friendly_stop(
        paste0(
          "表达矩阵存在负值，不能直接执行 log2(exp + ", offset, ")。\n",
          "请人工检查数据是否已经标准化，必要时把 log2_transform 改为 false。"
        ),
        fields = c("log2_transform", "log2_offset")
      )
    }
    exp <- log2(exp + offset)
  }

  write_text(
    c(
      paste0("log2_transform_used: ", do_log2),
      paste0("expression_range_before: ", paste(signif(r, 5), collapse = " to ")),
      paste0("reason: ", note)
    ),
    file.path(paths$metadata_dir, "expression_preprocess_info.txt")
  )

  attr(exp, "log2_transform_used") <- do_log2
  attr(exp, "log2_transform_reason") <- note
  exp
}

find_annotation_package <- function(gpl_number) {
  if (is_blank(gpl_number) || is_auto(gpl_number)) {
    return(NA_character_)
  }
  if (!requireNamespace("tinyarray", quietly = TRUE)) {
    return(NA_character_)
  }

  pkg_all <- tryCatch(
    get("pkg_all", envir = asNamespace("tinyarray")),
    error = function(e) NULL
  )
  if (is.null(pkg_all)) {
    env <- new.env(parent = emptyenv())
    try(utils::data("pkg_all", package = "tinyarray", envir = env), silent = TRUE)
    if (exists("pkg_all", envir = env)) {
      pkg_all <- get("pkg_all", envir = env)
    }
  }
  if (is.null(pkg_all) || !is.data.frame(pkg_all)) {
    return(NA_character_)
  }

  nm <- tolower(names(pkg_all))
  gpl_col <- names(pkg_all)[which(nm %in% c("gpl", "platform", "gpl_number"))[1]]
  if (is.na(gpl_col)) {
    gpl_col <- names(pkg_all)[1]
  }
  rows <- pkg_all[toupper(as.character(pkg_all[[gpl_col]])) == toupper(gpl_number), , drop = FALSE]
  if (nrow(rows) == 0) {
    return(NA_character_)
  }
  pkg_col <- names(rows)[grep("pkg|package|db", tolower(names(rows)))[1]]
  if (is.na(pkg_col)) {
    pkg_col <- names(rows)[min(2, ncol(rows))]
  }
  pkg <- as.character(rows[[pkg_col]][[1]])
  if (is_blank(pkg)) {
    NA_character_
  } else {
    pkg
  }
}

install_bioc_package_if_missing <- function(package) {
  if (requireNamespace(package, quietly = TRUE)) {
    return(invisible(TRUE))
  }
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
  }
  BiocManager::install(package, ask = FALSE, update = FALSE)
  invisible(TRUE)
}

get_orgdb_object <- function(cfg) {
  orgdb_package <- cfg$orgdb_package
  load_required_package(orgdb_package)
  db <- tryCatch(
    get(orgdb_package, envir = asNamespace(orgdb_package)),
    error = function(e) NULL
  )
  if (is.null(db)) {
    pkg_env <- paste0("package:", orgdb_package)
    if (pkg_env %in% search()) {
      db <- tryCatch(get(orgdb_package, envir = as.environment(pkg_env)), error = function(e) NULL)
    }
  }
  if (is.null(db)) {
    stop("已加载 ", orgdb_package, "，但没有找到同名 OrgDb 对象。", call. = FALSE)
  }
  db
}

strip_ensembl_version <- function(x) {
  sub("\\.[0-9]+$", "", as.character(x))
}

guess_gene_id_type <- function(ids) {
  ids <- strip_ensembl_version(ids)
  ids <- ids[!is.na(ids) & nzchar(ids)]
  if (length(ids) == 0) {
    return("SYMBOL")
  }
  test_ids <- head(ids, 200)
  if (mean(grepl("^ENS[A-Z]*G[0-9]+", test_ids)) > 0.5) {
    return("ENSEMBL")
  }
  if (mean(grepl("^[0-9]+$", test_ids)) > 0.5) {
    return("ENTREZID")
  }
  "SYMBOL"
}

save_ggplot_figure <- function(plot, basename, paths, cfg, width = NULL, height = NULL) {
  load_required_package("ggplot2")
  width <- width %||% as.numeric(cfg$figure_width %||% 8)
  height <- height %||% as.numeric(cfg$figure_height %||% 6)

  if (as_config_bool(cfg$save_png, TRUE)) {
    ggplot2::ggsave(
      filename = file.path(paths$figures_dir, paste0(basename, ".png")),
      plot = plot,
      width = width,
      height = height,
      dpi = 300
    )
  }
  if (as_config_bool(cfg$save_pdf, TRUE)) {
    ggplot2::ggsave(
      filename = file.path(paths$figures_dir, paste0(basename, ".pdf")),
      plot = plot,
      width = width,
      height = height
    )
  }
}

save_base_plot <- function(expr, basename, paths, cfg, width = NULL, height = NULL) {
  width <- width %||% as.numeric(cfg$figure_width %||% 8)
  height <- height %||% as.numeric(cfg$figure_height %||% 6)
  if (as_config_bool(cfg$save_png, TRUE)) {
    png(file.path(paths$figures_dir, paste0(basename, ".png")), width = width, height = height, units = "in", res = 300)
    force(expr)
    dev.off()
  }
  if (as_config_bool(cfg$save_pdf, TRUE)) {
    pdf(file.path(paths$figures_dir, paste0(basename, ".pdf")), width = width, height = height)
    force(expr)
    dev.off()
  }
}

write_empty_result <- function(file, message) {
  write_csv(data.frame(message = message, stringsAsFactors = FALSE), file)
}

safe_top_n <- function(x, n) {
  n <- min(length(x), as.integer(n))
  if (n <= 0) {
    return(x[0])
  }
  x[seq_len(n)]
}

stop_if_sra_only <- function(cfg) {
  if (identical(cfg$data_type, "sra_only")) {
    friendly_stop(
      paste0(
        "当前 data_type = sra_only。\n",
        "这表示 GEO 只提供 SRA/FASTQ 或你准备从原始测序数据开始。\n",
        "本项目是下游表达矩阵分析流程，不能直接从 FASTQ 做质控、比对和定量。\n",
        "请先完成 FastQC/MultiQC、比对或定量、featureCounts/salmon 等上游步骤，得到 counts 矩阵后再使用 rnaseq_counts 流程。"
      ),
      fields = c("data_type")
    )
  }
}
