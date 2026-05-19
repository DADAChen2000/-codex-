# =========================================================
# 02_geo_precheck.R
#
# 这个脚本做什么：
#   只根据 GSE ID 下载 GEO ExpressionSet，检查平台、样本信息、
#   可能的分组列，以及芯片注释包可用性。
#
# 输入：
#   config/config.yaml 中的 gse_id、get_gpl、destdir、eset_index、
#   gpl_number、分组关键词等参数。
#
# 输出：
#   results/<GSE_ID>_<date>/metadata/geo_overview.txt
#   results/<GSE_ID>_<date>/metadata/platform_candidates.csv
#   results/<GSE_ID>_<date>/metadata/sample_metadata_raw.csv
#   results/<GSE_ID>_<date>/metadata/group_column_candidates.csv
# =========================================================

source("R/01_utils.R")

download_geo_for_precheck <- function(cfg, paths) {
  load_required_package("GEOquery")
  load_required_package("Biobase")
  options(timeout = as.numeric(cfg$timeout %||% 100000))

  dir.create(resolve_project_path(cfg$destdir %||% "data", paths$root), recursive = TRUE, showWarnings = FALSE)

  log_msg(paths, "开始下载 GEO：", cfg$gse_id)

  eSet_raw <- tryCatch(
    {
      if (as_config_bool(cfg$use_geoChina, FALSE)) {
        if (!requireNamespace("AnnoProbe", quietly = TRUE)) {
          friendly_stop(
            "use_geoChina = true，但没有安装 AnnoProbe 包。请安装 AnnoProbe，或把 use_geoChina 改成 false。",
            fields = c("use_geoChina")
          )
        }
        AnnoProbe::geoChina(cfg$gse_id)
      } else {
        GEOquery::getGEO(
          cfg$gse_id,
          destdir = resolve_project_path(cfg$destdir %||% "data", paths$root),
          getGPL = as_config_bool(cfg$get_gpl, FALSE)
        )
      }
    },
    error = function(e) {
      friendly_stop(
        paste0(
          "GEO 下载失败：", conditionMessage(e), "\n\n",
          "可能原因：网络不稳定、GSE 编号不存在、GEO 服务器暂时不可用，或数据集不是常规表达矩阵。\n",
          "可以尝试：\n",
          "1. 检查 gse_id 是否写对。\n",
          "2. 把 timeout 设置得更大。\n",
          "3. 手动从 GEO 下载 SOFT/series matrix 文件后放入 data 目录。\n",
          "4. 如果是国内网络，可尝试 use_geoChina。"
        ),
        fields = c("gse_id", "timeout", "destdir", "use_geoChina")
      )
    }
  )

  eSet_raw
}

as_eset_list <- function(eSet_raw) {
  if (inherits(eSet_raw, "ExpressionSet")) {
    list(eSet_raw)
  } else if (is.list(eSet_raw)) {
    eSet_raw
  } else {
    friendly_stop(
      paste0(
        "getGEO() 返回对象不是 ExpressionSet 或 ExpressionSet 列表，而是：",
        paste(class(eSet_raw), collapse = ", "),
        "\n当前流程不能直接处理这个对象。"
      )
    )
  }
}

platform_summary <- function(esets) {
  rows <- lapply(seq_along(esets), function(i) {
    eset <- esets[[i]]
    exp <- Biobase::exprs(eset)
    gpl_number <- tryCatch(Biobase::annotation(eset), error = function(e) NA_character_)
    series_title <- tryCatch(Biobase::experimentData(eset)@title, error = function(e) NA_character_)
    annotation_package <- find_annotation_package(gpl_number)

    recommend <- if (!is.na(annotation_package)) {
      "推荐：找到 Bioconductor 注释包"
    } else {
      "需确认：未找到注释包，可能需要 GPL 表格或 manual_annotation_file"
    }

    data.frame(
      index = i,
      gpl_number = gpl_number,
      sample_count = ncol(exp),
      feature_count = nrow(exp),
      platform_title = series_title,
      tinyarray_annotation_package = annotation_package,
      tinyarray_pkg_found = !is.na(annotation_package),
      recommendation = recommend,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

combine_sample_metadata <- function(esets) {
  rows <- lapply(seq_along(esets), function(i) {
    eset <- esets[[i]]
    pd <- Biobase::pData(eset)
    pd$sample_id <- rownames(pd)
    pd$platform_index <- i
    pd$gpl_number <- tryCatch(Biobase::annotation(eset), error = function(e) NA_character_)
    pd
  })
  common_cols <- Reduce(union, lapply(rows, names))
  rows <- lapply(rows, function(x) {
    missing_cols <- setdiff(common_cols, names(x))
    for (col in missing_cols) {
      x[[col]] <- NA
    }
    x[, common_cols, drop = FALSE]
  })
  do.call(rbind, rows)
}

selected_index_from_config <- function(platforms, cfg) {
  if (nrow(platforms) == 1) {
    return(1L)
  }

  if (!is_auto(cfg$eset_index)) {
    idx <- suppressWarnings(as.integer(cfg$eset_index))
    if (is.na(idx) || idx < 1 || idx > nrow(platforms)) {
      friendly_stop(
        paste0("eset_index = ", cfg$eset_index, " 不合法。请在 platform_candidates.csv 中选择 index。"),
        files = "platform_candidates.csv",
        fields = c("eset_index", "gpl_number")
      )
    }
    return(idx)
  }

  if (!is_auto(cfg$gpl_number)) {
    hit <- which(toupper(platforms$gpl_number) == toupper(as.character(cfg$gpl_number)))
    if (length(hit) != 1) {
      friendly_stop(
        paste0("gpl_number = ", cfg$gpl_number, " 没有唯一匹配的平台。请查看 platform_candidates.csv。"),
        files = "platform_candidates.csv",
        fields = c("eset_index", "gpl_number")
      )
    }
    return(hit)
  }

  NA_integer_
}

run_geo_precheck <- function(cfg, paths) {
  eSet_raw <- download_geo_for_precheck(cfg, paths)
  esets <- as_eset_list(eSet_raw)
  platforms <- platform_summary(esets)

  platform_file <- file.path(paths$metadata_dir, "platform_candidates.csv")
  metadata_file <- file.path(paths$metadata_dir, "sample_metadata_raw.csv")
  group_candidate_file <- file.path(paths$metadata_dir, "group_column_candidates.csv")
  overview_file <- file.path(paths$metadata_dir, "geo_overview.txt")

  write_csv(platforms, platform_file)
  write_csv(combine_sample_metadata(esets), metadata_file)

  group_candidates <- lapply(seq_along(esets), function(i) {
    pd <- Biobase::pData(esets[[i]])
    candidates <- scan_group_columns(pd, cfg)
    if (nrow(candidates) == 0) {
      return(candidates)
    }
    candidates$platform_index <- i
    candidates$gpl_number <- tryCatch(Biobase::annotation(esets[[i]]), error = function(e) NA_character_)
    candidates[, c("platform_index", "gpl_number", setdiff(names(candidates), c("platform_index", "gpl_number"))), drop = FALSE]
  })
  group_candidates <- do.call(rbind, group_candidates)
  write_csv(group_candidates, group_candidate_file)

  selected_index <- selected_index_from_config(platforms, cfg)
  group_status <- "未检查：尚未选择唯一平台。"
  if (!is.na(selected_index)) {
    pd_selected <- Biobase::pData(esets[[selected_index]])
    if (is_auto(cfg$group_source_column)) {
      chosen_col <- choose_auto_group_column(scan_group_columns(pd_selected, cfg))
      if (is.na(chosen_col)) {
        group_status <- "自动分组不可靠：需要用户指定 group_source_column、关键词或 manual_group_file。"
      } else {
        group_guess <- classify_group_text(as.character(pd_selected[[chosen_col]]), cfg)
        group_status <- paste0(
          "自动分组可尝试使用列：", chosen_col,
          "；", cfg$control_label, "=", sum(group_guess == cfg$control_label, na.rm = TRUE),
          "；", cfg$treatment_label, "=", sum(group_guess == cfg$treatment_label, na.rm = TRUE)
        )
      }
    } else {
      group_status <- paste0("将使用用户指定分组列：", cfg$group_source_column)
    }
  }

  overview <- c(
    paste0("GSE ID: ", cfg$gse_id),
    paste0("getGEO object class: ", paste(class(eSet_raw), collapse = ", ")),
    paste0("ExpressionSet count: ", length(esets)),
    paste0("multiple GPL platforms: ", length(unique(platforms$gpl_number)) > 1),
    "",
    "Platform candidates:",
    paste(utils::capture.output(print(platforms)), collapse = "\n"),
    "",
    "Precheck answers:",
    paste0("1. getGEO() 是否得到 ExpressionSet：", all(vapply(esets, inherits, logical(1), what = "ExpressionSet"))),
    paste0("2. getGEO() 返回 ExpressionSet 数量：", length(esets)),
    paste0("3. 是否存在多个 GPL 平台：", length(unique(platforms$gpl_number)) > 1),
    paste0("4. GPL 编号：", paste(unique(platforms$gpl_number), collapse = ", ")),
    paste0("5. 每个平台样本数：", paste(paste0(platforms$gpl_number, "=", platforms$sample_count), collapse = "; ")),
    paste0("6. 每个平台探针/基因数：", paste(paste0(platforms$gpl_number, "=", platforms$feature_count), collapse = "; ")),
    paste0("7. tinyarray::pkg_all 注释包：", paste(paste0(platforms$gpl_number, "=", platforms$tinyarray_annotation_package), collapse = "; ")),
    paste0("8. 可能包含分组信息的列：见 ", group_candidate_file),
    paste0("9. 自动分组状态：", group_status),
    paste0(
      "10. 是否需要手动确认：",
      ifelse(length(esets) > 1 && is.na(selected_index), "是，需要选择平台。", "请根据 group_column_candidates.csv 和 config.yaml 再确认。")
    )
  )
  write_text(overview, overview_file)

  log_msg(paths, "GEO 预检查文件已生成：", paths$metadata_dir)

  if (length(esets) > 1 && is.na(selected_index)) {
    friendly_stop(
      paste0(
        "该 GSE 返回了多个 ExpressionSet/GPL 平台，流程不会默认使用 eSet[[1]]。\n",
        "请打开 platform_candidates.csv，根据样本数、平台编号和注释包情况选择平台，",
        "然后修改 config.yaml 中的 eset_index 或 gpl_number。"
      ),
      files = c(platform_file, metadata_file, group_candidate_file, overview_file),
      fields = c("eset_index", "gpl_number")
    )
  }

  if (!is.na(selected_index) && is_auto(cfg$group_source_column) && grepl("不可靠", group_status)) {
    friendly_stop(
      "平台已唯一确定，但自动分组不可靠。请先人工确认分组信息。",
      files = c(group_candidate_file, metadata_file),
      fields = c("group_source_column", "control_keywords", "treatment_keywords", "manual_group_file")
    )
  }

  invisible(list(eSet_raw = eSet_raw, platforms = platforms, selected_index = selected_index))
}
