# =========================================================
# run_pipeline.R
#
# 这个脚本做什么：
#   GEO 转录组分析项目的总入口。
#
# 输入：
#   config/config.yaml
#
# 输出：
#   results/<GSE_ID>_<date>/ 下的 metadata/data/tables/figures/report。
# =========================================================

get_script_dir <- function() {
  file_from_source <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (!is.null(file_from_source)) {
    return(dirname(normalizePath(file_from_source, winslash = "/", mustWork = FALSE)))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[[1]]), winslash = "/", mustWork = FALSE)))
  }
  normalizePath(".", winslash = "/", mustWork = TRUE)
}

root_dir <- get_script_dir()
setwd(root_dir)

source("R/01_utils.R")

checkpoint_stop <- function(cfg, paths, flag_name, message, files = NULL, fields = NULL) {
  if (as_config_bool(cfg$manual_checkpoints, TRUE) && as_config_bool(cfg[[flag_name]], FALSE)) {
    friendly_stop(message, files = files, fields = fields)
  }
}

run_precheck_mode <- function(cfg, paths) {
  source("R/02_geo_precheck.R")
  run_geo_precheck(cfg, paths)
}

run_full_mode <- function(cfg, paths) {
  source("R/03_download_geo.R")
  source("R/04_prepare_expression_and_group.R")
  source("R/05_probe_or_gene_annotation.R")
  source("R/06_qc_visualization.R")
  source("R/07_differential_analysis.R")
  source("R/08_deg_visualization.R")
  source("R/09_enrichment_analysis.R")
  source("R/10_render_report.R")

  run_download_geo(cfg, paths)
  checkpoint_stop(
    cfg,
    paths,
    "stop_after_download",
    paste0(
      "已完成 GEO 下载和平台信息整理，按配置在此停止。\n",
      "请检查平台、样本信息和分组候选列；确认无误后把 stop_after_download 改为 false 再运行 full。"
    ),
    files = c(
      file.path(paths$metadata_dir, "platform_candidates.csv"),
      file.path(paths$metadata_dir, "sample_metadata_raw.csv")
    ),
    fields = c("eset_index", "gpl_number", "stop_after_download")
  )

  run_prepare_expression_and_group(cfg, paths)
  checkpoint_stop(
    cfg,
    paths,
    "stop_after_group_check",
    paste0(
      "已完成表达矩阵和分组整理，按配置在此停止。\n",
      "请检查 group_check.csv，确认 Group 是否正确；确认后把 stop_after_group_check 改为 false。"
    ),
    files = c(
      file.path(paths$metadata_dir, "group_check.csv"),
      file.path(paths$metadata_dir, "group_column_candidates.csv")
    ),
    fields = c("group_source_column", "control_keywords", "treatment_keywords", "manual_group_file", "stop_after_group_check")
  )

  run_probe_or_gene_annotation(cfg, paths)
  checkpoint_stop(
    cfg,
    paths,
    "stop_after_annotation_check",
    paste0(
      "已完成探针/基因注释，按配置在此停止。\n",
      "请检查 annotation_info.txt 和 annotation_ids_preview.csv，确认 ID 匹配情况；确认后把 stop_after_annotation_check 改为 false。"
    ),
    files = c(
      file.path(paths$metadata_dir, "annotation_info.txt"),
      file.path(paths$metadata_dir, "annotation_ids_preview.csv")
    ),
    fields = c("annotation_method", "annotation_package", "manual_annotation_file", "stop_after_annotation_check")
  )

  run_qc_visualization(cfg, paths)
  checkpoint_stop(
    cfg,
    paths,
    "stop_after_qc",
    paste0(
      "已完成 QC 图，按配置在此停止。\n",
      "请检查 PCA、样本相关性热图和箱线图；确认样本没有明显问题后把 stop_after_qc 改为 false。"
    ),
    files = c(
      file.path(paths$figures_dir, "boxplot_expression.png"),
      file.path(paths$figures_dir, "pca.png"),
      file.path(paths$figures_dir, "sample_correlation_heatmap.png")
    ),
    fields = c("exclude_samples", "stop_after_qc")
  )

  run_differential_analysis(cfg, paths)
  run_deg_visualization(cfg, paths)
  run_enrichment_analysis(cfg, paths)
  run_render_report(cfg, paths)
}

run_from_qc_mode <- function(cfg, paths) {
  source("R/06_qc_visualization.R")
  source("R/07_differential_analysis.R")
  source("R/08_deg_visualization.R")
  source("R/09_enrichment_analysis.R")
  source("R/10_render_report.R")
  run_qc_visualization(cfg, paths)
  run_differential_analysis(cfg, paths)
  run_deg_visualization(cfg, paths)
  run_enrichment_analysis(cfg, paths)
  run_render_report(cfg, paths)
}

run_from_deg_mode <- function(cfg, paths) {
  source("R/08_deg_visualization.R")
  source("R/09_enrichment_analysis.R")
  source("R/10_render_report.R")
  run_deg_visualization(cfg, paths)
  run_enrichment_analysis(cfg, paths)
  run_render_report(cfg, paths)
}

run_from_enrichment_mode <- function(cfg, paths) {
  source("R/09_enrichment_analysis.R")
  source("R/10_render_report.R")
  run_enrichment_analysis(cfg, paths)
  run_render_report(cfg, paths)
}

main <- function() {
  cfg <- read_config("config/config.yaml")
  paths <- init_result_dirs(cfg, root = root_dir)
  copy_config_used(paths, "config/config.yaml")

  log_msg(paths, "项目目录：", root_dir)
  log_msg(paths, "结果目录：", paths$result_dir)
  log_msg(paths, "运行模式：", cfg$run_mode)

  if (identical(cfg$run_mode, "precheck")) {
    run_precheck_mode(cfg, paths)
  } else if (identical(cfg$run_mode, "full")) {
    run_full_mode(cfg, paths)
  } else if (identical(cfg$run_mode, "from_qc")) {
    run_from_qc_mode(cfg, paths)
  } else if (identical(cfg$run_mode, "from_deg")) {
    run_from_deg_mode(cfg, paths)
  } else if (identical(cfg$run_mode, "from_enrichment")) {
    run_from_enrichment_mode(cfg, paths)
  } else {
    friendly_stop("未知 run_mode。", fields = c("run_mode"))
  }

  log_msg(paths, "流程结束。")
  invisible(paths$result_dir)
}

tryCatch(
  main(),
  error = function(e) {
    message("\n流程停止：\n", conditionMessage(e))
    invisible(NULL)
  }
)
