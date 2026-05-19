# =========================================================
# 03_download_geo.R
#
# 这个脚本做什么：
#   正式分析阶段下载 GEO 数据，并根据 config.yaml 选择唯一的 ExpressionSet。
#
# 输入：
#   config.yaml 中的 gse_id、eset_index、gpl_number、get_gpl、destdir。
#
# 输出：
#   results/<GSE_ID>_<date>/data/eset.rds
#   results/<GSE_ID>_<date>/metadata/platform_candidates.csv
#   results/<GSE_ID>_<date>/metadata/sample_metadata_raw.csv
#   results/<GSE_ID>_<date>/metadata/platform_info.txt
# =========================================================

source("R/01_utils.R")
source("R/02_geo_precheck.R")

run_download_geo <- function(cfg, paths) {
  stop_if_sra_only(cfg)

  eSet_raw <- download_geo_for_precheck(cfg, paths)
  esets <- as_eset_list(eSet_raw)
  platforms <- platform_summary(esets)
  write_csv(platforms, file.path(paths$metadata_dir, "platform_candidates.csv"))

  selected_index <- selected_index_from_config(platforms, cfg)
  if (length(esets) > 1 && is.na(selected_index)) {
    friendly_stop(
      paste0(
        "该 GSE 有多个 ExpressionSet/GPL 平台，正式分析阶段不能自动使用第一个平台。\n",
        "请打开 platform_candidates.csv，选择平台后修改 config.yaml。"
      ),
      files = file.path(paths$metadata_dir, "platform_candidates.csv"),
      fields = c("eset_index", "gpl_number")
    )
  }

  if (is.na(selected_index)) {
    selected_index <- 1L
  }
  eSet <- esets[[selected_index]]

  pd <- Biobase::pData(eSet)
  pd$sample_id <- rownames(pd)
  write_csv(pd, file.path(paths$metadata_dir, "sample_metadata_raw.csv"))

  exp <- Biobase::exprs(eSet)
  gpl_number <- tryCatch(Biobase::annotation(eSet), error = function(e) NA_character_)
  platform_info <- c(
    paste0("selected_eset_index: ", selected_index),
    paste0("gpl_number: ", gpl_number),
    paste0("sample_count: ", ncol(exp)),
    paste0("feature_count: ", nrow(exp)),
    paste0("tinyarray_annotation_package: ", find_annotation_package(gpl_number)),
    paste0("series_title: ", tryCatch(Biobase::experimentData(eSet)@title, error = function(e) NA_character_))
  )
  write_text(platform_info, file.path(paths$metadata_dir, "platform_info.txt"))

  save_rds(eSet, file.path(paths$data_dir, "eset.rds"))
  log_msg(paths, "已保存选择后的 ExpressionSet：", file.path(paths$data_dir, "eset.rds"))

  invisible(eSet)
}
