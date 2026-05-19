# =========================================================
# 10_render_report.R
#
# 这个脚本做什么：
#   使用 report/report.Rmd 生成 HTML 报告。
#
# 输入：
#   report/report.Rmd
#   results/<GSE_ID>_<date>/ 下的中间结果、表格和图片。
#
# 输出：
#   results/<GSE_ID>_<date>/report/report.html
# =========================================================

source("R/01_utils.R")

write_report_render_error <- function(paths, lines) {
  write_text(
    c(
      paste0("time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
      lines,
      "",
      "说明：DEG、tables、figures 等分析结果可能已经生成；失败的是 report.html 渲染。",
      "解决方法：安装 Pandoc，或在 config.yaml 中设置 pandoc_dir，或在系统环境变量中设置 RSTUDIO_PANDOC。"
    ),
    file.path(paths$metadata_dir, "report_render_error.txt")
  )
}

ensure_pandoc_available <- function(cfg, paths) {
  if (rmarkdown::pandoc_available()) {
    return(TRUE)
  }

  pandoc_dir <- cfg$pandoc_dir %||% ""
  if (!is_blank(pandoc_dir) && dir.exists(pandoc_dir)) {
    Sys.setenv(RSTUDIO_PANDOC = pandoc_dir)
    try(rmarkdown::find_pandoc(cache = FALSE), silent = TRUE)
    if (rmarkdown::pandoc_available()) {
      log_msg(paths, "已通过 config.yaml 中的 pandoc_dir 找到 Pandoc：", pandoc_dir)
      return(TRUE)
    }
  }

  write_report_render_error(
    paths,
    c(
      "report_render_status: failed",
      "reason: Pandoc 不可用，无法渲染 R Markdown 报告。",
      paste0("pandoc_dir_from_config: ", pandoc_dir),
      paste0("RSTUDIO_PANDOC: ", Sys.getenv("RSTUDIO_PANDOC", unset = "")),
      "提示：如果 RStudio 中 Pandoc 可用，但 Rscript 不可用，通常需要把 RStudio/Quarto 自带 Pandoc 目录写入 pandoc_dir。"
    )
  )
  log_msg(
    paths,
    "未找到 Pandoc，跳过 report.html 渲染。分析表格和图片仍保存在结果目录中；详情见 metadata/report_render_error.txt。",
    level = "WARN"
  )
  FALSE
}

run_render_report <- function(cfg, paths) {
  load_required_package("rmarkdown")
  input <- file.path(paths$root, "report", "report.Rmd")
  if (!file.exists(input)) {
    friendly_stop("找不到 report/report.Rmd，无法生成报告。")
  }

  if (!ensure_pandoc_available(cfg, paths)) {
    return(invisible(NA_character_))
  }

  output_file <- "report.html"
  log_msg(paths, "开始渲染 R Markdown 报告。")
  render_ok <- tryCatch(
    {
      rmarkdown::render(
        input = input,
        output_file = output_file,
        output_dir = paths$report_dir,
        params = list(
          result_dir = paths$result_dir,
          config_file = file.path(paths$result_dir, "config_used.yaml")
        ),
        envir = new.env(parent = globalenv()),
        quiet = TRUE
      )
      log_msg(paths, "报告已生成：", file.path(paths$report_dir, output_file))
      TRUE
    },
    error = function(e) {
      write_report_render_error(
        paths,
        c(
          "report_render_status: failed",
          paste0("reason: ", conditionMessage(e)),
          paste0("pandoc_available: ", rmarkdown::pandoc_available()),
          paste0("pandoc_dir_from_config: ", cfg$pandoc_dir %||% ""),
          paste0("RSTUDIO_PANDOC: ", Sys.getenv("RSTUDIO_PANDOC", unset = ""))
        )
      )
      log_msg(
        paths,
        "报告生成失败，但分析表格和图片仍保存在结果目录中。详情见 metadata/report_render_error.txt。",
        level = "WARN"
      )
      FALSE
    }
  )
  if (!render_ok) {
    return(invisible(NA_character_))
  }
  invisible(file.path(paths$report_dir, output_file))
}
