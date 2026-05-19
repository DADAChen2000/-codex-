# =========================================================
# 00_install_packages.R
#
# 这个脚本做什么：
#   第一次使用项目时，安装主流程需要的 CRAN 和 Bioconductor 包。
#
# 输入：
#   无。可选：你可以先手动设置 CRAN/Bioconductor 镜像。
#
# 输出：
#   安装 R 包。不会产生分析结果。
# =========================================================

options(timeout = 100000)
options(stringsAsFactors = FALSE)

# 如果你在国内网络环境下下载很慢，可以取消下面两行注释。
# options(repos = c(CRAN = "https://mirrors.westlake.edu.cn/CRAN/"))
# options(BioC_mirror = "https://mirrors.westlake.edu.cn/bioconductor")

cran_packages <- c(
  "yaml",
  "ggplot2",
  "dplyr",
  "tidyr",
  "stringr",
  "readr",
  "tibble",
  "pheatmap",
  "ggrepel",
  "RColorBrewer",
  "rmarkdown",
  "knitr"
)

bioc_packages <- c(
  "GEOquery",
  "Biobase",
  "limma",
  "edgeR",
  "DESeq2",
  "clusterProfiler",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "org.Mm.eg.db",
  "enrichplot",
  "rtracklayer",
  "tinyarray"
)

install_missing_cran <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
  if (length(missing) > 0) {
    message("安装 CRAN 包：", paste(missing, collapse = ", "))
    install.packages(missing)
  } else {
    message("CRAN 包都已安装。")
  }
}

install_missing_bioc <- function(pkgs) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
  }
  missing <- pkgs[!vapply(pkgs, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
  if (length(missing) > 0) {
    message("安装 Bioconductor 包：", paste(missing, collapse = ", "))
    BiocManager::install(missing, ask = FALSE, update = FALSE)
  } else {
    message("Bioconductor 包都已安装。")
  }
}

install_missing_cran(cran_packages)
install_missing_bioc(bioc_packages)

message("包安装检查完成。下一步可以运行：source('run_pipeline.R')")
