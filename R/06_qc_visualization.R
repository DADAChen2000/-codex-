# =========================================================
# 06_qc_visualization.R
#
# 这个脚本做什么：
#   绘制表达矩阵 QC 图：箱线图、PCA、样本相关性热图、
#   top variable genes 热图。
#
# 输入：
#   data/expression_processed.rds
#   data/group.rds
#
# 输出：
#   figures/boxplot_expression.png
#   figures/pca.png
#   figures/sample_correlation_heatmap.png
#   figures/top_variable_heatmap.png
# =========================================================

source("R/01_utils.R")
source("R/05_probe_or_gene_annotation.R")

expression_for_visualization <- function(exp, data_type) {
  if (identical(data_type, "rnaseq_counts")) {
    load_required_package("edgeR")
    return(edgeR::cpm(exp, log = TRUE, prior.count = 1))
  }
  exp
}

save_pheatmap_figure <- function(mat, basename, paths, cfg, ...) {
  load_required_package("pheatmap")
  width <- as.numeric(cfg$figure_width %||% 8)
  height <- as.numeric(cfg$figure_height %||% 6)
  if (as_config_bool(cfg$save_png, TRUE)) {
    pheatmap::pheatmap(
      mat,
      filename = file.path(paths$figures_dir, paste0(basename, ".png")),
      width = width,
      height = height,
      ...
    )
  }
  if (as_config_bool(cfg$save_pdf, TRUE)) {
    pheatmap::pheatmap(
      mat,
      filename = file.path(paths$figures_dir, paste0(basename, ".pdf")),
      width = width,
      height = height,
      ...
    )
  }
}

plot_boxplot_expression <- function(exp_plot, group, cfg, paths) {
  load_required_package("ggplot2")
  plot_df <- data.frame(
    sample = rep(colnames(exp_plot), each = nrow(exp_plot)),
    expression = as.vector(exp_plot),
    Group = rep(as.character(group[colnames(exp_plot)]), each = nrow(exp_plot)),
    stringsAsFactors = FALSE
  )
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = sample, y = expression, fill = Group)) +
    ggplot2::geom_boxplot(outlier.size = 0.2) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    ggplot2::labs(x = "Sample", y = "Expression", title = "Expression Distribution")
  save_ggplot_figure(p, "boxplot_expression", paths, cfg)
}

plot_pca <- function(exp_plot, group, cfg, paths) {
  load_required_package("ggplot2")
  gene_sd <- apply(exp_plot, 1, stats::sd, na.rm = TRUE)
  keep <- is.finite(gene_sd) & gene_sd > 0
  exp_use <- exp_plot[keep, , drop = FALSE]
  if (nrow(exp_use) < 2 || ncol(exp_use) < 2) {
    write_text("基因数或样本数太少，无法绘制 PCA。", file.path(paths$metadata_dir, "pca_note.txt"))
    return(invisible(NULL))
  }

  top_n <- min(5000, nrow(exp_use))
  top_genes <- names(sort(gene_sd[keep], decreasing = TRUE))[seq_len(top_n)]
  exp_use <- exp_use[top_genes, , drop = FALSE]

  pca <- stats::prcomp(t(exp_use), center = TRUE, scale. = TRUE)
  if (ncol(pca$x) < 2) {
    write_text("PCA 结果少于 2 个主成分，无法绘制 PC1-PC2 图。样本数太少时可能出现这种情况。", file.path(paths$metadata_dir, "pca_note.txt"))
    return(invisible(NULL))
  }
  var_percent <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 2)
  pca_df <- data.frame(
    sample = rownames(pca$x),
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    Group = as.character(group[rownames(pca$x)]),
    stringsAsFactors = FALSE
  )

  p <- ggplot2::ggplot(pca_df, ggplot2::aes(x = PC1, y = PC2, color = Group, label = sample)) +
    ggplot2::geom_point(size = 3) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(
      title = "PCA",
      x = paste0("PC1 (", var_percent[1], "%)"),
      y = paste0("PC2 (", var_percent[2], "%)")
    )

  group_counts <- table(group)
  if (length(group_counts) >= 2 && min(group_counts) >= 3) {
    p <- p + ggplot2::stat_ellipse(ggplot2::aes(group = Group), linewidth = 0.4)
  } else {
    write_text(
      "每组样本数少于 3，未绘制 PCA 置信椭圆。这是正常现象，不代表 PCA 失败。",
      file.path(paths$metadata_dir, "pca_note.txt")
    )
  }
  save_ggplot_figure(p, "pca", paths, cfg)
}

plot_sample_correlation <- function(exp_plot, group, cfg, paths) {
  if (ncol(exp_plot) < 2) {
    write_text("样本数少于 2，无法绘制相关性热图。", file.path(paths$metadata_dir, "sample_correlation_note.txt"))
    return(invisible(NULL))
  }
  corr <- stats::cor(exp_plot, method = "pearson", use = "pairwise.complete.obs")
  anno <- data.frame(Group = group[colnames(corr)])
  rownames(anno) <- colnames(corr)
  save_pheatmap_figure(
    corr,
    "sample_correlation_heatmap",
    paths,
    cfg,
    annotation_col = anno,
    annotation_row = anno,
    main = "Sample Correlation",
    show_rownames = TRUE,
    show_colnames = TRUE
  )
}

plot_top_variable_heatmap <- function(exp_plot, group, cfg, paths) {
  gene_sd <- apply(exp_plot, 1, stats::sd, na.rm = TRUE)
  gene_sd <- gene_sd[is.finite(gene_sd) & gene_sd > 0]
  if (length(gene_sd) < 2) {
    write_text("可用于热图的基因少于 2 个，无法绘制 top variable heatmap。", file.path(paths$metadata_dir, "top_variable_heatmap_note.txt"))
    return(invisible(NULL))
  }

  top_n <- min(as.integer(cfg$top_variable_genes %||% 1000), length(gene_sd))
  top_genes <- names(sort(gene_sd, decreasing = TRUE))[seq_len(top_n)]
  mat <- exp_plot[top_genes, , drop = FALSE]
  anno <- data.frame(Group = group[colnames(mat)])
  rownames(anno) <- colnames(mat)

  save_pheatmap_figure(
    mat,
    "top_variable_heatmap",
    paths,
    cfg,
    scale = cfg$heatmap_scale %||% "row",
    show_rownames = as_config_bool(cfg$show_rownames, FALSE),
    show_colnames = as_config_bool(cfg$show_colnames, FALSE),
    annotation_col = anno,
    main = paste0("Top Variable Genes (n=", top_n, ")")
  )
}

run_qc_visualization <- function(cfg, paths) {
  exp <- read_rds_or_stop(file.path(paths$data_dir, "expression_processed.rds"))
  group <- read_rds_or_stop(file.path(paths$data_dir, "group.rds"))
  data_type <- read_data_type_used(paths, cfg)
  exp_plot <- expression_for_visualization(exp, data_type)

  if (!identical(colnames(exp_plot), names(group))) {
    friendly_stop("QC 阶段发现表达矩阵列名和 Group 名称不一致。")
  }

  plot_boxplot_expression(exp_plot, group, cfg, paths)
  plot_pca(exp_plot, group, cfg, paths)
  plot_sample_correlation(exp_plot, group, cfg, paths)
  plot_top_variable_heatmap(exp_plot, group, cfg, paths)

  save_rds(exp_plot, file.path(paths$data_dir, "expression_for_visualization.rds"))
  log_msg(paths, "QC 图绘制完成。")
  invisible(exp_plot)
}
