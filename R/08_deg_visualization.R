# =========================================================
# 08_deg_visualization.R
#
# 这个脚本做什么：
#   根据 logFC 和 P/FDR 阈值标记 up/down/stable，
#   输出差异基因表、火山图和差异基因热图。
#
# 输入：
#   tables/deg_all.csv 或 data/deg.rds
#   data/expression_processed.rds
#   data/group.rds
#
# 输出：
#   tables/deg_filtered.csv
#   tables/deg_up.csv
#   tables/deg_down.csv
#   figures/volcano.png
#   figures/deg_heatmap.png
# =========================================================

source("R/01_utils.R")
source("R/06_qc_visualization.R")

add_change_column <- function(deg, cfg) {
  p_col <- cfg$p_value_type %||% "adj.P.Val"
  if (!(p_col %in% names(deg))) {
    friendly_stop(
      paste0("deg 中找不到 p_value_type 指定的列：", p_col),
      fields = c("p_value_type")
    )
  }
  if (!("logFC" %in% names(deg))) {
    friendly_stop("deg 中找不到 logFC 列，无法筛选差异基因。")
  }

  logFC_cutoff <- as.numeric(cfg$logFC_cutoff %||% 1)
  p_cutoff <- as.numeric(cfg$p_cutoff %||% 0.05)

  deg$change <- "stable"
  deg$change[!is.na(deg[[p_col]]) & deg[[p_col]] < p_cutoff & deg$logFC > logFC_cutoff] <- "up"
  deg$change[!is.na(deg[[p_col]]) & deg[[p_col]] < p_cutoff & deg$logFC < -logFC_cutoff] <- "down"
  deg
}

plot_volcano <- function(deg, cfg, paths) {
  load_required_package("ggplot2")
  p_col <- cfg$p_value_type %||% "adj.P.Val"
  plot_df <- deg
  plot_df$p_for_plot <- plot_df[[p_col]]
  positive_p <- plot_df$p_for_plot[is.finite(plot_df$p_for_plot) & plot_df$p_for_plot > 0]
  min_positive <- if (length(positive_p) == 0) 1e-300 else min(positive_p)
  plot_df$p_for_plot[is.na(plot_df$p_for_plot)] <- 1
  plot_df$p_for_plot[plot_df$p_for_plot <= 0] <- min_positive
  plot_df$label_name <- if ("symbol" %in% names(plot_df)) plot_df$symbol else plot_df$feature_id
  plot_df$label_name[is.na(plot_df$label_name) | !nzchar(plot_df$label_name)] <- plot_df$feature_id[is.na(plot_df$label_name) | !nzchar(plot_df$label_name)]

  colors <- c(up = "#D73027", down = "#4575B4", stable = "grey70")
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = logFC, y = -log10(p_for_plot), color = change)) +
    ggplot2::geom_point(alpha = 0.75, size = 1.2) +
    ggplot2::scale_color_manual(values = colors, drop = FALSE) +
    ggplot2::geom_vline(xintercept = c(-as.numeric(cfg$logFC_cutoff), as.numeric(cfg$logFC_cutoff)), linetype = "dashed", color = "grey40") +
    ggplot2::geom_hline(yintercept = -log10(as.numeric(cfg$p_cutoff)), linetype = "dashed", color = "grey40") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(
      title = "Volcano Plot",
      x = "logFC",
      y = paste0("-log10(", p_col, ")"),
      color = "change"
    )

  label_n <- as.integer(cfg$volcano_label_top_n %||% 10)
  sig_df <- plot_df[plot_df$change != "stable" & !is.na(plot_df$label_name), , drop = FALSE]
  if (label_n > 0 && nrow(sig_df) > 0 && requireNamespace("ggrepel", quietly = TRUE)) {
    sig_df <- sig_df[order(sig_df$p_for_plot, -abs(sig_df$logFC)), , drop = FALSE]
    label_df <- sig_df[seq_len(min(label_n, nrow(sig_df))), , drop = FALSE]
    p <- p + ggrepel::geom_text_repel(
      data = label_df,
      ggplot2::aes(label = label_name),
      size = 3,
      max.overlaps = Inf,
      show.legend = FALSE
    )
  }

  save_ggplot_figure(p, "volcano", paths, cfg)
}

plot_deg_heatmap <- function(deg, cfg, paths) {
  exp <- read_rds_or_stop(file.path(paths$data_dir, "expression_processed.rds"))
  group <- read_rds_or_stop(file.path(paths$data_dir, "group.rds"))
  data_type <- read_data_type_used(paths, cfg)
  exp_plot <- expression_for_visualization(exp, data_type)

  p_col <- cfg$p_value_type %||% "adj.P.Val"
  deg_sig <- deg[deg$change != "stable" & deg$feature_id %in% rownames(exp_plot), , drop = FALSE]
  if (nrow(deg_sig) < 2) {
    write_text(
      "显著差异基因少于 2 个，未绘制 deg_heatmap。这通常说明阈值较严格、数据差异弱或 ID 匹配不足。",
      file.path(paths$metadata_dir, "deg_heatmap_note.txt")
    )
    return(invisible(NULL))
  }

  deg_sig <- deg_sig[order(deg_sig[[p_col]], -abs(deg_sig$logFC)), , drop = FALSE]
  deg_sig <- deg_sig[seq_len(min(50, nrow(deg_sig))), , drop = FALSE]
  mat <- exp_plot[deg_sig$feature_id, , drop = FALSE]
  row_sd <- apply(mat, 1, stats::sd, na.rm = TRUE)
  mat <- mat[is.finite(row_sd) & row_sd > 0, , drop = FALSE]
  deg_sig <- deg_sig[is.finite(row_sd) & row_sd > 0, , drop = FALSE]
  if (nrow(mat) < 2) {
    write_text(
      "显著差异基因中可用于行标准化热图的基因少于 2 个，未绘制 deg_heatmap。",
      file.path(paths$metadata_dir, "deg_heatmap_note.txt")
    )
    return(invisible(NULL))
  }

  row_label <- if ("symbol" %in% names(deg_sig)) deg_sig$symbol else deg_sig$feature_id
  row_label[is.na(row_label) | !nzchar(row_label)] <- deg_sig$feature_id[is.na(row_label) | !nzchar(row_label)]
  rownames(mat) <- make.unique(row_label)

  anno <- data.frame(Group = group[colnames(mat)])
  rownames(anno) <- colnames(mat)

  save_pheatmap_figure(
    mat,
    "deg_heatmap",
    paths,
    cfg,
    scale = cfg$heatmap_scale %||% "row",
    show_rownames = TRUE,
    show_colnames = as_config_bool(cfg$show_colnames, FALSE),
    annotation_col = anno,
    main = "Differential Genes"
  )
}

run_deg_visualization <- function(cfg, paths) {
  deg_file <- file.path(paths$data_dir, "deg.rds")
  if (file.exists(deg_file)) {
    deg <- readRDS(deg_file)
  } else {
    deg <- read_csv_simple(file.path(paths$tables_dir, "deg_all.csv"))
  }

  deg <- add_change_column(deg, cfg)
  deg_filtered <- deg[deg$change != "stable", , drop = FALSE]
  deg_up <- deg[deg$change == "up", , drop = FALSE]
  deg_down <- deg[deg$change == "down", , drop = FALSE]

  write_csv(deg, file.path(paths$tables_dir, "deg_all.csv"))
  write_csv(deg_filtered, file.path(paths$tables_dir, "deg_filtered.csv"))
  write_csv(deg_up, file.path(paths$tables_dir, "deg_up.csv"))
  write_csv(deg_down, file.path(paths$tables_dir, "deg_down.csv"))
  save_rds(deg, file.path(paths$data_dir, "deg.rds"))

  write_text(
    c(
      paste0("logFC_cutoff: ", cfg$logFC_cutoff),
      paste0("p_cutoff: ", cfg$p_cutoff),
      paste0("p_value_type: ", cfg$p_value_type),
      paste0("up_count: ", nrow(deg_up)),
      paste0("down_count: ", nrow(deg_down)),
      paste0("stable_count: ", sum(deg$change == "stable"))
    ),
    file.path(paths$metadata_dir, "deg_filter_info.txt")
  )

  plot_volcano(deg, cfg, paths)
  plot_deg_heatmap(deg, cfg, paths)

  log_msg(paths, "差异基因筛选和可视化完成。")
  invisible(deg)
}
