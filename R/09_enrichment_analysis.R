# =========================================================
# 09_enrichment_analysis.R
#
# 这个脚本做什么：
#   对差异基因做 GO 和 KEGG 富集分析。
#
# 输入：
#   data/deg.rds 或 tables/deg_all.csv
#   config.yaml 中的 orgdb_package、kegg_organism、GO/KEGG 参数。
#
# 输出：
#   tables/go_result.csv
#   tables/kegg_result.csv
#   figures/go_barplot.png
#   figures/go_dotplot.png
#   figures/kegg_barplot.png
#   figures/kegg_dotplot.png
# =========================================================

source("R/01_utils.R")
source("R/08_deg_visualization.R")

prepare_deg_with_entrez <- function(deg, cfg, paths) {
  load_required_package("clusterProfiler")
  load_required_package("AnnotationDbi")
  orgdb <- get_orgdb_object(cfg)

  if (!("change" %in% names(deg))) {
    deg <- add_change_column(deg, cfg)
  }

  if ("ENTREZID" %in% names(deg) && sum(!is.na(deg$ENTREZID) & nzchar(as.character(deg$ENTREZID))) > 0) {
    deg$ENTREZID <- as.character(deg$ENTREZID)
    return(deg)
  }

  symbol_col <- if ("symbol" %in% names(deg)) "symbol" else if ("SYMBOL" %in% names(deg)) "SYMBOL" else NA_character_
  if (is.na(symbol_col)) {
    friendly_stop(
      "deg 中没有 ENTREZID，也没有 symbol/SYMBOL，无法进行富集分析。",
      fields = c("annotation_method", "manual_annotation_file", "gene_id_type", "orgdb_package")
    )
  }

  symbols <- unique(as.character(deg[[symbol_col]]))
  symbols <- symbols[!is.na(symbols) & nzchar(symbols)]
  if (length(symbols) == 0) {
    friendly_stop(
      "symbol 列为空，无法转换 ENTREZID。",
      fields = c("annotation_method", "manual_annotation_file", "orgdb_package")
    )
  }

  mapped <- tryCatch(
    clusterProfiler::bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = orgdb),
    error = function(e) {
      friendly_stop(
        paste0("SYMBOL 到 ENTREZID 转换失败：", conditionMessage(e)),
        fields = c("species", "orgdb_package")
      )
    }
  )

  deg <- merge(deg, mapped, by.x = symbol_col, by.y = "SYMBOL", all.x = TRUE, sort = FALSE)
  save_rds(deg, file.path(paths$data_dir, "deg.rds"))
  write_csv(deg, file.path(paths$tables_dir, "deg_all.csv"))
  deg
}

get_significant_entrez <- function(deg) {
  genes <- unique(as.character(deg$ENTREZID[deg$change != "stable"]))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  genes
}

save_enrichment_plots <- function(enrich_obj, prefix, paths, cfg) {
  load_required_package("enrichplot")
  result_df <- as.data.frame(enrich_obj)
  if (nrow(result_df) == 0) {
    write_text(
      paste0(prefix, " 没有显著结果，未绘制 barplot/dotplot。"),
      file.path(paths$metadata_dir, paste0(prefix, "_enrichment_note.txt"))
    )
    return(invisible(NULL))
  }

  p_bar <- tryCatch(
    barplot(enrich_obj, showCategory = 20),
    error = function(e) NULL
  )
  if (!is.null(p_bar)) {
    save_ggplot_figure(p_bar, paste0(prefix, "_barplot"), paths, cfg)
  }

  p_dot <- tryCatch(
    dotplot(enrich_obj, showCategory = 20),
    error = function(e) NULL
  )
  if (!is.null(p_dot)) {
    save_ggplot_figure(p_dot, paste0(prefix, "_dotplot"), paths, cfg)
  }
}

run_go_enrichment <- function(genes, cfg, paths, orgdb) {
  load_required_package("clusterProfiler")
  if (!as_config_bool(cfg$run_go, TRUE)) {
    write_empty_result(file.path(paths$tables_dir, "go_result.csv"), "run_go = false，未运行 GO 富集。")
    return(NULL)
  }
  if (length(genes) < 5) {
    write_empty_result(
      file.path(paths$tables_dir, "go_result.csv"),
      "差异基因 ENTREZID 少于 5 个，GO 富集通常不稳定，因此跳过。"
    )
    return(NULL)
  }

  ego <- tryCatch(
    clusterProfiler::enrichGO(
      gene = genes,
      OrgDb = orgdb,
      keyType = "ENTREZID",
      ont = cfg$go_ontology %||% "ALL",
      pvalueCutoff = as.numeric(cfg$enrich_pvalue_cutoff %||% 0.05),
      qvalueCutoff = as.numeric(cfg$enrich_qvalue_cutoff %||% 0.2),
      readable = as_config_bool(cfg$readable, TRUE)
    ),
    error = function(e) {
      write_empty_result(
        file.path(paths$tables_dir, "go_result.csv"),
        paste0("GO 富集失败：", conditionMessage(e))
      )
      NULL
    }
  )

  if (is.null(ego)) {
    return(NULL)
  }
  go_df <- as.data.frame(ego)
  if (nrow(go_df) == 0) {
    write_empty_result(
      file.path(paths$tables_dir, "go_result.csv"),
      "GO 没有显著结果。可能原因：差异基因太少、阈值太严格、ID 转换失败、物种设置错误或数据本身没有显著富集。"
    )
  } else {
    write_csv(go_df, file.path(paths$tables_dir, "go_result.csv"))
    save_enrichment_plots(ego, "go", paths, cfg)
  }
  ego
}

run_kegg_enrichment <- function(genes, cfg, paths, orgdb) {
  load_required_package("clusterProfiler")
  if (!as_config_bool(cfg$run_kegg, TRUE)) {
    write_empty_result(file.path(paths$tables_dir, "kegg_result.csv"), "run_kegg = false，未运行 KEGG 富集。")
    return(NULL)
  }
  if (length(genes) < 5) {
    write_empty_result(
      file.path(paths$tables_dir, "kegg_result.csv"),
      "差异基因 ENTREZID 少于 5 个，KEGG 富集通常不稳定，因此跳过。"
    )
    return(NULL)
  }

  ekk <- tryCatch(
    clusterProfiler::enrichKEGG(
      gene = genes,
      organism = cfg$kegg_organism %||% "hsa",
      pvalueCutoff = as.numeric(cfg$enrich_pvalue_cutoff %||% 0.05),
      qvalueCutoff = as.numeric(cfg$enrich_qvalue_cutoff %||% 0.2)
    ),
    error = function(e) {
      write_empty_result(
        file.path(paths$tables_dir, "kegg_result.csv"),
        paste0("KEGG 富集失败：", conditionMessage(e))
      )
      NULL
    }
  )
  if (is.null(ekk)) {
    return(NULL)
  }

  if (as_config_bool(cfg$readable, TRUE) && nrow(as.data.frame(ekk)) > 0) {
    ekk <- tryCatch(clusterProfiler::setReadable(ekk, OrgDb = orgdb, keyType = "ENTREZID"), error = function(e) ekk)
  }

  kegg_df <- as.data.frame(ekk)
  if (nrow(kegg_df) == 0) {
    write_empty_result(
      file.path(paths$tables_dir, "kegg_result.csv"),
      "KEGG 没有显著结果。可能原因：差异基因太少、阈值太严格、ID 转换失败、物种设置错误或数据本身没有显著富集。"
    )
  } else {
    write_csv(kegg_df, file.path(paths$tables_dir, "kegg_result.csv"))
    save_enrichment_plots(ekk, "kegg", paths, cfg)
  }
  ekk
}

run_enrichment_analysis <- function(cfg, paths) {
  deg_file <- file.path(paths$data_dir, "deg.rds")
  if (file.exists(deg_file)) {
    deg <- readRDS(deg_file)
  } else {
    deg <- read_csv_simple(file.path(paths$tables_dir, "deg_all.csv"))
  }

  orgdb <- get_orgdb_object(cfg)
  deg <- prepare_deg_with_entrez(deg, cfg, paths)
  genes <- get_significant_entrez(deg)

  write_text(
    c(
      paste0("significant_entrez_count: ", length(genes)),
      paste0("orgdb_package: ", cfg$orgdb_package),
      paste0("kegg_organism: ", cfg$kegg_organism),
      paste0("go_ontology: ", cfg$go_ontology),
      "说明：富集分析使用 change != stable 的差异基因。"
    ),
    file.path(paths$metadata_dir, "enrichment_input_info.txt")
  )

  if (length(genes) == 0) {
    msg <- "没有可用的差异基因 ENTREZID，跳过 GO/KEGG。可能原因：差异基因太少、阈值太严格或 ID 转换失败。"
    write_empty_result(file.path(paths$tables_dir, "go_result.csv"), msg)
    write_empty_result(file.path(paths$tables_dir, "kegg_result.csv"), msg)
    log_msg(paths, msg, level = "WARN")
    return(invisible(NULL))
  }

  ego <- run_go_enrichment(genes, cfg, paths, orgdb)
  ekk <- run_kegg_enrichment(genes, cfg, paths, orgdb)

  save_rds(list(go = ego, kegg = ekk), file.path(paths$data_dir, "enrichment_results.rds"))
  log_msg(paths, "富集分析完成。")
  invisible(list(go = ego, kegg = ekk))
}
