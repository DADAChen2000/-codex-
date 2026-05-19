# =========================================================
# 05_probe_or_gene_annotation.R
#
# 这个脚本做什么：
#   为芯片探针或 RNA-seq 基因 ID 准备注释表。
#
# 输入：
#   data/eset.rds
#   data/expression_processed.rds
#   config.yaml 中的 annotation_method、annotation_package、
#   manual_annotation_file、gene_id_type、gtf_file 等参数。
#
# 输出：
#   data/annotation_ids.rds
#   metadata/annotation_info.txt
# =========================================================

source("R/01_utils.R")

read_data_type_used <- function(paths, cfg) {
  file <- file.path(paths$metadata_dir, "data_type_used.txt")
  if (file.exists(file)) {
    value <- sub("^data_type_used:\\s*", "", readLines(file, warn = FALSE)[1])
    return(trimws(value))
  }
  if (is_auto(cfg$data_type)) "microarray" else cfg$data_type
}

normalize_annotation_package_name <- function(pkg) {
  if (is_blank(pkg) || is_auto(pkg)) {
    return(pkg)
  }
  pkg <- trimws(as.character(pkg))
  if (grepl("\\.db$", pkg)) {
    return(pkg)
  }
  paste0(pkg, ".db")
}

get_annotation_prefix <- function(pkg_db) {
  if (is_blank(pkg_db) || is_auto(pkg_db)) {
    return(pkg_db)
  }
  sub("\\.db$", "", trimws(as.character(pkg_db)))
}

get_annotation_symbol_object_name <- function(pkg_db) {
  paste0(get_annotation_prefix(pkg_db), "SYMBOL")
}

annotation_package_details <- function(annotation_package_raw) {
  annotation_package_db <- normalize_annotation_package_name(annotation_package_raw)
  list(
    raw = as.character(annotation_package_raw),
    package = annotation_package_db,
    prefix = get_annotation_prefix(annotation_package_db),
    symbol_object = get_annotation_symbol_object_name(annotation_package_db)
  )
}

standardize_annotation_ids <- function(ids, feature_col, symbol_col) {
  if (!(feature_col %in% names(ids))) {
    friendly_stop(paste0("注释表中找不到列：", feature_col))
  }
  if (!(symbol_col %in% names(ids))) {
    friendly_stop(paste0("注释表中找不到列：", symbol_col))
  }
  out <- data.frame(
    feature_id = as.character(ids[[feature_col]]),
    symbol = as.character(ids[[symbol_col]]),
    stringsAsFactors = FALSE
  )
  out$symbol[out$symbol %in% c("", "---", "NA", "na", "null")] <- NA
  out <- out[!is.na(out$feature_id) & nzchar(out$feature_id), , drop = FALSE]
  out <- out[!is.na(out$symbol) & nzchar(out$symbol), , drop = FALSE]
  out <- unique(out)
  out[!duplicated(out$feature_id), , drop = FALSE]
}

get_annotation_db_object <- function(annotation_package_db) {
  suppressPackageStartupMessages(library(annotation_package_db, character.only = TRUE))
  db <- tryCatch(
    get(annotation_package_db, envir = asNamespace(annotation_package_db)),
    error = function(e) NULL
  )
  if (is.null(db)) {
    pkg_env <- paste0("package:", annotation_package_db)
    if (pkg_env %in% search()) {
      db <- tryCatch(get(annotation_package_db, envir = as.environment(pkg_env)), error = function(e) NULL)
    }
  }
  if (is.null(db)) {
    friendly_stop(
      paste0("已加载 ", annotation_package_db, "，但没有找到同名 AnnotationDb 对象。"),
      fields = c("annotation_package", "annotation_method")
    )
  }
  db
}

get_annotation_symbol_object <- function(symbol_object, annotation_package_db) {
  suppressPackageStartupMessages(library(annotation_package_db, character.only = TRUE))
  obj <- tryCatch(
    get(symbol_object, envir = asNamespace(annotation_package_db)),
    error = function(e) NULL
  )
  if (is.null(obj)) {
    pkg_env <- paste0("package:", annotation_package_db)
    if (pkg_env %in% search()) {
      obj <- tryCatch(get(symbol_object, envir = as.environment(pkg_env)), error = function(e) NULL)
    }
  }
  obj
}

add_annotation_meta <- function(ids, details, symbol_object_found,
                                selected_keytype = NA_character_,
                                keytype_overlap_rows = NA_integer_,
                                keytype_overlap_ratio = NA_real_,
                                keytype_candidates = NA_character_) {
  attr(ids, "annotation_meta") <- list(
    annotation_package_raw = details$raw,
    annotation_package_loaded = details$package,
    annotation_prefix = details$prefix,
    symbol_object = details$symbol_object,
    symbol_object_found = symbol_object_found,
    selected_keytype = selected_keytype,
    keytype_overlap_rows = keytype_overlap_rows,
    keytype_overlap_ratio = keytype_overlap_ratio,
    keytype_candidates = keytype_candidates
  )
  ids
}

safe_annotation_keys <- function(db, keytype) {
  key_values <- tryCatch(
    AnnotationDbi::keys(db, keytype = keytype),
    error = function(e) character(0)
  )
  unique(as.character(key_values))
}

rank_annotation_keytypes <- function(db, expression_feature_ids = NULL) {
  keytypes <- AnnotationDbi::keytypes(db)
  preferred <- c("PROBEID", "ID", "ACCNUM", "ENSEMBL", "SYMBOL", "ENTREZID")

  expression_feature_ids <- unique(as.character(expression_feature_ids %||% character(0)))
  expression_feature_ids <- expression_feature_ids[!is.na(expression_feature_ids) & nzchar(expression_feature_ids)]
  has_expression_ids <- length(expression_feature_ids) > 0

  scores <- lapply(keytypes, function(keytype) {
    key_values <- safe_annotation_keys(db, keytype)
    overlap_rows <- if (has_expression_ids) length(intersect(expression_feature_ids, key_values)) else NA_integer_
    data.frame(
      keytype = keytype,
      key_count = length(key_values),
      overlap_rows = overlap_rows,
      preferred_rank = match(keytype, preferred, nomatch = length(preferred) + 1),
      stringsAsFactors = FALSE
    )
  })
  scores <- do.call(rbind, scores)

  if (has_expression_ids) {
    scores <- scores[order(-scores$overlap_rows, scores$preferred_rank, scores$keytype), , drop = FALSE]
  } else {
    scores <- scores[order(scores$preferred_rank, scores$keytype), , drop = FALSE]
  }
  scores
}

choose_annotation_keytype <- function(db, expression_feature_ids = NULL) {
  scores <- rank_annotation_keytypes(db, expression_feature_ids)
  if (nrow(scores) == 0) {
    friendly_stop("注释包没有可用 keytype。", fields = c("annotation_package"))
  }

  expression_feature_ids <- unique(as.character(expression_feature_ids %||% character(0)))
  expression_feature_ids <- expression_feature_ids[!is.na(expression_feature_ids) & nzchar(expression_feature_ids)]
  if (length(expression_feature_ids) > 0 && max(scores$overlap_rows, na.rm = TRUE) == 0) {
    candidate_text <- paste0(scores$keytype, "=", scores$overlap_rows, collapse = "; ")
    friendly_stop(
      paste0(
        "注释包支持的所有 keytype 都无法与表达矩阵行名匹配。\n",
        "这通常说明 annotation_package 与 GPL 平台不匹配，或者表达矩阵行名已经不是芯片探针 ID。\n",
        "keytype overlap: ", candidate_text
      ),
      fields = c("annotation_method", "annotation_package", "manual_annotation_file")
    )
  }

  selected <- scores[1, , drop = FALSE]
  attr(selected, "keytype_candidates") <- paste0(scores$keytype, "=", scores$overlap_rows, collapse = "; ")
  selected
}

standardize_annotation_select_ids <- function(raw_ids, feature_col, symbol_col) {
  ids <- standardize_annotation_ids(raw_ids, feature_col, symbol_col)
  if ("ENTREZID" %in% names(raw_ids)) {
    entrez_map <- unique(data.frame(
      feature_id = as.character(raw_ids[[feature_col]]),
      ENTREZID = as.character(raw_ids[["ENTREZID"]]),
      stringsAsFactors = FALSE
    ))
    entrez_map <- entrez_map[!is.na(entrez_map$feature_id) & nzchar(entrez_map$feature_id), , drop = FALSE]
    ids <- merge(ids, entrez_map, by = "feature_id", all.x = TRUE, sort = FALSE)
  } else if (identical(feature_col, "ENTREZID")) {
    ids$ENTREZID <- ids$feature_id
  }
  unique(ids)
}

.extract_ids_from_bioc_package_legacy <- function(annotation_package_raw, expression_feature_ids = NULL) {
  details <- annotation_package_details(annotation_package_raw)
  install_bioc_package_if_missing(details$package)
  load_required_package("AnnotationDbi")

  symbol_map <- get_annotation_symbol_object(details$symbol_object, details$package)
  if (!is.null(symbol_map)) {
    raw_ids <- AnnotationDbi::toTable(symbol_map)
    ids <- standardize_annotation_ids(raw_ids, names(raw_ids)[1], names(raw_ids)[2])
    return(add_annotation_meta(ids, details, symbol_object_found = TRUE))
  }

  db <- get_annotation_db_object(details$package)
  keytypes <- AnnotationDbi::keytypes(db)
  columns <- AnnotationDbi::columns(db)

  keytype <- intersect(c("PROBEID", "ID", "ACCNUM"), keytypes)
  if (length(keytype) == 0) {
    keytype <- keytypes[[1]]
  } else {
    keytype <- keytype[[1]]
  }

  symbol_column <- intersect(c("SYMBOL", "GENENAME", "GENE_SYMBOL"), columns)
  if (length(symbol_column) == 0) {
    friendly_stop(
      paste0(details$package, " 中没有找到 SYMBOL 相关列，不能自动提取 gene symbol。"),
      fields = c("annotation_method", "manual_annotation_file")
    )
  }
  symbol_column <- symbol_column[[1]]

  keys <- AnnotationDbi::keys(db, keytype = keytype)
  raw_ids <- AnnotationDbi::select(db, keys = keys, columns = symbol_column, keytype = keytype)
  ids <- standardize_annotation_ids(raw_ids, keytype, symbol_column)
  add_annotation_meta(ids, details, symbol_object_found = FALSE)
}

# Current implementation: use expression row names to choose the best annotation keytype.
extract_ids_from_bioc_package <- function(annotation_package_raw, expression_feature_ids = NULL) {
  details <- annotation_package_details(annotation_package_raw)
  install_bioc_package_if_missing(details$package)
  load_required_package("AnnotationDbi")

  db <- get_annotation_db_object(details$package)
  columns <- AnnotationDbi::columns(db)
  symbol_map <- get_annotation_symbol_object(details$symbol_object, details$package)
  symbol_object_found <- !is.null(symbol_map)

  symbol_column <- intersect(c("SYMBOL", "GENENAME", "GENE_SYMBOL"), columns)
  if (length(symbol_column) > 0) {
    selected <- choose_annotation_keytype(db, expression_feature_ids)
    selected_keytype <- selected$keytype[[1]]
    symbol_column <- symbol_column[[1]]
    # 这里只生成稳定的 probe_id-symbol 表。
    # ENTREZID 可能一对多，过早合并会把差异分析结果膨胀；富集模块会再按 symbol 转换。
    select_columns <- symbol_column
    keys <- safe_annotation_keys(db, selected_keytype)

    expression_feature_ids <- unique(as.character(expression_feature_ids %||% character(0)))
    expression_feature_ids <- expression_feature_ids[!is.na(expression_feature_ids) & nzchar(expression_feature_ids)]
    if (length(expression_feature_ids) > 0) {
      keys <- intersect(expression_feature_ids, keys)
    }

    raw_ids <- AnnotationDbi::select(db, keys = keys, columns = select_columns, keytype = selected_keytype)
    ids <- standardize_annotation_select_ids(raw_ids, selected_keytype, symbol_column)
    return(add_annotation_meta(
      ids,
      details,
      symbol_object_found = symbol_object_found,
      selected_keytype = selected_keytype,
      keytype_overlap_rows = selected$overlap_rows[[1]],
      keytype_overlap_ratio = if (length(expression_feature_ids) > 0) selected$overlap_rows[[1]] / length(expression_feature_ids) else NA_real_,
      keytype_candidates = attr(selected, "keytype_candidates")
    ))
  }

  if (!is.null(symbol_map)) {
    raw_ids <- AnnotationDbi::toTable(symbol_map)
    ids <- standardize_annotation_ids(raw_ids, names(raw_ids)[1], names(raw_ids)[2])
    expression_feature_ids <- unique(as.character(expression_feature_ids %||% character(0)))
    expression_feature_ids <- expression_feature_ids[!is.na(expression_feature_ids) & nzchar(expression_feature_ids)]
    overlap_rows <- if (length(expression_feature_ids) > 0) length(intersect(ids$feature_id, expression_feature_ids)) else NA_integer_
    return(add_annotation_meta(
      ids,
      details,
      symbol_object_found = TRUE,
      selected_keytype = names(raw_ids)[1],
      keytype_overlap_rows = overlap_rows,
      keytype_overlap_ratio = if (length(expression_feature_ids) > 0) overlap_rows / length(expression_feature_ids) else NA_real_,
      keytype_candidates = paste0(names(raw_ids)[1], "=", overlap_rows)
    ))
  }

  friendly_stop(
    paste0(details$package, " 中没有找到 SYMBOL 相关列，也没有找到可用的 SYMBOL 映射对象。"),
    fields = c("annotation_method", "manual_annotation_file")
  )
}

extract_ids_from_gpl_table <- function(gpl_number, cfg, paths) {
  load_required_package("GEOquery")
  if (is_blank(gpl_number) || is_auto(gpl_number)) {
    friendly_stop("无法用 GPL 表格注释：gpl_number 为空或 auto。", fields = c("gpl_number"))
  }

  gpl <- tryCatch(
    GEOquery::getGEO(gpl_number, destdir = resolve_project_path(cfg$destdir %||% "data", paths$root)),
    error = function(e) {
      friendly_stop(
        paste0("下载 GPL 表格失败：", conditionMessage(e)),
        fields = c("annotation_method", "gpl_number", "manual_annotation_file")
      )
    }
  )
  tab <- GEOquery::Table(gpl)
  if (nrow(tab) == 0) {
    friendly_stop(
      "GPL 表格为空，无法自动提取注释。请提供 manual_annotation_file。",
      fields = c("annotation_method", "manual_annotation_file")
    )
  }

  names_lower <- tolower(names(tab))
  id_col <- names(tab)[which(names_lower %in% c("id", "id_ref", "probe_id", "probeid"))[1]]
  symbol_col <- names(tab)[grep("symbol|gene.symbol|gene symbol|ilmn_gene", names_lower)[1]]

  if (is.na(id_col) || is.na(symbol_col)) {
    friendly_stop(
      paste0(
        "已下载 GPL 表格，但无法可靠识别 probe ID 或 gene symbol 列。\n",
        "请手动整理 annotation 文件，至少包含 probe_id 和 symbol 两列。"
      ),
      fields = c("annotation_method", "manual_annotation_file", "probe_id_col", "symbol_col")
    )
  }

  standardize_annotation_ids(tab, id_col, symbol_col)
}

read_manual_annotation_file <- function(cfg, paths, default_feature_col = "probe_id") {
  file <- resolve_project_path(cfg$manual_annotation_file %||% "", paths$root)
  if (is_blank(file) || !file.exists(file)) {
    friendly_stop(
      "manual_annotation_file 为空或文件不存在。请提供一个包含 probe_id/symbol 的 CSV 文件。",
      fields = c("manual_annotation_file", "probe_id_col", "symbol_col")
    )
  }
  raw <- read_csv_simple(file)
  feature_col <- cfg$probe_id_col %||% default_feature_col
  symbol_col <- cfg$symbol_col %||% "symbol"
  standardize_annotation_ids(raw, feature_col, symbol_col)
}

make_microarray_ids <- function(eSet, exp, cfg, paths) {
  gpl_number <- tryCatch(Biobase::annotation(eSet), error = function(e) NA_character_)
  method <- cfg$annotation_method %||% "auto"

  if (identical(method, "none")) {
    ids <- data.frame(feature_id = rownames(exp), symbol = rownames(exp), stringsAsFactors = FALSE)
  } else if (identical(method, "manual_file")) {
    ids <- read_manual_annotation_file(cfg, paths, default_feature_col = cfg$probe_id_col %||% "probe_id")
  } else if (identical(method, "gpl_table")) {
    ids <- extract_ids_from_gpl_table(gpl_number, cfg, paths)
  } else {
    annotation_package <- if (is_auto(cfg$annotation_package)) {
      find_annotation_package(gpl_number)
    } else {
      as.character(cfg$annotation_package)
    }

    if (is.na(annotation_package) || is_blank(annotation_package)) {
      friendly_stop(
        paste0(
          "没有为平台 ", gpl_number, " 找到 Bioconductor 注释包。\n",
          "你可以尝试 annotation_method: 'gpl_table'，或提供 manual_annotation_file。"
        ),
        files = file.path(paths$metadata_dir, "platform_candidates.csv"),
        fields = c("annotation_method", "annotation_package", "manual_annotation_file", "probe_id_col", "symbol_col")
      )
    }
    ids <- extract_ids_from_bioc_package(annotation_package, expression_feature_ids = rownames(exp))
  }

  annotation_meta <- attr(ids, "annotation_meta")
  ids$probe_id <- ids$feature_id
  ids <- ids[, unique(c("probe_id", "symbol", "feature_id")), drop = FALSE]
  if (!is.null(annotation_meta)) {
    attr(ids, "annotation_meta") <- annotation_meta
  }
  ids
}

extract_ids_from_gtf <- function(gene_ids, cfg, paths) {
  load_required_package("rtracklayer")
  load_required_package("dplyr")

  gtf_file <- resolve_project_path(cfg$gtf_file %||% "", paths$root)
  if (is_blank(gtf_file) || !file.exists(gtf_file)) {
    friendly_stop(
      "gene_id_type 是 ENSEMBL 且需要使用 GTF，但 gtf_file 为空或不存在。",
      fields = c("gene_id_type", "gtf_file")
    )
  }

  gtf <- rtracklayer::import(gtf_file)
  gtf_df <- as.data.frame(gtf)
  gtf_df <- gtf_df[gtf_df$type == "gene", , drop = FALSE]
  if (!is_blank(cfg$gene_biotype_filter) && "gene_biotype" %in% names(gtf_df)) {
    gtf_df <- gtf_df[gtf_df$gene_biotype == cfg$gene_biotype_filter, , drop = FALSE]
  }
  needed <- c("gene_id", "gene_name")
  if (!all(needed %in% names(gtf_df))) {
    friendly_stop("GTF 中没有 gene_id/gene_name 字段，无法建立 ENSEMBL 到 SYMBOL 的关系。")
  }
  ids <- data.frame(
    feature_id = strip_ensembl_version(gene_ids),
    stringsAsFactors = FALSE
  )
  map <- unique(data.frame(
    feature_id = strip_ensembl_version(gtf_df$gene_id),
    symbol = as.character(gtf_df$gene_name),
    gene_biotype = if ("gene_biotype" %in% names(gtf_df)) as.character(gtf_df$gene_biotype) else NA_character_,
    stringsAsFactors = FALSE
  ))
  merge(ids, map, by = "feature_id", all.x = TRUE)
}

make_rnaseq_ids <- function(exp, cfg, paths) {
  gene_ids <- rownames(exp)
  gene_id_type <- if (is_auto(cfg$gene_id_type)) {
    guess_gene_id_type(gene_ids)
  } else {
    cfg$gene_id_type
  }

  if (identical(gene_id_type, "SYMBOL")) {
    ids <- data.frame(feature_id = gene_ids, symbol = gene_ids, stringsAsFactors = FALSE)
  } else if (identical(gene_id_type, "ENSEMBL")) {
    if (!is_blank(cfg$gtf_file)) {
      ids <- extract_ids_from_gtf(gene_ids, cfg, paths)
    } else {
      load_required_package("clusterProfiler")
      orgdb <- get_orgdb_object(cfg)
      mapped <- clusterProfiler::bitr(
        strip_ensembl_version(gene_ids),
        fromType = "ENSEMBL",
        toType = c("SYMBOL", "ENTREZID"),
        OrgDb = orgdb
      )
      ids <- data.frame(feature_id = strip_ensembl_version(gene_ids), stringsAsFactors = FALSE)
      ids <- merge(ids, mapped, by.x = "feature_id", by.y = "ENSEMBL", all.x = TRUE)
      names(ids)[names(ids) == "SYMBOL"] <- "symbol"
    }
  } else if (identical(gene_id_type, "ENTREZID")) {
    load_required_package("clusterProfiler")
    orgdb <- get_orgdb_object(cfg)
    mapped <- clusterProfiler::bitr(gene_ids, fromType = "ENTREZID", toType = "SYMBOL", OrgDb = orgdb)
    ids <- data.frame(feature_id = gene_ids, stringsAsFactors = FALSE)
    ids <- merge(ids, mapped, by.x = "feature_id", by.y = "ENTREZID", all.x = TRUE)
    names(ids)[names(ids) == "SYMBOL"] <- "symbol"
    ids$ENTREZID <- ids$feature_id
  } else {
    friendly_stop(
      paste0("gene_id_type 不支持：", gene_id_type),
      fields = c("gene_id_type")
    )
  }

  if (!("symbol" %in% names(ids))) {
    ids$symbol <- NA_character_
  }
  ids$gene_id <- ids$feature_id
  ids
}

check_annotation_overlap <- function(ids, exp, data_type, paths) {
  overlap <- intersect(ids$feature_id, rownames(exp))
  ratio <- length(overlap) / nrow(exp)
  annotation_meta <- attr(ids, "annotation_meta")
  meta_lines <- character(0)
  if (!is.null(annotation_meta)) {
    meta_lines <- c(
      paste0("annotation_package_raw: ", annotation_meta$annotation_package_raw),
      paste0("annotation_package_loaded: ", annotation_meta$annotation_package_loaded),
      paste0("annotation_prefix: ", annotation_meta$annotation_prefix),
      paste0("symbol_object: ", annotation_meta$symbol_object),
      paste0("symbol_object_found: ", annotation_meta$symbol_object_found),
      paste0("selected_keytype: ", annotation_meta$selected_keytype),
      paste0("keytype_overlap_rows: ", annotation_meta$keytype_overlap_rows),
      paste0("keytype_overlap_ratio: ", signif(annotation_meta$keytype_overlap_ratio, 4)),
      paste0("keytype_candidates: ", annotation_meta$keytype_candidates)
    )
  }
  write_text(
    c(
      paste0("data_type: ", data_type),
      meta_lines,
      paste0("annotation_rows: ", nrow(ids)),
      paste0("expression_rows: ", nrow(exp)),
      paste0("overlap_rows: ", length(overlap)),
      paste0("overlap_ratio: ", signif(ratio, 4)),
      "说明：overlap_rows 如果为 0，通常是注释文件和平台不匹配。"
    ),
    file.path(paths$metadata_dir, "annotation_info.txt")
  )

  if (length(overlap) == 0) {
    friendly_stop(
      paste0(
        "注释表与表达矩阵没有任何 ID 能匹配。\n",
        "很可能是芯片平台注释包/GPL 表格/manual_annotation_file 与当前 GPL 平台不匹配。"
      ),
      files = c(
        file.path(paths$metadata_dir, "platform_info.txt"),
        file.path(paths$metadata_dir, "annotation_info.txt")
      ),
      fields = c("annotation_method", "annotation_package", "manual_annotation_file", "probe_id_col", "symbol_col")
    )
  }
}

run_probe_or_gene_annotation <- function(cfg, paths) {
  load_required_package("Biobase")
  stop_if_sra_only(cfg)

  eSet <- read_rds_or_stop(file.path(paths$data_dir, "eset.rds"))
  exp <- read_rds_or_stop(file.path(paths$data_dir, "expression_processed.rds"))
  data_type <- read_data_type_used(paths, cfg)

  if (identical(data_type, "microarray")) {
    ids <- make_microarray_ids(eSet, exp, cfg, paths)
  } else if (identical(data_type, "rnaseq_counts")) {
    ids <- make_rnaseq_ids(exp, cfg, paths)
  } else {
    friendly_stop(paste0("暂不支持的数据类型：", data_type), fields = c("data_type"))
  }

  annotation_meta <- attr(ids, "annotation_meta")
  ids$feature_id <- as.character(ids$feature_id)
  ids$symbol <- as.character(ids$symbol)
  ids$symbol[ids$symbol %in% c("", "NA", "na", "---")] <- NA_character_
  ids <- ids[!is.na(ids$feature_id) & nzchar(ids$feature_id), , drop = FALSE]
  ids <- unique(ids)
  if (!is.null(annotation_meta)) {
    attr(ids, "annotation_meta") <- annotation_meta
  }

  if (nrow(ids) == 0) {
    friendly_stop(
      "注释结果为 0 行，不能继续。",
      fields = c("annotation_method", "manual_annotation_file", "gene_id_type", "gtf_file")
    )
  }

  check_annotation_overlap(ids, exp, data_type, paths)
  save_rds(ids, file.path(paths$data_dir, "annotation_ids.rds"))
  write_csv(utils::head(ids, 50), file.path(paths$metadata_dir, "annotation_ids_preview.csv"))
  log_msg(paths, "注释表已保存：", file.path(paths$data_dir, "annotation_ids.rds"))

  invisible(ids)
}
