compute_avg_and_pct <- function(obj,
                                genes,
                                group_col,
                                assay = NULL,
                                layer = "data") {
  require_pkg("Seurat")
  assert_seurat(obj)
  assay <- assay %||% Seurat::DefaultAssay(obj)
  if (!group_col %in% colnames(obj@meta.data)) {
    stop("group_col not found in meta.data: ", group_col, call. = FALSE)
  }
  mat <- get_assay_data_compat(obj, assay = assay, layer = layer)
  mat <- as_dgCMatrix(mat)
  genes_use <- intersect(unique(as.character(genes)), rownames(mat))
  if (!length(genes_use)) {
    stop("None of the provided genes are present in the assay.", call. = FALSE)
  }
  groups <- canonicalize_cluster(obj@meta.data[[group_col]])
  keep <- !is.na(groups) & groups != ""
  groups <- groups[keep]
  mat <- mat[genes_use, keep, drop = FALSE]
  avg_mat <- compute_average_by_group(mat, groups)

  pct_rows <- lapply(split(seq_along(groups), groups), function(ii) {
    Matrix::rowMeans(mat[, ii, drop = FALSE] > 0)
  })
  pct_mat <- do.call(cbind, pct_rows)
  rownames(pct_mat) <- rownames(mat)
  pct_mat <- pct_mat[, colnames(avg_mat), drop = FALSE]

  list(
    genes_use = genes_use,
    group_levels = colnames(avg_mat),
    avg_mat = avg_mat,
    pct_mat = pct_mat
  )
}

rank_top_groups_per_gene <- function(avg_mat, pct_mat) {
  stopifnot(all(dim(avg_mat) == dim(pct_mat)))
  rows <- lapply(rownames(avg_mat), function(gene) {
    v <- avg_mat[gene, ]
    ord <- order(v, decreasing = TRUE, na.last = TRUE)
    top1 <- names(v)[ord[[1]]]
    top2 <- if (length(ord) >= 2) names(v)[ord[[2]]] else NA_character_
    data.frame(
      gene = gene,
      top1_pop = top1,
      top1_avg = unname(v[ord[[1]]]),
      top1_pct = unname(pct_mat[gene, top1]),
      top2_pop = top2,
      top2_avg = if (!is.na(top2)) unname(v[ord[[2]]]) else NA_real_,
      top2_pct = if (!is.na(top2)) unname(pct_mat[gene, top2]) else NA_real_,
      delta12 = if (!is.na(top2)) unname(v[ord[[1]]] - v[ord[[2]]]) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out[order(-out$delta12, -out$top1_avg), , drop = FALSE]
}

build_marker_stats_table <- function(obj,
                                     marker_ref = NULL,
                                     markers_xlsx = NULL,
                                     marker_set = "planaria_smesg",
                                     organism = NULL,
                                     group_col = "cluster_key_final",
                                     assay = NULL,
                                     layer = "data") {
  require_pkg("Seurat")
  assert_seurat(obj)
  if (is.null(marker_ref)) {
    marker_ref <- load_marker_reference(path = markers_xlsx, marker_set = marker_set, organism = organism)
  } else {
    marker_ref <- standardize_marker_reference(marker_ref, organism = organism)
  }
  assay <- assay %||% Seurat::DefaultAssay(obj)
  stats <- compute_avg_and_pct(obj, unique(marker_ref$gene), group_col = group_col, assay = assay, layer = layer)
  avg <- as.matrix(stats$avg_mat)
  pct <- as.matrix(stats$pct_mat) * 100
  groups <- colnames(avg)

  n_cells <- table(canonicalize_cluster(obj@meta.data[[group_col]]))
  rows <- vector("list", length(groups) * nrow(marker_ref))
  ix <- 1L
  for (grp in groups) {
    for (i in seq_len(nrow(marker_ref))) {
      gene <- marker_ref$gene[[i]]
      if (!gene %in% rownames(avg)) {
        next
      }
      rows[[ix]] <- data.frame(
        cluster = grp,
        gene = gene,
        mean_expr = avg[gene, grp],
        pct_expr = pct[gene, grp],
        n_cells = as.integer(if (grp %in% names(n_cells)) n_cells[[grp]] else NA_integer_),
        cell_type = marker_ref$cell_type[[i]],
        parent_cell_type = marker_ref$parent_cell_type[[i]],
        gene_symbol = marker_ref$gene_symbol[[i]],
        source = marker_ref$source[[i]],
        stringsAsFactors = FALSE
      )
      ix <- ix + 1L
    }
  }
  out <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
  if (is.null(out)) {
    return(data.frame())
  }
  out <- out[order(out$cluster, -out$pct_expr, -out$mean_expr), , drop = FALSE]
  rownames(out) <- NULL
  out
}

build_cluster_marker_summary <- function(stats_tbl,
                                         group_col = "cluster",
                                         pct_threshold = 20,
                                         top_n = 40L) {
  stats_tbl <- as.data.frame(stats_tbl, stringsAsFactors = FALSE)
  required <- c(group_col, "gene", "pct_expr", "mean_expr", "n_cells")
  missing <- setdiff(required, names(stats_tbl))
  if (length(missing)) {
    stop("stats_tbl missing required columns: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  symbol_col <- if ("gene_symbol" %in% names(stats_tbl)) "gene_symbol" else "gene"
  blank <- is.na(stats_tbl[[symbol_col]]) | stats_tbl[[symbol_col]] == ""
  stats_tbl[[symbol_col]] <- as.character(stats_tbl[[symbol_col]])
  stats_tbl[[symbol_col]][blank] <- as.character(stats_tbl$gene[blank])
  x <- stats_tbl[is.finite(stats_tbl$pct_expr) & stats_tbl$pct_expr >= pct_threshold, , drop = FALSE]
  if (!nrow(x)) {
    return(data.frame())
  }
  split_x <- split(x, x[[group_col]])
  rows <- lapply(names(split_x), function(cl) {
    df <- split_x[[cl]]
    df <- df[order(-df$pct_expr, -df$mean_expr, df[[symbol_col]]), , drop = FALSE]
    n_passing <- length(unique(df$gene))
    df <- utils::head(df, top_n)
    labels <- paste0(df[[symbol_col]], " [", df$gene, "] (", sprintf("%.1f%%", df$pct_expr), ")")
    data.frame(
      cluster = cl,
      n_cells = df$n_cells[[1]],
      n_markers_passing = n_passing,
      markers_common = paste(labels, collapse = "; "),
      markers_gene_ids = paste(sort(unique(df$gene)), collapse = "; "),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out[order(-out$n_markers_passing, out$cluster), , drop = FALSE]
}

mode_and_purity_by_cluster <- function(obj, cluster_col, anno_col) {
  assert_seurat(obj)
  if (!all(c(cluster_col, anno_col) %in% colnames(obj@meta.data))) {
    stop("cluster_col and anno_col must exist in meta.data.", call. = FALSE)
  }
  md <- obj@meta.data[, c(cluster_col, anno_col), drop = FALSE]
  md <- md[!is.na(md[[cluster_col]]) & !is.na(md[[anno_col]]), , drop = FALSE]
  split_md <- split(md, md[[cluster_col]])
  rows <- lapply(names(split_md), function(cl) {
    tab <- sort(table(split_md[[cl]][[anno_col]]), decreasing = TRUE)
    data.frame(
      cluster = canonicalize_cluster(cl),
      anno_mode = names(tab)[[1]],
      anno_purity = round(100 * as.numeric(tab[[1]]) / sum(tab), 1),
      n_cells_meta = sum(tab),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

apply_curated_cluster_annotation <- function(obj,
                                             curated_xlsx,
                                             cluster_col = "cluster_key_final",
                                             out_col = "final_population",
                                             fallback = "Unknown") {
  require_pkg("openxlsx")
  assert_seurat(obj)
  if (!file.exists(curated_xlsx)) {
    stop("curated_xlsx does not exist: ", curated_xlsx, call. = FALSE)
  }
  cur <- openxlsx::read.xlsx(curated_xlsx)
  if (ncol(cur) < 2) {
    stop("Curated XLSX must have at least two columns: cluster and final population.", call. = FALSE)
  }
  names(cur)[1:2] <- c("cluster", "final_population")
  cur$cluster <- canonicalize_cluster(cur$cluster)
  cur <- cur[!duplicated(cur$cluster) & !is.na(cur$cluster), c("cluster", "final_population"), drop = FALSE]
  map <- stats::setNames(as.character(cur$final_population), cur$cluster)
  labels <- named_vector_lookup(canonicalize_cluster(obj@meta.data[[cluster_col]]), map)
  labels[is.na(labels) | labels == ""] <- fallback
  obj[[out_col]] <- factor(labels, levels = unique(c(as.character(cur$final_population), fallback)))
  obj
}

run_marker_review <- function(obj,
                              marker_ref = NULL,
                              markers_xlsx = NULL,
                              marker_set = "planaria_smesg",
                              organism = NULL,
                              group_col = "cluster_key_final",
                              assay = NULL,
                              layer = "data",
                              output_stats_xlsx,
                              output_summary_xlsx,
                              curated_xlsx = NULL,
                              existing_anno_col = NULL,
                              final_population_col = "final_population") {
  require_pkg("openxlsx")
  stats_tbl <- build_marker_stats_table(
    obj = obj,
    marker_ref = marker_ref,
    markers_xlsx = markers_xlsx,
    marker_set = marker_set,
    organism = organism,
    group_col = group_col,
    assay = assay,
    layer = layer
  )
  summary <- build_cluster_marker_summary(stats_tbl, group_col = "cluster", pct_threshold = 20)
  if (!is.null(existing_anno_col) && existing_anno_col %in% colnames(obj@meta.data)) {
    old <- mode_and_purity_by_cluster(obj, cluster_col = group_col, anno_col = existing_anno_col)
    summary <- merge(summary, old, by = "cluster", all.x = TRUE, sort = FALSE)
  }
  dir.create(dirname(output_stats_xlsx), recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(output_summary_xlsx), recursive = TRUE, showWarnings = FALSE)
  openxlsx::write.xlsx(stats_tbl, file = output_stats_xlsx, overwrite = TRUE)
  openxlsx::write.xlsx(summary, file = output_summary_xlsx, overwrite = TRUE)
  if (!is.null(curated_xlsx) && file.exists(curated_xlsx)) {
    obj <- apply_curated_cluster_annotation(
      obj,
      curated_xlsx = curated_xlsx,
      cluster_col = group_col,
      out_col = final_population_col
    )
  }
  list(obj = obj, stats = stats_tbl, summary = summary)
}
