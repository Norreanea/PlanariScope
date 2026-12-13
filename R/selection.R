select_clusters_for_refinement <- function(annotation_table,
                                           cluster_sizes = NULL,
                                           cluster_col = "cluster",
                                           agreement_col = "agreement",
                                           margin_col = "score_margin",
                                           consensus_col = "final_consensus",
                                           min_agreement = 0.60,
                                           min_score_margin = 0.05,
                                           max_cluster_cells = NULL,
                                           min_cluster_cells = 30L,
                                           marker_coverage_col = "marker_coverage",
                                           min_marker_coverage = 0.34) {
  tab <- as.data.frame(annotation_table, stringsAsFactors = FALSE)
  if (!cluster_col %in% names(tab)) {
    stop("annotation_table lacks cluster column: ", cluster_col, call. = FALSE)
  }
  tab$cluster <- canonicalize_cluster(tab[[cluster_col]])
  tab$n_cells <- lookup_cluster_sizes(tab$cluster, cluster_sizes)

  reasons <- vector("list", nrow(tab))
  for (i in seq_len(nrow(tab))) {
    r <- character()
    if (agreement_col %in% names(tab)) {
      val <- suppressWarnings(as.numeric(tab[[agreement_col]][[i]]))
      if (!is.na(val) && val < min_agreement) {
        r <- c(r, "low_agreement")
      }
    }
    if (margin_col %in% names(tab)) {
      val <- suppressWarnings(as.numeric(tab[[margin_col]][[i]]))
      if (!is.na(val) && val < min_score_margin) {
        r <- c(r, "low_score_margin")
      }
    }
    if (consensus_col %in% names(tab)) {
      lab <- as.character(tab[[consensus_col]][[i]])
      if (is.na(lab) || lab == "" || lab == "Unknown") {
        r <- c(r, "unknown_consensus")
      }
    }
    if (!is.null(max_cluster_cells) && is.finite(tab$n_cells[[i]]) && tab$n_cells[[i]] > max_cluster_cells) {
      r <- c(r, "large_cluster")
    }
    if (is.finite(tab$n_cells[[i]]) && tab$n_cells[[i]] < min_cluster_cells) {
      r <- setdiff(r, "large_cluster")
      r <- c(r, "too_small_to_refine")
    }
    if (marker_coverage_col %in% names(tab)) {
      cov <- suppressWarnings(as.numeric(tab[[marker_coverage_col]][[i]]))
      if (!is.na(cov) && cov < min_marker_coverage) {
        r <- c(r, "low_marker_coverage")
      }
    }
    reasons[[i]] <- unique(r)
  }

  tab$refinement_reason <- vapply(reasons, collapse_reason, character(1))
  tab$needs_refinement <- nzchar(tab$refinement_reason) & !grepl("too_small_to_refine", tab$refinement_reason, fixed = TRUE)
  tab <- tab[order(!tab$needs_refinement, tab$cluster), , drop = FALSE]
  rownames(tab) <- NULL
  tab
}

lookup_cluster_sizes <- function(clusters, cluster_sizes) {
  if (is.null(cluster_sizes)) {
    return(rep(NA_real_, length(clusters)))
  }
  if (is.table(cluster_sizes) || is.atomic(cluster_sizes)) {
    vals <- as.numeric(cluster_sizes)
    names(vals) <- canonicalize_cluster(names(cluster_sizes))
    return(as.numeric(vals[match(clusters, names(vals))]))
  }
  sizes <- as.data.frame(cluster_sizes, stringsAsFactors = FALSE)
  cluster_name <- intersect(c("cluster", "group", "cell_type", "id"), names(sizes))
  n_name <- intersect(c("n_cells", "n", "size", "count"), names(sizes))
  if (!length(cluster_name) || !length(n_name)) {
    stop("cluster_sizes must be a named vector/table or a data.frame with cluster and n_cells columns.", call. = FALSE)
  }
  keys <- canonicalize_cluster(sizes[[cluster_name[[1]]]])
  vals <- suppressWarnings(as.numeric(sizes[[n_name[[1]]]]))
  vals[match(clusters, keys)]
}
