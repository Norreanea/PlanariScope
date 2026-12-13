compute_average_by_group <- function(mat, groups) {
  groups <- droplevels(factor(canonicalize_cluster(groups)))
  if (!inherits(mat, "dgCMatrix")) {
    mat <- as_dgCMatrix(mat)
  }
  if (length(groups) != ncol(mat) || anyNA(groups) || any(!nzchar(as.character(groups)))) {
    stop("Every cell needs a nonempty cluster label.", call. = FALSE)
  }
  design <- Matrix::sparseMatrix(i = seq_along(groups), j = as.integer(groups),
                                 x = 1, dims = c(length(groups), nlevels(groups)))
  sums <- mat %*% design
  n_per <- Matrix::colSums(design)
  avg <- sums %*% Matrix::Diagonal(x = as.numeric(1 / n_per))
  colnames(avg) <- levels(groups)
  avg
}

compute_cluster_degs <- function(obj,
                                 group_col,
                                 assay = NULL,
                                 layer = "data",
                                 features = NULL,
                                 min_pct = 0.20,
                                 logfc_threshold = 0.25,
                                 p_adj_cutoff = 0.05,
                                 only_pos = TRUE,
                                 max_cells_per_ident = 2000L,
                                 seed = 42L) {
  require_pkg("Seurat")
  assert_seurat(obj)
  assay <- assay %||% Seurat::DefaultAssay(obj)
  if (!group_col %in% colnames(obj@meta.data)) {
    stop("group_col not found in meta.data: ", group_col, call. = FALSE)
  }

  old_ident <- Seurat::Idents(obj)
  on.exit(try(Seurat::Idents(obj) <- old_ident, silent = TRUE), add = TRUE)
  Seurat::DefaultAssay(obj) <- assay
  Seurat::Idents(obj) <- factor(canonicalize_cluster(obj@meta.data[[group_col]]))
  clusters <- levels(Seurat::Idents(obj))
  layer_arg <- pick_findmarkers_layer_arg()

  pieces <- lapply(clusters, function(cl) {
    args <- list(
      object = obj,
      ident.1 = cl,
      only.pos = only_pos,
      min.pct = min_pct,
      logfc.threshold = logfc_threshold,
      test.use = "wilcox",
      verbose = FALSE,
      random.seed = seed
    )
    if (!is.null(features)) {
      args$features <- features
    }
    if (!is.null(max_cells_per_ident)) {
      args$max.cells.per.ident <- max_cells_per_ident
    }
    args[[layer_arg]] <- layer

    fm <- tryCatch(do.call(Seurat::FindMarkers, args), error = function(e) {
      warning("Differential expression failed for ", cl, ": ", conditionMessage(e), call. = FALSE)
      NULL
    })
    if (is.null(fm) || !nrow(fm)) {
      return(NULL)
    }
    pick <- function(candidates, default) {
      for (nm in candidates) {
        if (nm %in% names(fm)) {
          return(fm[[nm]])
        }
      }
      rep(default, nrow(fm))
    }
    data.frame(
      cluster = canonicalize_cluster(cl),
      gene = rownames(fm),
      avg_log2FC = suppressWarnings(as.numeric(pick(c("avg_log2FC", "avg_logFC", "log2FC"), NA_real_))),
      p_val_adj = suppressWarnings(as.numeric(pick(c("p_val_adj", "p_val.adj", "p_val"), 1))),
      stringsAsFactors = FALSE
    )
  })
  degs <- do.call(rbind, pieces[!vapply(pieces, is.null, logical(1))])
  if (is.null(degs)) {
    return(data.frame(cluster = character(), gene = character(), avg_log2FC = numeric(), p_val_adj = numeric()))
  }
  degs <- degs[is.finite(degs$avg_log2FC) & is.finite(degs$p_val_adj), , drop = FALSE]
  degs <- degs[degs$p_val_adj <= p_adj_cutoff & degs$avg_log2FC > 0, , drop = FALSE]
  rownames(degs) <- NULL
  degs
}

score_avg_expression <- function(obj,
                                 marker_ref,
                                 group_col,
                                 assay = NULL,
                                 layer = "data",
                                 min_markers = 1L) {
  require_pkg("Seurat")
  assert_seurat(obj)
  validate_marker_reference(marker_ref)
  assay <- assay %||% Seurat::DefaultAssay(obj)
  if (!group_col %in% colnames(obj@meta.data)) {
    stop("group_col not found in meta.data: ", group_col, call. = FALSE)
  }
  mat <- get_assay_data_compat(obj, assay = assay, layer = layer)
  mat <- as_dgCMatrix(mat)
  genes <- intersect(unique(marker_ref$gene), rownames(mat))
  if (!length(genes)) {
    return(empty_score_table("avg_exp"))
  }
  groups <- canonicalize_cluster(obj@meta.data[[group_col]])
  avg <- compute_average_by_group(mat[genes, , drop = FALSE], groups)
  avg_m <- as.matrix(avg)
  if (ncol(avg_m) < 2L) {
    stop("Average-expression scoring requires at least two clusters.", call. = FALSE)
  }
  z <- t(scale(t(avg_m)))
  z[!is.finite(z)] <- 0

  ref <- as.data.frame(marker_ref[marker_ref$gene %in% genes, ], stringsAsFactors = FALSE)
  split_ref <- split(ref, ref$cell_type)
  rows <- list()
  ix <- 1L
  for (cl in colnames(z)) {
    for (ct in names(split_ref)) {
      r <- split_ref[[ct]]
      r <- r[r$gene %in% rownames(z), , drop = FALSE]
      if (nrow(r) < min_markers) {
        next
      }
      sign <- ifelse(r$marker_direction == "negative", -1, 1)
      score <- stats::weighted.mean(z[r$gene, cl] * sign, w = r$weight, na.rm = TRUE)
      rows[[ix]] <- data.frame(
        cluster = cl,
        cell_type = ct,
        method = "avg_exp",
        score = score,
        p_value = NA_real_,
        n_markers = length(unique(r$gene)),
        n_overlap = length(unique(r$gene)),
        stringsAsFactors = FALSE
      )
      ix <- ix + 1L
    }
  }
  bind_score_rows(rows, "avg_exp")
}

score_marker_overlap <- function(degs,
                                 marker_ref,
                                 bg_genes,
                                 method_name = "hypergeom") {
  validate_marker_reference(marker_ref)
  degs <- as.data.frame(degs, stringsAsFactors = FALSE)
  if (!nrow(degs) || !all(c("cluster", "gene") %in% names(degs))) {
    return(empty_score_table(method_name))
  }
  bg_genes <- unique(as.character(bg_genes))
  ref <- marker_ref[marker_ref$marker_direction == "positive", , drop = FALSE]
  ref <- ref[ref$gene %in% bg_genes, , drop = FALSE]
  if (!nrow(ref)) {
    return(empty_score_table(method_name))
  }

  clusters <- unique(canonicalize_cluster(degs$cluster))
  cell_types <- unique(ref$cell_type)
  rows <- list()
  ix <- 1L
  for (cl in clusters) {
    cl_genes <- unique(degs$gene[canonicalize_cluster(degs$cluster) == cl])
    cl_genes <- intersect(cl_genes, bg_genes)
    if (!length(cl_genes)) {
      next
    }
    pvals <- numeric(length(cell_types))
    overlaps <- integer(length(cell_types))
    marker_counts <- integer(length(cell_types))
    for (i in seq_along(cell_types)) {
      ct <- cell_types[[i]]
      ct_genes <- unique(ref$gene[ref$cell_type == ct])
      overlap <- length(intersect(cl_genes, ct_genes))
      m <- length(ct_genes)
      n <- length(bg_genes) - m
      k <- length(cl_genes)
      overlaps[[i]] <- overlap
      marker_counts[[i]] <- m
      pvals[[i]] <- stats::phyper(overlap - 1, m, n, k, lower.tail = FALSE)
    }
    padj <- stats::p.adjust(pvals, method = "BH")
    for (i in seq_along(cell_types)) {
      rows[[ix]] <- data.frame(
        cluster = cl,
        cell_type = cell_types[[i]],
        method = method_name,
        score = -log10(pmax(padj[[i]], 1e-300)),
        p_value = pvals[[i]],
        n_markers = marker_counts[[i]],
        n_overlap = overlaps[[i]],
        stringsAsFactors = FALSE
      )
      ix <- ix + 1L
    }
  }
  bind_score_rows(rows, method_name)
}

score_logfc_markers <- function(degs, marker_ref, method_name = "logfc") {
  validate_marker_reference(marker_ref)
  degs <- as.data.frame(degs, stringsAsFactors = FALSE)
  if (!nrow(degs) || !all(c("cluster", "gene", "avg_log2FC") %in% names(degs))) {
    return(empty_score_table(method_name))
  }
  ref <- marker_ref[marker_ref$marker_direction == "positive", , drop = FALSE]
  joined <- merge(degs, ref, by = "gene", all = FALSE)
  if (!nrow(joined)) {
    return(empty_score_table(method_name))
  }
  joined$cluster <- canonicalize_cluster(joined$cluster)
  split_key <- interaction(joined$cluster, joined$cell_type, drop = TRUE, lex.order = TRUE)
  rows <- lapply(split(joined, split_key), function(x) {
    data.frame(
      cluster = unique(x$cluster)[[1]],
      cell_type = unique(x$cell_type)[[1]],
      method = method_name,
      score = stats::weighted.mean(pmax(0, x$avg_log2FC), w = x$weight, na.rm = TRUE),
      p_value = NA_real_,
      n_markers = length(unique(ref$gene[ref$cell_type == unique(x$cell_type)[[1]]])),
      n_overlap = length(unique(x$gene)),
      stringsAsFactors = FALSE
    )
  })
  bind_score_rows(rows, method_name)
}

combine_annotation_scores <- function(score_tables,
                                      clusters = NULL,
                                      method_weights = NULL) {
  scores <- bind_score_rows(score_tables, method_name = NULL)
  if (!nrow(scores)) {
    n <- length(clusters)
    tab <- data.frame(
      cluster = canonicalize_cluster(clusters),
      final_consensus = rep(NA_character_, n),
      agreement = numeric(n),
      score = rep(NA_real_, n),
      score_margin = rep(NA_real_, n),
      n_methods = integer(n),
      marker_coverage = rep(NA_real_, n),
      stringsAsFactors = FALSE
    )
    return(list(table = tab, scores = scores))
  }
  scores$cluster <- canonicalize_cluster(scores$cluster)
  methods <- sort(unique(scores$method))
  if (!is.null(method_weights) &&
      (!is.numeric(method_weights) || is.null(names(method_weights)) ||
       any(!is.finite(method_weights)) || any(method_weights < 0))) {
    stop("Supply named, nonnegative method weights.", call. = FALSE)
  }
  if (is.null(method_weights)) {
    method_weights <- stats::setNames(rep(1, length(methods)), methods)
  } else {
    missing <- setdiff(methods, names(method_weights))
    if (length(missing)) {
      method_weights[missing] <- 1
    }
    method_weights <- method_weights[methods]
  }

  if (!any(method_weights > 0)) stop("At least one method needs a positive weight.")
  scores <- scores[method_weights[scores$method] > 0 & is.finite(scores$score), , drop = FALSE]
  if (!nrow(scores)) return(combine_annotation_scores(list(), clusters))
  methods <- unique(scores$method)
  normed <- split(scores, interaction(scores$cluster, scores$method, drop = TRUE))
  normed <- lapply(normed, function(x) {
    rng <- range(x$score, na.rm = TRUE)
    if (!all(is.finite(rng)) || diff(rng) == 0) {
      x$score_norm <- ifelse(is.finite(x$score), 1, 0)
    } else {
      x$score_norm <- (x$score - rng[[1]]) / diff(rng)
    }
    x
  })
  scores <- do.call(rbind, normed)
  rownames(scores) <- NULL

  best_by_method <- lapply(split(scores, interaction(scores$cluster, scores$method, drop = TRUE)), function(x) {
    ranked <- x[order(-x$score, -x$n_overlap), , drop = FALSE]
    best <- ranked[1, , drop = FALSE]
    if (nrow(ranked) > 1L && best$score == ranked$score[2] &&
        identical(best$n_overlap, ranked$n_overlap[2])) {
      best$cell_type <- NA_character_
    }
    best
  })
  best_by_method <- do.call(rbind, best_by_method)
  rownames(best_by_method) <- NULL

  combo <- split(scores, interaction(scores$cluster, scores$cell_type, drop = TRUE))
  combo <- lapply(combo, function(x) {
    w <- method_weights[x$method]
    data.frame(
      cluster = unique(x$cluster)[[1]],
      cell_type = unique(x$cell_type)[[1]],
      combined_score = stats::weighted.mean(x$score_norm, w = w, na.rm = TRUE),
      n_methods_supporting = length(unique(x$method[x$score_norm > 0])),
      n_overlap = sum(x$n_overlap, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  combo <- do.call(rbind, combo)
  rownames(combo) <- NULL

  all_clusters <- canonicalize_cluster(clusters %||% sort(unique(scores$cluster)))
  rows <- lapply(all_clusters, function(cl) {
    x <- combo[combo$cluster == cl, , drop = FALSE]
    bm <- best_by_method[best_by_method$cluster == cl, , drop = FALSE]
    if (!nrow(x)) {
      return(data.frame(
        cluster = cl,
        final_consensus = NA_character_,
        agreement = 0,
        score = NA_real_,
        score_margin = NA_real_,
        n_methods = 0L,
        marker_coverage = NA_real_,
        stringsAsFactors = FALSE
      ))
    }
    x <- x[order(-x$combined_score, -x$n_overlap), , drop = FALSE]
    top <- x[1, , drop = FALSE]
    second <- if (nrow(x) > 1) x[2, , drop = FALSE] else NULL
    agreement <- if (nrow(bm)) {
      mean(!is.na(bm$cell_type) & bm$cell_type == top$cell_type)
    } else {
      0
    }
    tied <- !is.null(second) && top$combined_score == second$combined_score &&
      top$n_overlap == second$n_overlap
    data.frame(
      cluster = cl,
      final_consensus = if (tied) NA_character_ else top$cell_type,
      agreement = if (tied) 0 else agreement,
      score = top$combined_score,
      score_margin = if (is.null(second)) top$combined_score else top$combined_score - second$combined_score,
      n_methods = length(unique(bm$method)),
      marker_coverage = mean(bm$n_overlap > 0),
      stringsAsFactors = FALSE
    )
  })
  tab <- do.call(rbind, rows)
  rownames(tab) <- NULL

  for (m in methods) {
    bm <- best_by_method[best_by_method$method == m, c("cluster", "cell_type"), drop = FALSE]
    names(bm)[2] <- m
    tab <- merge(tab, bm, by = "cluster", all.x = TRUE, sort = FALSE)
  }
  tab <- tab[order(tab$cluster), , drop = FALSE]
  list(table = tab, scores = scores, best_by_method = best_by_method)
}

annotate_clusters <- function(obj,
                              marker_ref,
                              group_col,
                              assay = NULL,
                              layer = "data",
                              methods = c("avg_exp", "hypergeom", "logfc"),
                              degs = NULL,
                              compute_degs = TRUE,
                              method_weights = NULL,
                              annot_prefix = "annot",
                              final_col = "final_consensus",
                              seed = 42L,
                              ...) {
  require_pkg("Seurat")
  assert_seurat(obj)
  validate_marker_reference(marker_ref)
  assay <- assay %||% Seurat::DefaultAssay(obj)
  if (!group_col %in% colnames(obj@meta.data)) {
    stop("group_col not found in meta.data: ", group_col, call. = FALSE)
  }
  clusters <- sort(unique(canonicalize_cluster(obj@meta.data[[group_col]])))
  bg_genes <- rownames(get_assay_data_compat(obj, assay = assay, layer = layer))
  marker_genes <- intersect(unique(marker_ref$gene), bg_genes)

  if (!length(marker_genes)) {
    stop("No marker gene IDs match the selected assay.", call. = FALSE)
  }
  if (!length(methods) || !all(methods %in% c("avg_exp", "hypergeom", "logfc"))) {
    stop("Choose at least one of avg_exp, hypergeom and logfc.", call. = FALSE)
  }
  if (is.null(degs) && isTRUE(compute_degs) && any(methods %in% c("hypergeom", "logfc"))) {
    degs <- compute_cluster_degs(
      obj,
      group_col = group_col,
      assay = assay,
      layer = layer,
      features = unique(c(marker_genes, NULL)),
      seed = seed,
      ...
    )
  }
  if (is.null(degs)) {
    degs <- data.frame(cluster = character(), gene = character(), avg_log2FC = numeric(), p_val_adj = numeric())
  }

  score_tables <- list()
  if ("avg_exp" %in% methods) {
    score_tables$avg_exp <- score_avg_expression(obj, marker_ref, group_col, assay = assay, layer = layer)
  }
  if ("hypergeom" %in% methods) {
    score_tables$hypergeom <- score_marker_overlap(degs, marker_ref, bg_genes, method_name = "hypergeom")
  }
  if ("logfc" %in% methods) {
    score_tables$logfc <- score_logfc_markers(degs, marker_ref, method_name = "logfc")
  }
  combo <- combine_annotation_scores(score_tables, clusters = clusters, method_weights = method_weights)
  tab <- combo$table

  obj <- apply_cluster_annotations(obj, tab, group_col = group_col, label_col = "final_consensus", out_col = final_col)
  method_cols <- intersect(methods, names(tab))
  for (m in method_cols) {
    obj <- apply_cluster_annotations(obj, tab, group_col = group_col, label_col = m, out_col = paste0(annot_prefix, "_", m))
  }
  obj[[paste0(annot_prefix, "_agreement")]] <- tab$agreement[match(canonicalize_cluster(obj@meta.data[[group_col]]), tab$cluster)]
  obj[[paste0(annot_prefix, "_score_margin")]] <- tab$score_margin[match(canonicalize_cluster(obj@meta.data[[group_col]]), tab$cluster)]

  res <- list(obj = obj, table = tab, scores = combo$scores, best_by_method = combo$best_by_method, degs = degs)
  class(res) <- c("planariscope_annotation", "list")
  res
}

apply_cluster_annotations <- function(obj,
                                      annotation_table,
                                      group_col,
                                      label_col = "final_consensus",
                                      out_col = "final_consensus",
                                      fallback = NA_character_) {
  assert_seurat(obj)
  if (!group_col %in% colnames(obj@meta.data)) {
    stop("group_col not found in meta.data: ", group_col, call. = FALSE)
  }
  if (!all(c("cluster", label_col) %in% names(annotation_table))) {
    stop("annotation_table must contain 'cluster' and '", label_col, "'.", call. = FALSE)
  }
  map <- stats::setNames(as.character(annotation_table[[label_col]]), canonicalize_cluster(annotation_table$cluster))
  labels <- named_vector_lookup(canonicalize_cluster(obj@meta.data[[group_col]]), map)
  labels[is.na(labels) | labels == ""] <- fallback
  obj[[out_col]] <- labels
  obj
}

empty_score_table <- function(method_name) {
  data.frame(
    cluster = character(),
    cell_type = character(),
    method = character(),
    score = numeric(),
    p_value = numeric(),
    n_markers = integer(),
    n_overlap = integer(),
    stringsAsFactors = FALSE
  )
}

bind_score_rows <- function(rows, method_name = NULL) {
  if (is.data.frame(rows)) {
    out <- rows
  } else {
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (!length(rows)) {
      return(empty_score_table(method_name))
    }
    out <- do.call(rbind, rows)
  }
  need <- names(empty_score_table(method_name))
  for (nm in setdiff(need, names(out))) {
    if (nm %in% c("score", "p_value")) {
      out[[nm]] <- rep(NA_real_, nrow(out))
    } else if (nm %in% c("n_markers", "n_overlap")) {
      out[[nm]] <- rep(NA_integer_, nrow(out))
    } else {
      out[[nm]] <- rep(NA_character_, nrow(out))
    }
  }
  out <- out[, need, drop = FALSE]
  out$cluster <- canonicalize_cluster(out$cluster)
  out$cell_type <- as.character(out$cell_type)
  out$method <- as.character(out$method)
  out$score <- suppressWarnings(as.numeric(out$score))
  out$p_value <- suppressWarnings(as.numeric(out$p_value))
  out$n_markers <- suppressWarnings(as.integer(out$n_markers))
  out$n_overlap <- suppressWarnings(as.integer(out$n_overlap))
  rownames(out) <- NULL
  out
}
