cluster_seurat_object <- function(obj,
                                  assay = NULL,
                                  layer = "data",
                                  cluster_col = "cluster_key",
                                  nfeatures = 3000L,
                                  npcs = 50L,
                                  dims = NULL,
                                  resolution = 0.8,
                                  seed = 42L,
                                  reduction_name = "pca.planariscope",
                                  umap_name = "umap.planariscope") {
  require_pkg("Seurat")
  assert_seurat(obj)
  assay <- assay %||% Seurat::DefaultAssay(obj)
  Seurat::DefaultAssay(obj) <- assay
  set.seed(seed)

  if (!length(Seurat::VariableFeatures(obj))) {
    obj <- Seurat::FindVariableFeatures(obj, assay = assay, nfeatures = nfeatures, verbose = FALSE)
  }
  features <- Seurat::VariableFeatures(obj)
  obj <- Seurat::ScaleData(obj, assay = assay, features = features, verbose = FALSE)
  obj <- Seurat::RunPCA(
    obj,
    features = features,
    npcs = npcs,
    reduction.name = reduction_name,
    verbose = FALSE
  )
  dims <- dims %||% seq_len(min(30L, npcs))
  obj <- Seurat::FindNeighbors(obj, reduction = reduction_name, dims = dims, verbose = FALSE)
  obj <- Seurat::FindClusters(obj, resolution = resolution, random.seed = seed, verbose = FALSE)
  obj <- Seurat::RunUMAP(
    obj,
    reduction = reduction_name,
    dims = dims,
    reduction.name = umap_name,
    seed.use = seed,
    verbose = FALSE
  )
  obj[[cluster_col]] <- canonicalize_cluster(as.character(Seurat::Idents(obj)))
  obj
}

refine_suspicious_clusters <- function(obj,
                                       candidates,
                                       parent_col,
                                       new_col = paste0(parent_col, "_v2"),
                                       assay = NULL,
                                       min_cells = 30L,
                                       nfeatures = 2000L,
                                       npcs = 30L,
                                       resolution_grid = c(0.2, 0.4, 0.6, 0.8, 1.0, 1.5, 2.0),
                                       max_children = 6L,
                                       min_child_cells = 10L,
                                       seed = 42L) {
  require_pkg("Seurat")
  assert_seurat(obj)
  assay <- assay %||% Seurat::DefaultAssay(obj)
  if (!parent_col %in% colnames(obj@meta.data)) {
    stop("parent_col not found in meta.data: ", parent_col, call. = FALSE)
  }
  cand <- as.data.frame(candidates, stringsAsFactors = FALSE)
  if ("needs_refinement" %in% names(cand)) {
    parents <- cand$cluster[cand$needs_refinement]
  } else if ("cluster" %in% names(cand)) {
    parents <- cand$cluster
  } else {
    parents <- as.character(candidates)
  }
  parents <- unique(canonicalize_cluster(parents))
  obj@meta.data[[new_col]] <- canonicalize_cluster(obj@meta.data[[parent_col]])
  accepted <- character()

  for (parent in parents) {
    parent_labels <- canonicalize_cluster(obj@meta.data[[new_col]])
    cells <- rownames(obj@meta.data)[parent_labels == parent]
    if (length(cells) < min_cells) {
      next
    }
    sub <- tryCatch(subset(obj, cells = cells), error = function(e) NULL)
    if (is.null(sub) || ncol(sub) < min_cells) {
      next
    }
    Seurat::DefaultAssay(sub) <- assay
    set.seed(seed)
    sub <- tryCatch(Seurat::FindVariableFeatures(sub, nfeatures = min(nfeatures, nrow(sub)), verbose = FALSE), error = function(e) NULL)
    if (is.null(sub) || !length(Seurat::VariableFeatures(sub))) {
      next
    }
    feats <- Seurat::VariableFeatures(sub)
    sub <- tryCatch(Seurat::ScaleData(sub, features = feats, verbose = FALSE), error = function(e) NULL)
    if (is.null(sub)) {
      next
    }
    use_pcs <- max(2L, min(npcs, length(feats), ncol(sub) - 2L))
    sub <- tryCatch(Seurat::RunPCA(sub, features = feats, npcs = use_pcs, verbose = FALSE), error = function(e) NULL)
    if (is.null(sub)) {
      next
    }
    dims <- seq_len(use_pcs)
    sub <- tryCatch(Seurat::FindNeighbors(sub, dims = dims, verbose = FALSE), error = function(e) NULL)
    if (is.null(sub)) {
      next
    }

    chosen <- NULL
    for (res in resolution_grid) {
      sub_try <- tryCatch(Seurat::FindClusters(sub, resolution = res, random.seed = seed, verbose = FALSE), error = function(e) NULL)
      if (is.null(sub_try)) {
        next
      }
      tab <- sort(table(as.character(Seurat::Idents(sub_try))), decreasing = TRUE)
      if (length(tab) >= 2L && length(tab) <= max_children && min(tab) >= min_child_cells) {
        chosen <- sub_try
        break
      }
    }
    if (is.null(chosen)) {
      next
    }
    tab <- sort(table(as.character(Seurat::Idents(chosen))), decreasing = TRUE)
    map <- stats::setNames(seq_along(tab), names(tab))
    child <- paste0(parent, ".", map[as.character(Seurat::Idents(chosen))])
    names(child) <- colnames(chosen)
    obj@meta.data[names(child), new_col] <- child
    accepted <- c(accepted, parent)
  }
  obj@meta.data[[new_col]] <- factor(obj@meta.data[[new_col]])
  list(obj = obj, accepted = unique(accepted), new_col = new_col, changed = length(accepted) > 0)
}
