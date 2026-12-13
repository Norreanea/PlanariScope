load_seurat_from_rdata <- function(path,
                                   preferred_names =  "result_obj") {
  require_pkg("Seurat")
  if (!file.exists(path)) {
    stop("RData file does not exist: ", path, call. = FALSE)
  }
  env <- new.env(parent = emptyenv())
  load(path, envir = env)
  for (nm in preferred_names) {
    if (exists(nm, envir = env, inherits = FALSE) && inherits(get(nm, envir = env), "Seurat")) {
      return(get(nm, envir = env))
    }
  }
  objects <- ls(env)
  hits <- objects[vapply(objects, function(nm) inherits(get(nm, envir = env), "Seurat"), logical(1))]
  if (!length(hits)) {
    stop("No Seurat object found in: ", path, call. = FALSE)
  }
  get(hits[[1]], envir = env)
}

load_gene_annotation <- function(path) {
  if (is.null(path) || !file.exists(path)) {
    return(NULL)
  }
  env <- new.env(parent = emptyenv())
  load(path, envir = env)
  objects <- ls(env)
  hits <- objects[vapply(objects, function(nm) {
    x <- get(nm, envir = env)
    is.data.frame(x) && any(c("gene", "Gene", "GeneID", "gene_id") %in% names(x))
  }, logical(1))]
  if (!length(hits)) {
    return(NULL)
  }
  anno <- as.data.frame(get(hits[[1]], envir = env), stringsAsFactors = FALSE)
  if (!"gene" %in% names(anno)) {
    alt <- intersect(c("Gene", "GeneID", "gene_id", "Gene_name", "GeneID_version"), names(anno))
    if (length(alt)) names(anno)[match(alt[[1]], names(anno))] <- "gene"
  }
  if (!"all_anno" %in% names(anno)) {
    alt <- intersect(c("Annotation", "Uniprot_protein_name", "PFAM_domain_name", "NCBI_ID"), names(anno))
    anno$all_anno <- if (length(alt)) {
      apply(anno[, alt, drop = FALSE], 1, as_chr_collapse)
    } else {
      NA_character_
    }
  }
  anno$gene <- trim_ws(anno$gene)
  anno$all_anno <- vapply(anno$all_anno, as_chr_collapse, character(1))
  unique(anno[, c("gene", "all_anno"), drop = FALSE])
}

save_seurat_subset_from_rdata <- function(input_rdata,
                                          output_rds,
                                          n_cells = 5000L,
                                          cells_per_group = NULL,
                                          group_col = NULL,
                                          assay = NULL,
                                          seed = 42L,
                                          diet = TRUE,
                                          preferred_names = c("integrated_seurat_obj_annotated_new", "integrated_seurat_obj", "result_obj")) {
  require_pkg("Seurat")
  obj <- load_seurat_from_rdata(input_rdata, preferred_names = preferred_names)
  assay <- assay %||% Seurat::DefaultAssay(obj)
  set.seed(seed)
  if (!is.null(group_col) && group_col %in% colnames(obj@meta.data) && !is.null(cells_per_group)) {
    groups <- obj@meta.data[[group_col]]
    by_group <- split(colnames(obj), groups)
    cells <- unlist(lapply(by_group, function(x) seeded_sample(x, cells_per_group)), use.names = FALSE)
  } else {
    cells <- seeded_sample(colnames(obj), min(n_cells, ncol(obj)))
  }
  obj <- subset(obj, cells = cells)
  Seurat::DefaultAssay(obj) <- assay
  if (isTRUE(diet)) {
    obj <- tryCatch(
      Seurat::DietSeurat(obj, assays = assay, counts = TRUE, data = TRUE, scale.data = FALSE),
      error = function(e) obj
    )
  }
  dir.create(dirname(output_rds), recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, output_rds)
  invisible(output_rds)
}
