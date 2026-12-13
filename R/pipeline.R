run_annotation_pipeline <- function(config = annotation_config(),
                                    obj = NULL,
                                    marker_ref = NULL) {
  require_pkg("Seurat")
  cfg <- config
  if (!inherits(cfg, "planariscope_config")) {
    stop("config must be created by annotation_config().", call. = FALSE)
  }
  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(cfg$checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
  set.seed(cfg$seed)

  if (is.null(obj)) {
    obj <- load_pipeline_object(cfg)
  }
  assay <- cfg$assay %||% Seurat::DefaultAssay(obj)
  Seurat::DefaultAssay(obj) <- assay

  if (is.null(marker_ref)) {
    marker_ref <- load_marker_reference(
      path = cfg$marker_path,
      marker_set = cfg$marker_set,
      organism = cfg$organism,
      schema = cfg$marker_schema,
      sheet = cfg$marker_sheet,
      level = "detailed"
    )
  } else {
    marker_ref <- standardize_marker_reference(marker_ref, organism = cfg$organism)
  }
  assay_genes <- rownames(get_assay_data_compat(obj, assay = assay, layer = cfg$layer))
  marker_diag <- marker_reference_diagnostics(marker_ref, assay_genes = assay_genes)

  cluster_col <- cfg$cluster_col
  if (is.null(cluster_col) || !cluster_col %in% colnames(obj@meta.data)) {
    if (!isTRUE(cfg$do_clustering)) {
      stop("No valid cluster_col was provided and do_clustering is FALSE.", call. = FALSE)
    }
    obj <- cluster_seurat_object(
      obj,
      assay = assay,
      layer = cfg$layer,
      cluster_col = "cluster_key",
      npcs = cfg$max_pcs,
      resolution = cfg$resolution,
      seed = cfg$seed
    )
    cluster_col <- "cluster_key"
  } else {
    obj@meta.data[[cluster_col]] <- canonicalize_cluster(obj@meta.data[[cluster_col]])
  }

  round1 <- annotate_clusters(
    obj,
    marker_ref = marker_ref,
    group_col = cluster_col,
    assay = assay,
    layer = cfg$layer,
    methods = cfg$methods,
    method_weights = cfg$method_weights,
    annot_prefix = "annot_round1",
    final_col = "round1_consensus",
    seed = cfg$seed
  )
  obj <- round1$obj
  size_table <- table(canonicalize_cluster(obj@meta.data[[cluster_col]]))
  candidates <- select_clusters_for_refinement(
    round1$table,
    cluster_sizes = size_table,
    min_agreement = cfg$min_agreement,
    min_score_margin = cfg$min_score_margin,
    max_cluster_cells = cfg$max_cluster_cells
  )

  final_col <- cluster_col
  refinement <- NULL
  if (isTRUE(cfg$do_refinement) && any(candidates$needs_refinement)) {
    refinement <- refine_suspicious_clusters(
      obj,
      candidates = candidates,
      parent_col = cluster_col,
      assay = assay,
      seed = cfg$seed
    )
    obj <- refinement$obj
    if (isTRUE(refinement$changed)) {
      final_col <- refinement$new_col
    }
  }
  obj$cluster_key_final <- canonicalize_cluster(obj@meta.data[[final_col]])

  final <- annotate_clusters(
    obj,
    marker_ref = marker_ref,
    group_col = "cluster_key_final",
    assay = assay,
    layer = cfg$layer,
    methods = cfg$methods,
    method_weights = cfg$method_weights,
    annot_prefix = "annot_final",
    final_col = "final_consensus",
    seed = cfg$seed
  )
  obj <- final$obj

  anno_df <- load_gene_annotation(cfg$anno_rdata)
  workbook_path <- file.path(cfg$output_dir, paste0(cfg$output_prefix, ".xlsx"))
  write_annotation_workbook(
    workbook_path,
    round1 = round1,
    candidates = candidates,
    final = final,
    marker_diag = marker_diag,
    anno_df = anno_df
  )
  object_path <- file.path(cfg$output_dir, paste0(cfg$output_prefix, "_object.rds"))
  saveRDS(obj, object_path)

  res <- list(
    obj = obj,
    marker_ref = marker_ref,
    marker_diagnostics = marker_diag,
    round1 = round1,
    refinement_candidates = candidates,
    refinement = refinement,
    final = final,
    workbook_path = workbook_path,
    object_path = object_path
  )
  class(res) <- c("planariscope_pipeline_result", "list")
  res
}

load_pipeline_object <- function(cfg) {
  require_pkg("Seurat")
  if (!is.null(cfg$input_rds) && file.exists(cfg$input_rds)) {
    return(readRDS(cfg$input_rds))
  }
  if (!is.null(cfg$input_rdata) && file.exists(cfg$input_rdata)) {
    return(load_seurat_from_rdata(cfg$input_rdata))
  }
  if (!is.null(cfg$matrix_rds) && file.exists(cfg$matrix_rds)) {
    mat <- readRDS(cfg$matrix_rds)
    if (!inherits(mat, "dgCMatrix")) {
      mat <- as_dgCMatrix(mat)
    }
    require_pkg("Seurat")
    assay <- cfg$assay %||% "RNA"
    obj <- Seurat::CreateSeuratObject(counts = mat, assay = assay, min.cells = 0, min.features = 0)
    if (identical(cfg$layer, "data")) {
      obj <- Seurat::NormalizeData(obj, assay = assay, verbose = FALSE)
    }
    return(obj)
  }
  stop("Provide input_rds, input_rdata, matrix_rds, or obj.", call. = FALSE)
}

write_annotation_workbook <- function(path,
                                      round1,
                                      candidates,
                                      final,
                                      marker_diag,
                                      anno_df = NULL) {
  require_pkg("openxlsx")
  wb <- openxlsx::createWorkbook()
  add_sheet <- function(name, value) {
    base <- sanitize_sheet_name(name)
    existing <- tolower(names(wb))
    sheet <- base
    index <- 1L
    while (tolower(sheet) %in% existing) {
      index <- index + 1L
      suffix <- paste0("_", index)
      sheet <- paste0(substr(base, 1L, 31L - nchar(suffix)), suffix)
    }
    openxlsx::addWorksheet(wb, sheet)
    openxlsx::writeData(wb, sheet, value)
  }
  add_sheet("round1_annot", round1$table)
  add_sheet("refinement_candidates", candidates)
  add_sheet("final_annot", final$table)
  add_sheet("marker_diagnostics", marker_diag)
  if (!is.null(round1$degs) && nrow(round1$degs)) {
    add_sheet("round1_degs", round1$degs)
  }
  if (!is.null(final$degs) && nrow(final$degs)) {
    add_sheet("final_degs", final$degs)
    by_cluster <- split(final$degs, final$degs$cluster)
    for (nm in names(by_cluster)) {
      df <- by_cluster[[nm]]
      if (!is.null(anno_df) && nrow(anno_df) && "gene" %in% names(df)) {
        df <- merge(df, anno_df, by = "gene", all.x = TRUE, sort = FALSE)
      }
      add_sheet(paste0("final_", nm), df)
    }
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  invisible(path)
}
