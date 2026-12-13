annotation_config <- function(input_rdata = NULL,
                              input_rds = NULL,
                              matrix_rds = NULL,
                              marker_set = "planaria_smesg",
                              marker_path = NULL,
                              marker_sheet = 1,
                              marker_schema = NULL,
                              organism = NULL,
                              anno_rdata = NULL,
                              output_dir = file.path(getwd(), "PlanariScope_results"),
                              output_prefix = format(Sys.time(), "annotation_%Y%m%d_%H%M"),
                              checkpoint_dir = file.path(output_dir, "checkpoints"),
                              assay = "SCT",
                              layer = "data",
                              cluster_col = NULL,
                              do_clustering = is.null(cluster_col),
                              do_refinement = TRUE,
                              seed = 42L,
                              target_n_clusters = 60L,
                              max_pcs = 60L,
                              resolution = 0.8,
                              methods = c("avg_exp", "hypergeom", "logfc"),
                              method_weights = NULL,
                              min_agreement = 0.60,
                              min_score_margin = 0.05,
                              max_cluster_cells = NULL,
                              ...) {
  cfg <- list(
    input_rdata = input_rdata,
    input_rds = input_rds,
    matrix_rds = matrix_rds,
    marker_set = marker_set,
    marker_path = marker_path,
    marker_sheet = marker_sheet,
    marker_schema = marker_schema,
    organism = organism,
    anno_rdata = anno_rdata,
    output_dir = output_dir,
    output_prefix = output_prefix,
    checkpoint_dir = checkpoint_dir,
    assay = assay,
    layer = layer,
    cluster_col = cluster_col,
    do_clustering = isTRUE(do_clustering),
    do_refinement = isTRUE(do_refinement),
    seed = as.integer(seed),
    target_n_clusters = target_n_clusters,
    max_pcs = as.integer(max_pcs),
    resolution = resolution,
    methods = methods,
    method_weights = method_weights,
    min_agreement = min_agreement,
    min_score_margin = min_score_margin,
    max_cluster_cells = max_cluster_cells,
    extra = list(...)
  )
  class(cfg) <- c("planariscope_config", "list")
  cfg
}

marker_schema <- function(type = c("standard", "planaria_smesg")) {
  type <- match.arg(type)
  if (identical(type, "standard")) {
    return(list(
      gene = "gene",
      cell_type = "cell_type",
      parent_cell_type = "parent_cell_type",
      organism = "organism",
      tissue = "tissue",
      marker_direction = "marker_direction",
      weight = "weight",
      gene_symbol = "gene_symbol",
      source = "source",
      evidence = "evidence"
    ))
  }
  list(
    gene = "Markers_positive_SMESG",
    cell_type = "Cell_population_detailed",
    parent_cell_type = "Cell_population_general",
    gene_symbol = "Markers_positive_common.name",
    source = "Sources",
    organism = NULL,
    tissue = NULL,
    marker_direction = NULL,
    weight = NULL,
    evidence = "Note"
  )
}

available_marker_sets <- function() {
  data.frame(
    marker_set = "planaria_smesg",
    organism = "Schmidtea mediterranea",
    gene_id_type = "SMESG",
    path = system.file("extdata", "planaria_smesg_markers.xlsx", package = "PlanariScope"),
    schema = "planaria_smesg",
    stringsAsFactors = FALSE
  )
}

known_marker_sources <- function() {
  data.frame(
    source = c(
      "CellMarker 2.0",
      "PanglaoDB",
      "celldex / SingleR references",
      "Azimuth references",
      "CZ CELLxGENE Census",
      "Human Cell Atlas Data Portal",
      "Human Protein Atlas single-cell type resource",
      "Cell Ontology"
    ),
    organism = c(
      "human, mouse",
      "human, mouse",
      "human, mouse",
      "human, mouse",
      "human, mouse",
      "human",
      "human",
      "cross-species ontology"
    ),
    best_for = c(
      "marker-table import and literature-backed marker lists",
      "broad canonical marker lookup",
      "reference expression annotation with SingleR, not just marker lists",
      "Seurat label transfer against curated tissue references",
      "building custom reference marker tables from atlas metadata/expression",
      "human atlas datasets and standardized cell annotation metadata",
      "human tissue marker exploration",
      "stable cell-type names and ontology IDs"
    ),
    url = c(
      "http://bio-bigdata.hrbmu.edu.cn/CellMarker/",
      "https://panglaodb.se/",
      "https://bioconductor.org/packages/release/data/experiment/html/celldex.html",
      "https://azimuth.hubmapconsortium.org/references",
      "https://chanzuckerberg.github.io/cellxgene-census/r/index.html",
      "https://data.humancellatlas.org/",
      "https://www.proteinatlas.org/humanproteome/single+cell/single+cell+type",
      "https://cell-ontology.github.io/"
    ),
    stringsAsFactors = FALSE
  )
}

resolve_marker_path <- function(marker_set = "planaria_smesg", marker_path = NULL) {
  if (!is.null(marker_path)) {
    return(marker_path)
  }
  sets <- available_marker_sets()
  hit <- sets[sets$marker_set == marker_set, , drop = FALSE]
  if (!nrow(hit)) {
    stop("Unknown marker_set: ", marker_set, call. = FALSE)
  }
  if (!nzchar(hit$path[[1]]) || !file.exists(hit$path[[1]])) {
    stop("Bundled marker file for marker_set '", marker_set, "' was not found.", call. = FALSE)
  }
  hit$path[[1]]
}
