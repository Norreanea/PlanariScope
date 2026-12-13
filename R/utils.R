`%||%` <- function(a, b) {
  if (!is.null(a)) a else b
}

require_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package '", pkg, "' is required for this operation.", call. = FALSE)
  }
  invisible(TRUE)
}

trim_ws <- function(x) {
  x <- as.character(x)
  gsub("^\\s+|\\s+$", "", x)
}

canonicalize_cluster <- function(x) {
  x <- trim_ws(as.character(x))
  x <- sub("^X([0-9]+)$", "g\\1", x)
  x <- sub("^([0-9]+)$", "g\\1", x)
  x
}

sanitize_sheet_name <- function(x) {
  x <- gsub("[\\*\\?/\\\\\\[\\]:]", "_", as.character(x))
  x <- substr(x, 1, 31)
  make.unique(x)
}

as_chr_collapse <- function(x) {
  if (is.null(x)) {
    return("")
  }
  if (is.list(x)) {
    x <- unlist(x, recursive = TRUE, use.names = FALSE)
  }
  x <- unique(stats::na.omit(as.character(x)))
  if (!length(x)) "" else paste(x, collapse = "; ")
}

assert_seurat <- function(obj) {
  if (!inherits(obj, "Seurat")) {
    stop("Expected a Seurat object.", call. = FALSE)
  }
  invisible(TRUE)
}

get_assay_data_compat <- function(obj, assay = NULL, layer = "data") {
  require_pkg("Seurat")
  assay <- assay %||% Seurat::DefaultAssay(obj)
  seurat_object_version <- tryCatch(
    utils::packageVersion("SeuratObject"),
    error = function(e) package_version("4.0.0")
  )
  if (seurat_object_version >= package_version("5.0.0")) {
    Seurat::GetAssayData(obj, assay = assay, layer = layer)
  } else {
    Seurat::GetAssayData(obj, assay = assay, slot = layer)
  }
}

set_assay_data_compat <- function(obj, assay = NULL, layer = "data", value) {
  require_pkg("SeuratObject")
  assay <- assay %||% Seurat::DefaultAssay(obj)
  seurat_object_version <- tryCatch(
    utils::packageVersion("SeuratObject"),
    error = function(e) package_version("4.0.0")
  )
  if (seurat_object_version >= package_version("5.0.0")) {
    SeuratObject::SetAssayData(obj, assay = assay, layer = layer, new.data = value)
  } else {
    SeuratObject::SetAssayData(obj, assay = assay, slot = layer, new.data = value)
  }
}

pick_findmarkers_layer_arg <- function() {
  require_pkg("Seurat")
  if ("layer" %in% names(formals(Seurat::FindMarkers))) "layer" else "slot"
}

as_dgCMatrix <- function(x) {
  if (methods::is(x, "dgCMatrix")) {
    return(x)
  }
  methods::as(x, "dgCMatrix")
}

safe_file_ext <- function(path) {
  tolower(sub("^.*\\.([^.]+)$", "\\1", basename(path)))
}

collapse_reason <- function(x) {
  x <- unique(x[nzchar(x) & !is.na(x)])
  if (!length(x)) "" else paste(x, collapse = ";")
}

named_vector_lookup <- function(keys, values) {
  out <- rep(NA_character_, length(keys))
  m <- match(as.character(keys), names(values))
  hit <- !is.na(m)
  out[hit] <- unname(as.character(values[m[hit]]))
  out
}

seeded_sample <- function(x, size, seed = NULL) {
  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    old <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
    on.exit({
      if (had_seed) {
        assign(".Random.seed", old, envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(seed)
  }
  if (length(x) <= size) x else sample(x, size)
}
