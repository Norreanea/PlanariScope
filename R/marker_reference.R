read_marker_table <- function(path, sheet = 1) {
  if (!file.exists(path)) {
    stop("Marker file does not exist: ", path, call. = FALSE)
  }
  ext <- safe_file_ext(path)
  if (ext %in% c("xlsx", "xlsm")) {
    require_pkg("openxlsx")
    return(openxlsx::read.xlsx(path, sheet = sheet))
  }
  if (ext %in% c("tsv", "txt")) {
    return(utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE))
  }
  if (ext == "csv") {
    return(utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE))
  }
  stop("Unsupported marker table extension: ", ext, call. = FALSE)
}

load_marker_reference <- function(path = NULL,
                                  marker_set = "planaria_smesg",
                                  organism = NULL,
                                  schema = NULL,
                                  sheet = 1,
                                  level = c("detailed", "general", "both")) {
  level <- match.arg(level)
  if (is.null(path) && is.null(organism) && identical(marker_set, "planaria_smesg")) {
    organism <- "Schmidtea mediterranea"
  }
  path <- resolve_marker_path(marker_set = marker_set, marker_path = path)
  df <- read_marker_table(path, sheet = sheet)
  schema <- schema %||% infer_marker_schema(df)
  standardize_marker_reference(df, schema = schema, organism = organism, level = level)
}

standardize_marker_reference <- function(df,
                                         schema = NULL,
                                         organism = NULL,
                                         level = c("detailed", "general", "both")) {
  level <- match.arg(level)
  df <- as.data.frame(df, stringsAsFactors = FALSE, check.names = FALSE)
  names(df) <- make.unique(names(df))
  schema <- schema %||% infer_marker_schema(df)

  make_one <- function(cell_type_col, parent_col, level_name) {
    need <- c(schema$gene, cell_type_col)
    missing <- need[!need %in% names(df)]
    if (length(missing)) {
      stop("Marker table is missing required column(s): ", paste(missing, collapse = ", "), call. = FALSE)
    }

    get_col <- function(nm, default = NA_character_) {
      if (is.null(nm) || !nm %in% names(df)) {
        rep(default, nrow(df))
      } else {
        df[[nm]]
      }
    }

    direction <- get_col(schema$marker_direction, "positive")
    direction <- tolower(trim_ws(direction))
    direction[!direction %in% c("positive", "negative")] <- "positive"

    weight <- suppressWarnings(as.numeric(get_col(schema$weight, 1)))
    weight[!is.finite(weight)] <- 1

    out <- data.frame(
      gene = trim_ws(get_col(schema$gene)),
      cell_type = trim_ws(get_col(cell_type_col)),
      parent_cell_type = trim_ws(get_col(parent_col)),
      level = level_name,
      organism = trim_ws(get_col(schema$organism, organism %||% NA_character_)),
      tissue = trim_ws(get_col(schema$tissue)),
      marker_direction = direction,
      weight = weight,
      gene_symbol = trim_ws(get_col(schema$gene_symbol)),
      source = trim_ws(get_col(schema$source)),
      evidence = trim_ws(get_col(schema$evidence)),
      stringsAsFactors = FALSE
    )
    out$organism[is.na(out$organism) | out$organism == ""] <- organism %||% NA_character_
    keep <- !is.na(out$gene) & out$gene != "" & !is.na(out$cell_type) & out$cell_type != ""
    out <- out[keep, , drop = FALSE]
    unique(out)
  }

  if (level == "general") {
    parent_col <- NULL
    cell_col <- schema$parent_cell_type %||% schema$cell_type
    if (!cell_col %in% names(df)) cell_col <- schema$cell_type
    ref <- make_one(cell_col, parent_col, "general")
  } else if (level == "detailed") {
    ref <- make_one(schema$cell_type, schema$parent_cell_type, "detailed")
  } else {
    ref <- make_one(schema$cell_type, schema$parent_cell_type, "detailed")
    if (!is.null(schema$parent_cell_type) && schema$parent_cell_type %in% names(df)) {
      general <- make_one(schema$parent_cell_type, NULL, "general")
      ref <- unique(rbind(ref, general))
    }
  }

  validate_marker_reference(ref)
  class(ref) <- c("marker_reference", "data.frame")
  ref
}

infer_marker_schema <- function(df) {
  nm <- names(df)
  if (all(c("Markers_positive_SMESG", "Cell_population_detailed") %in% nm)) {
    return(marker_schema("planaria_smesg"))
  }
  if (all(c("gene", "cell_type") %in% nm)) {
    return(marker_schema("standard"))
  }
  stop(
    "Could not infer marker schema. Use columns 'gene' and 'cell_type' or pass a schema list.",
    call. = FALSE
  )
}

validate_marker_reference <- function(ref,
                                      min_markers_per_type = 1L,
                                      stop_on_error = TRUE) {
  ref <- as.data.frame(ref, stringsAsFactors = FALSE)
  required <- c("gene", "cell_type", "marker_direction", "weight")
  missing <- setdiff(required, names(ref))
  errors <- character()
  warnings <- character()
  if (length(missing)) {
    errors <- c(errors, paste("Missing required standardized column(s):", paste(missing, collapse = ", ")))
  }
  if (!nrow(ref)) {
    errors <- c(errors, "Marker reference has zero usable marker rows.")
  }
  if ("gene" %in% names(ref) && any(is.na(ref$gene) | !nzchar(trim_ws(ref$gene)), na.rm = TRUE)) {
    errors <- c(errors, "Marker reference contains blank genes.")
  }
  if ("cell_type" %in% names(ref) && any(is.na(ref$cell_type) | !nzchar(trim_ws(ref$cell_type)), na.rm = TRUE)) {
    errors <- c(errors, "Marker reference contains blank cell_type values.")
  }
  if (all(c("cell_type", "gene") %in% names(ref))) {
    n_by_type <- table(ref$cell_type)
    low <- names(n_by_type)[n_by_type < min_markers_per_type]
    if (length(low)) {
      warnings <- c(warnings, paste("Cell types below marker minimum:", paste(low, collapse = ", ")))
    }
  }
  if ("marker_direction" %in% names(ref)) {
    bad <- setdiff(unique(tolower(ref$marker_direction)), c("positive", "negative"))
    bad <- bad[!is.na(bad)]
    if (length(bad)) {
      errors <- c(errors, paste("Unsupported marker_direction:", paste(bad, collapse = ", ")))
    }
  }
  if (length(errors) && isTRUE(stop_on_error)) {
    stop(paste(errors, collapse = "\n"), call. = FALSE)
  }
  structure(
    list(ok = !length(errors), errors = errors, warnings = warnings),
    class = "marker_reference_validation"
  )
}

marker_reference_diagnostics <- function(ref, assay_genes = NULL) {
  validate_marker_reference(ref)
  ref <- as.data.frame(ref, stringsAsFactors = FALSE)
  split_ref <- split(ref, ref$cell_type)
  rows <- lapply(names(split_ref), function(ct) {
    x <- split_ref[[ct]]
    present <- if (is.null(assay_genes)) rep(TRUE, nrow(x)) else x$gene %in% assay_genes
    data.frame(
      cell_type = ct,
      n_markers = length(unique(x$gene)),
      n_positive = length(unique(x$gene[x$marker_direction == "positive"])),
      n_negative = length(unique(x$gene[x$marker_direction == "negative"])),
      n_present = length(unique(x$gene[present])),
      marker_coverage = if (nrow(x)) length(unique(x$gene[present])) / length(unique(x$gene)) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out[order(out$cell_type), , drop = FALSE]
}

write_marker_template <- function(path, format = c("xlsx", "csv")) {
  format <- match.arg(format)
  template <- data.frame(
    gene = c("GeneA", "GeneB"),
    cell_type = c("Cell type 1", "Cell type 2"),
    parent_cell_type = c("Parent class", "Parent class"),
    organism = c("mouse", "mouse"),
    tissue = c("tissue", "tissue"),
    marker_direction = c("positive", "positive"),
    weight = c(1, 1),
    gene_symbol = c("GeneA", "GeneB"),
    source = c("literature_or_database", "literature_or_database"),
    evidence = c("", ""),
    stringsAsFactors = FALSE
  )
  if (format == "xlsx") {
    require_pkg("openxlsx")
    openxlsx::write.xlsx(template, path, overwrite = TRUE)
  } else {
    utils::write.csv(template, path, row.names = FALSE)
  }
  invisible(path)
}
