test_that("planaria-style marker tables are standardized", {
  raw <- data.frame(
    Cell_population_general = c("Muscle", "Muscle", "Neoblast"),
    Cell_population_detailed = c("Anterior pole cell", "Body wall muscle", "Sigma neoblast"),
    Markers_positive_common.name = c("notum", "collagen", "soxP"),
    Markers_positive_SMESG = c("SMESG000004222.1", "SMESG000000001.1", "SMESG000000002.1"),
    Sources = c("paper", "paper", "paper"),
    stringsAsFactors = FALSE
  )
  ref <- standardize_marker_reference(raw, schema = marker_schema("planaria_smesg"), organism = "Schmidtea mediterranea")
  expect_s3_class(ref, "marker_reference")
  expect_true(all(c("gene", "cell_type", "parent_cell_type", "organism", "weight") %in% names(ref)))
  expect_equal(nrow(ref), 3)
  expect_equal(ref$cell_type[[1]], "Anterior pole cell")
  expect_equal(ref$parent_cell_type[[1]], "Muscle")
})

test_that("standard marker schema validates and reports diagnostics", {
  ref <- data.frame(
    gene = c("A", "B", "C"),
    cell_type = c("T cell", "T cell", "B cell"),
    marker_direction = c("positive", "negative", "positive"),
    weight = c(1, 0.5, 1),
    stringsAsFactors = FALSE
  )
  ref <- standardize_marker_reference(ref)
  val <- validate_marker_reference(ref)
  expect_true(val$ok)
  diag <- marker_reference_diagnostics(ref, assay_genes = c("A", "C"))
  expect_equal(diag$n_present[match("T cell", diag$cell_type)], 1)
})

test_that("optional parent labels can be omitted", {
  d <- data.frame(gene = "a", cell_type = "A")
  expect_equal(standardize_marker_reference(d, level = "general")$cell_type, "A")
  expect_equal(nrow(standardize_marker_reference(d, level = "both")), 1L)
})
