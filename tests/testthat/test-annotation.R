test_that("the bundled planarian markers are available", {
  skip_if_not_installed("openxlsx")
  markers <- load_marker_reference(organism = "Schmidtea mediterranea")
  expect_true(nrow(markers) > 0L)
  expect_true(any(startsWith(markers$gene, "SMESG")))
  expect_true(validate_marker_reference(markers)$ok)
})

test_that("a synthetic Seurat object runs through annotation and review", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("openxlsx")
  cells <- paste0("cell", 1:12)
  counts <- rbind(A = rep(c(12, 1), each = 6), B = rep(c(1, 12), each = 6),
                  C = 2, D = 4, E = 5)
  colnames(counts) <- cells
  obj <- Seurat::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj$cluster <- rep(c("1", "2"), each = 6)
  markers <- data.frame(gene = c("A", "B"), cell_type = c("muscle", "neuron"))
  out <- tempfile()
  cfg <- annotation_config(assay = "RNA", cluster_col = "cluster", output_dir = out,
                           methods = "avg_exp", do_refinement = FALSE)
  res <- run_annotation_pipeline(cfg, obj, markers)
  expect_equal(as.character(res$obj$final_consensus), rep(c("muscle", "neuron"), each = 6))
  expect_true(file.exists(res$workbook_path))
  expect_true(file.exists(res$object_path))
  review <- run_marker_review(res$obj, marker_ref = markers, assay = "RNA",
                              output_stats_xlsx = file.path(out, "stats.xlsx"),
                              output_summary_xlsx = file.path(out, "summary.xlsx"))
  expect_equal(nrow(review$summary), 2L)
  expect_error(annotate_clusters(obj, standardize_marker_reference(
    data.frame(gene = "absent", cell_type = "muscle")), group_col = "cluster"), "No marker")
})

test_that("empty scores and missing symbols produce usable review output", {
  expect_equal(nrow(combine_annotation_scores(list())$table), 0L)
  tab <- data.frame(cluster = c("a","a"), gene = c("A","B"), gene_symbol = NA_character_,
                    pct_expr = c(85, 71), mean_expr = c(3, 2), n_cells = c(10, 10))
  summary <- build_cluster_marker_summary(tab, top_n = 1)
  expect_equal(summary$n_markers_passing, 2L)
  expect_equal(summary$markers_gene_ids, "A")
})
