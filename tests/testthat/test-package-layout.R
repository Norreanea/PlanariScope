test_that("annotation API is loaded from the package namespace", {
  expect_true(is.function(annotation_config))
  expect_true(is.function(load_marker_reference))
  expect_true(is.function(annotate_clusters))
  expect_true(is.function(run_annotation_pipeline))
})
