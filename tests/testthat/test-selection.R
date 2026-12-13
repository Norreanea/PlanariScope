test_that("cluster refinement selection uses confidence and size signals", {
  tab <- data.frame(
    cluster = c("1", "g2", "g3", "g4"),
    final_consensus = c("Muscle", "Unknown", "Neoblast", "Neuron"),
    agreement = c(0.9, 0.4, 0.8, 0.7),
    score_margin = c(0.4, 0.01, 0.02, 0.3),
    marker_coverage = c(1, 0.5, 0.2, 1),
    stringsAsFactors = FALSE
  )
  sizes <- c(g1 = 100, g2 = 120, g3 = 5000, g4 = 10)
  out <- select_clusters_for_refinement(
    tab,
    cluster_sizes = sizes,
    min_agreement = 0.6,
    min_score_margin = 0.05,
    max_cluster_cells = 1000,
    min_cluster_cells = 30
  )
  g2 <- out[out$cluster == "g2", ]
  g3 <- out[out$cluster == "g3", ]
  g4 <- out[out$cluster == "g4", ]
  expect_true(g2$needs_refinement)
  expect_match(g2$refinement_reason, "low_agreement")
  expect_match(g2$refinement_reason, "unknown_consensus")
  expect_true(g3$needs_refinement)
  expect_match(g3$refinement_reason, "large_cluster")
  expect_false(g4$needs_refinement)
  expect_match(g4$refinement_reason, "too_small_to_refine")
})

test_that("score combination produces consensus and method labels", {
  s1 <- data.frame(
    cluster = c("g1", "g1", "g2", "g2"),
    cell_type = c("A", "B", "A", "B"),
    method = "avg_exp",
    score = c(2, 1, 0, 3),
    p_value = NA_real_,
    n_markers = 2L,
    n_overlap = c(2L, 1L, 0L, 3L),
    stringsAsFactors = FALSE
  )
  s2 <- s1
  s2$method <- "logfc"
  s2$score <- c(5, 0, 1, 2)
  combo <- combine_annotation_scores(list(s1, s2), clusters = c("g1", "g2"))
  expect_equal(combo$table$final_consensus[match("g1", combo$table$cluster)], "A")
  expect_equal(combo$table$final_consensus[match("g2", combo$table$cluster)], "B")
  expect_true(all(c("avg_exp", "logfc") %in% names(combo$table)))
})

test_that("an exact tie leaves the population unassigned", {
  x <- data.frame(cluster = "1", cell_type = c("A", "B"), method = "avg_exp",
                  score = c(0, 0), n_overlap = c(2L, 2L))
  tab <- combine_annotation_scores(list(x), clusters = "1")$table
  expect_true(is.na(tab$final_consensus))
  expect_equal(tab$agreement, 0)
  expect_equal(tab$score_margin, 0)
})
