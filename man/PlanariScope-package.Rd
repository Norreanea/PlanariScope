\name{PlanariScope-package}
\alias{PlanariScope-package}
\alias{annotation_config}
\alias{annotate_clusters}
\alias{apply_cluster_annotations}
\alias{apply_curated_cluster_annotation}
\alias{available_marker_sets}
\alias{build_cluster_marker_summary}
\alias{build_marker_stats_table}
\alias{cluster_seurat_object}
\alias{combine_annotation_scores}
\alias{compute_avg_and_pct}
\alias{compute_cluster_degs}
\alias{known_marker_sources}
\alias{load_gene_annotation}
\alias{load_marker_reference}
\alias{load_seurat_from_rdata}
\alias{marker_reference_diagnostics}
\alias{marker_schema}
\alias{mode_and_purity_by_cluster}
\alias{rank_top_groups_per_gene}
\alias{read_marker_table}
\alias{refine_suspicious_clusters}
\alias{run_annotation_pipeline}
\alias{run_marker_review}
\alias{save_seurat_subset_from_rdata}
\alias{score_avg_expression}
\alias{score_logfc_markers}
\alias{score_marker_overlap}
\alias{select_clusters_for_refinement}
\alias{standardize_marker_reference}
\alias{validate_marker_reference}
\alias{write_marker_template}
\title{Marker-based cell population annotation for single-cell data}
\description{
Utilities for standardizing marker references, annotating Seurat clusters,
selecting uncertain populations for refinement, generating marker review
workbooks, and creating local randomized test subsets.
}
\details{
The main entry points are \code{annotation_config()} and
\code{run_annotation_pipeline()}. Marker references can come from the bundled
planarian SMESG workbook or from a user-supplied table with columns
\code{gene} and \code{cell_type}. Use \code{write_marker_template()} to create
a custom marker table skeleton.
}
\examples{
markers <- data.frame(
  gene = c("MYO", "SYN"),
  cell_type = c("Muscle", "Neuron")
)
ref <- standardize_marker_reference(markers)
degs <- data.frame(cluster = c(1, 2), gene = c("MYO", "SYN"))
scores <- score_marker_overlap(degs, ref, bg_genes = c("MYO", "SYN", "A", "B"))
combine_annotation_scores(list(scores))$table
}
\keyword{package}
