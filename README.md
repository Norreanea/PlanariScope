# PlanariScope

PlanariScope labels clusters in single-cell RNA-seq data using marker genes. It combines evidence from average marker expression, marker enrichment and log fold change, and flags clusters whose labels need review. The bundled *Schmidtea mediterranea* reference contains 199 distinct SMESG identifiers across 60 detailed cell-population labels. You can supply a marker table for another organism.

## Install from a local source checkout

Run in the repository root with R 4.1 or newer. The full Seurat workflow requires Seurat, SeuratObject and openxlsx. The marker-table example only needs the package imports.

```r
install.packages(c("remotes", "Seurat", "SeuratObject", "openxlsx"))
remotes::install_local(".", dependencies = NA, upgrade = "never")
```

## Assign two example clusters

The first example scores the overlap between cluster markers and a reference. The resulting consensus labels should be Muscle and Neuron.

```r
library(PlanariScope)

markers <- data.frame(
  gene = c("MYO", "SYN"),
  cell_type = c("Muscle", "Neuron")
)
ref <- standardize_marker_reference(markers)
degs <- data.frame(cluster = c(1, 2), gene = c("MYO", "SYN"))
scores <- score_marker_overlap(degs, ref, bg_genes = c("MYO", "SYN", "A", "B"))
combine_annotation_scores(list(scores))$table
```

## Annotate a Seurat object

This small example uses existing clusters and one scoring method. The default workflow uses all three methods. Set `assay` and `layer` to the normalized expression data in your object. For raw counts supplied via `matrix_rds`, the pipeline log-normalizes the default `data` layer.

```r
library(PlanariScope)

counts <- rbind(MYO = rep(c(12, 1), each = 6),
                SYN = rep(c(1, 12), each = 6), A = 2, B = 4)
colnames(counts) <- paste0("cell", 1:12)
obj <- Seurat::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
obj <- Seurat::NormalizeData(obj, verbose = FALSE)
obj$cluster <- rep(c("1", "2"), each = 6)
markers <- data.frame(gene = c("MYO", "SYN"), cell_type = c("Muscle", "Neuron"))
cfg <- annotation_config(assay = "RNA", cluster_col = "cluster",
                         methods = "avg_exp", do_refinement = FALSE,
                         output_dir = tempfile("planariscope-"))
result <- run_annotation_pipeline(cfg, obj = obj, marker_ref = markers)
result$final$table
result$workbook_path
```

The pipeline returns an annotated object, the initial and final score tables, marker coverage, clusters selected for refinement, and the paths to an RDS file and Excel workbook. Inspect `agreement` and `score_margin` alongside gene expression. An exact tie in score and overlap leaves the consensus unassigned. Labels are hypotheses for review. Optional subclustering uses Seurat and a grid of clustering resolutions.

## Marker inputs

Use `load_marker_reference()` for the bundled planarian workbook. Its `Sources` column records marker provenance where available. Custom CSV, TSV and XLSX tables require `gene` and `cell_type`. Optional columns include `parent_cell_type`, `organism`, `tissue`, `marker_direction`, `weight`, `gene_symbol`, `source` and `evidence`. Use feature IDs matching the chosen assay. Negative markers contribute to the average-expression method. Enrichment and fold-change scores use positive markers.

```r
ref <- load_marker_reference()
head(marker_reference_diagnostics(ref))
```

Use `run_marker_review()` to export per-cluster marker metrics and summaries. To import a curated workbook, supply the cluster ID in its first column and the chosen population name in its second column to `apply_curated_cluster_annotation()`.

## Tests and license

Install `testthat` and run `testthat::test_local(".")` from the repository root. The tests use synthetic cells and the included reference workbook. The code is distributed under the [MIT license](LICENSE.md).
