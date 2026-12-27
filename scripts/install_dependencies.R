# Run from the repository root in an appropriate R / Bioconductor environment.
cran <- c("Seurat", "SeuratObject", "Matrix", "harmony", "ggplot2", "dplyr")
bioc <- c("SingleR", "celldex", "edgeR", "clusterProfiler", "org.Hs.eg.db", "AnnotationDbi", "fgsea")
missing_cran <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran)) install.packages(missing_cran, repos = "https://cloud.r-project.org")
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
missing_bioc <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc)) BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
if (!requireNamespace("Seurat", quietly = TRUE) || packageVersion("Seurat") < "5.0.0") {
  stop("These examples require Seurat v5 or later.")
}
message("Dependencies checked. Record sessionInfo() when running a real analysis.")
