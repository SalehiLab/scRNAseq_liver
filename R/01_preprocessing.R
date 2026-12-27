# Representative sample-level QC from the GSE299340/GSE156625 preprocessing code.

preprocess_sample <- function(object, feature_quantile = 0.90, max_mt = 25) {
  Seurat::DefaultAssay(object) <- "RNA"
  object[["percent.mt"]] <- Seurat::PercentageFeatureSet(object, pattern = "^MT-")
  cutoff <- unname(stats::quantile(object$nFeature_RNA, probs = feature_quantile))
  keep <- object$nFeature_RNA < cutoff & object$percent.mt < max_mt
  if (!any(keep)) stop("No cells passed the sample-level QC thresholds.")
  object <- subset(object, cells = colnames(object)[keep])
  Seurat::NormalizeData(object, verbose = FALSE)
}

preprocess_10x <- function(matrix_dir, sample_id) {
  counts <- Seurat::Read10X(data.dir = matrix_dir)
  if (is.list(counts)) counts <- counts[["Gene Expression"]]
  if (is.null(counts)) stop("No gene-expression matrix found.")
  object <- Seurat::CreateSeuratObject(
    counts = counts, project = sample_id, min.cells = 3, min.features = 200
  )
  preprocess_sample(object)
}

# GSE156625 was supplied as a combined matrix with barcode-indexed metadata.
# This example demonstrates the per-patient treatment of a combined matrix.
preprocess_combined <- function(counts, metadata, study_id = "GSE156625") {
  object <- Seurat::CreateSeuratObject(counts = counts, project = study_id,
                                       min.cells = 3, min.features = 200)
  stopifnot("patientno" %in% names(metadata),
            !anyDuplicated(rownames(metadata)),
            all(colnames(object) %in% rownames(metadata)))
  metadata <- metadata[colnames(object), , drop = FALSE]
  stopifnot(!anyNA(metadata$patientno), all(nzchar(as.character(metadata$patientno))))
  object <- Seurat::AddMetaData(object, metadata)
  object$orig.ident <- paste0(study_id, "_", object$patientno)
  samples <- Seurat::SplitObject(object, split.by = "patientno")
  lapply(samples, preprocess_sample)
}

qc_plot <- function(object) {
  Seurat::VlnPlot(object, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                  pt.size = 0)
}
