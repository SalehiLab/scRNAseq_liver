# Hepatocyte selection on the original Harmony embedding, followed by CCA.

recluster_hepatocytes <- function(obj, dims = 1:35, resolution = 0.6) {
  labels <- tolower(trimws(as.character(obj$SingleR_harmony_025)))
  cells <- colnames(obj)[which(labels %in% c("hepatocyte", "hepatocytes"))]
  if (!length(cells)) stop("No hepatocyte-labelled cells found.")
  hep <- subset(obj, cells = cells)
  hep$Original_harmony_cluster <- hep$harmony_clusters_res_0.25
  hep$Original_cell_type <- hep$SingleR_harmony_025
  hep <- Seurat::FindNeighbors(hep, reduction = "harmony", dims = dims,
                               graph.name = c("hep_harmony_nn", "hep_harmony_snn"))
  Seurat::FindClusters(hep, graph.name = "hep_harmony_snn", resolution = resolution,
                        cluster.name = "Hep_cluster", random.seed = 123)
}

# Group very small samples for CCA layers only; original sample IDs remain intact.
cca_layer_groups <- function(sample_id, study, min_cells = 100L) {
  stopifnot(length(sample_id) == length(study), !anyNA(sample_id), !anyNA(study),
            all(nzchar(as.character(sample_id))), all(nzchar(as.character(study))))
  sample_id <- as.character(sample_id)
  n <- table(sample_id)
  large <- names(n)[n >= min_cells]
  small <- names(n)[n < min_cells]
  if (length(large) < 2L) stop("At least two adequately sized sample layers are required.")
  study_by_sample <- tapply(as.character(study), sample_id, function(s) {
    if (length(unique(s)) != 1L) stop("Sample ID occurs in multiple studies.")
    unique(s)
  })
  group <- sample_id
  for (s in small) {
    candidates <- large[study_by_sample[large] == study_by_sample[s]]
    if (!length(candidates)) candidates <- large
    target <- candidates[which.max(as.integer(n[candidates]))]
    group[sample_id == s] <- target
  }
  group
}

integrate_hepatocytes_cca <- function(hep) {
  # Reconstruct a fresh object from raw RNA counts and retain original metadata.
  hep <- SeuratObject::JoinLayers(hep, assay = "RNA")
  counts <- SeuratObject::LayerData(hep, assay = "RNA", layer = "counts")
  hep <- Seurat::CreateSeuratObject(counts = counts, meta.data = hep[[]],
                                    project = "Hepatocytes_CCA")
  hep$cca_group <- cca_layer_groups(hep$orig.ident, hep$Study)
  hep[["RNA"]] <- split(hep[["RNA"]], f = hep$cca_group)
  hep <- Seurat::NormalizeData(hep, verbose = FALSE)
  hep <- Seurat::FindVariableFeatures(hep, nfeatures = 2000, verbose = FALSE)
  hep <- Seurat::ScaleData(hep, verbose = FALSE)
  hep <- Seurat::RunPCA(hep, npcs = 30, seed.use = 123, verbose = FALSE)
  hep <- Seurat::IntegrateLayers(hep, method = Seurat::CCAIntegration,
                                 orig.reduction = "pca", new.reduction = "integrated.cca",
                                 dims = 1:30, k.weight = 50)
  embedding <- Seurat::Embeddings(hep, reduction = "integrated.cca")
  stopifnot(all(is.finite(embedding)), setequal(rownames(embedding), colnames(hep)))
  hep <- SeuratObject::JoinLayers(hep, assay = "RNA")
  hep <- Seurat::FindNeighbors(hep, reduction = "integrated.cca", dims = 1:30)
  hep <- Seurat::FindClusters(hep, resolution = 0.25, random.seed = 123)
  Seurat::RunUMAP(hep, reduction = "integrated.cca", dims = 1:30,
                  reduction.name = "umap.cca", seed.use = 123)
}
