# Representative Seurat v5 workflow from the third multi-study integration.
# Input sample objects must already have Study, Condition and unique orig.ident.

integrate_samples <- function(samples, dims = 1:35) {
  stopifnot(length(samples) >= 2L, !is.null(names(samples)),
            !anyDuplicated(names(samples)), all(nzchar(names(samples))))
  stopifnot(all(vapply(samples, function(s) {
    all(c("Study", "Condition", "orig.ident") %in% names(s[[]]))
  }, logical(1))))
  sample_ids <- vapply(samples, function(s) {
    id <- unique(as.character(s$orig.ident))
    if (length(id) != 1L || is.na(id) || !nzchar(id)) stop("Invalid sample identity.")
    id
  }, character(1))
  stopifnot(!anyDuplicated(sample_ids))

  set.seed(123)
  obj <- merge(samples[[1L]], y = unname(samples[-1L]),
               add.cell.ids = names(samples), merge.data = FALSE)
  Seurat::DefaultAssay(obj) <- "RNA"
  obj <- SeuratObject::JoinLayers(obj, assay = "RNA")
  obj[["RNA"]] <- split(obj[["RNA"]], f = obj$orig.ident)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj <- Seurat::FindVariableFeatures(obj, verbose = FALSE)
  obj <- Seurat::ScaleData(obj, verbose = FALSE)
  obj <- Seurat::RunPCA(obj, npcs = 50, verbose = FALSE)

  # Harmony and CCA are alternative integrations of the same PCA representation.
  obj <- Seurat::IntegrateLayers(obj, method = Seurat::HarmonyIntegration,
                                 orig.reduction = "pca", new.reduction = "harmony",
                                 theta = 2, verbose = FALSE)
  obj <- SeuratObject::JoinLayers(obj, assay = "RNA")
  obj <- cluster_embedding(obj, "harmony", dims, c(0.25, 0.15), "harmony")

  obj[["RNA"]] <- split(obj[["RNA"]], f = obj$orig.ident)
  obj <- Seurat::IntegrateLayers(obj, method = Seurat::CCAIntegration,
                                 orig.reduction = "pca", new.reduction = "integrated.cca",
                                 dims = dims, k.anchor = 5, k.weight = 100,
                                 verbose = FALSE)
  obj <- SeuratObject::JoinLayers(obj, assay = "RNA")
  cluster_embedding(obj, "integrated.cca", dims, c(0.25, 0.4), "cca")
}

cluster_embedding <- function(obj, reduction, dims, resolutions, prefix) {
  embedding <- Seurat::Embeddings(obj, reduction = reduction)
  stopifnot(all(is.finite(embedding)), ncol(embedding) >= max(dims),
            setequal(rownames(embedding), colnames(obj)))
  graph <- paste0(prefix, c("_nn", "_snn"))
  obj <- Seurat::FindNeighbors(obj, reduction = reduction, dims = dims,
                               k.param = 20, prune.SNN = 1 / 15, graph.name = graph)
  for (r in resolutions) {
    obj <- Seurat::FindClusters(obj, graph.name = graph[2L], resolution = r,
                                 cluster.name = paste0(prefix, "_clusters_res_", r),
                                 random.seed = 123)
  }
  Seurat::RunUMAP(obj, reduction = reduction, dims = dims,
                  reduction.name = paste0("umap.", prefix), seed.use = 123)
}
