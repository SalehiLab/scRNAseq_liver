# Cluster-level SingleR annotation against the Human Primary Cell Atlas.

annotate_clusters <- function(obj, reference = celldex::HumanPrimaryCellAtlasData()) {
  expression <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
  shared <- intersect(rownames(expression), rownames(reference))
  if (length(shared) < 500L) stop("Too few overlapping genes; check identifiers.")

  cluster_columns <- c(harmony_025 = "harmony_clusters_res_0.25",
                       harmony_015 = "harmony_clusters_res_0.15",
                       cca_025 = "cca_clusters_res_0.25",
                       cca_040 = "cca_clusters_res_0.4")
  stopifnot(all(cluster_columns %in% names(obj[[]])))
  annotations <- list()
  for (key in names(cluster_columns)) {
    clusters <- as.character(obj[[cluster_columns[[key]], drop = TRUE]])
    names(clusters) <- colnames(obj)
    clusters <- clusters[colnames(expression)]
    predictions <- SingleR::SingleR(test = expression, ref = reference,
                                    labels = reference$label.main,
                                    clusters = clusters, assay.type.ref = "logcounts")
    labels <- predictions$pruned.labels
    labels[is.na(labels)] <- "Uncertain"
    names(labels) <- rownames(predictions)
    obj[[paste0("SingleR_", key)]] <- unname(labels[clusters[colnames(obj)]])
    annotations[[key]] <- data.frame(cluster = rownames(predictions),
                                     predicted_label = predictions$labels,
                                     final_label = labels,
                                     delta_next = predictions$delta.next,
                                     row.names = NULL)
  }
  list(object = obj, annotations = annotations)
}

top_cluster_markers <- function(obj, cluster_column, n = 10L) {
  Seurat::DefaultAssay(obj) <- "RNA"
  Seurat::Idents(obj) <- cluster_column
  markers <- Seurat::FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25,
                                    logfc.threshold = 0.25)
  if (!nrow(markers)) return(markers)
  dplyr::ungroup(dplyr::slice_max(dplyr::group_by(markers, cluster),
                                  order_by = avg_log2FC, n = n, with_ties = FALSE))
}

annotation_plot <- function(obj, label = "SingleR_harmony_025", reduction = "umap.harmony") {
  Seurat::DimPlot(obj, reduction = reduction, group.by = label, label = TRUE,
                  repel = TRUE) + ggplot2::theme_classic()
}
