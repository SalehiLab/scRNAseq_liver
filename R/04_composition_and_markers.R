# Composition and cell-type marker examples from the Harmony 0.25 analysis.

composition <- function(group, member) {
  stopifnot(length(group) == length(member), !anyNA(group), !anyNA(member))
  tab <- as.data.frame(table(Group = group, Member = member), stringsAsFactors = FALSE)
  names(tab)[3L] <- "n_cells"
  tab$group_cells <- ave(tab$n_cells, tab$Group, FUN = sum)
  tab$percent <- ifelse(tab$group_cells > 0, 100 * tab$n_cells / tab$group_cells, NA_real_)
  tab
}

composition_plot <- function(tab, legend = "Member") {
  ggplot2::ggplot(tab, ggplot2::aes(x = Group, y = percent, fill = Member)) +
    ggplot2::geom_col() + ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = "Percentage of cells within group", fill = legend) +
    ggplot2::theme_classic()
}

# Use this for hepatocytes vs all other cells or T cells vs all other cells.
# This is a descriptive cell-level contrast, not donor-level inference.
cell_type_markers <- function(obj, target, label = "SingleR_harmony_025",
                              raw_p = 0.05, log2fc = 0.7) {
  stopifnot(label %in% names(obj[[]]), target %in% obj[[label, drop = TRUE]])
  obj <- SeuratObject::JoinLayers(obj, assay = "RNA")
  obj <- Seurat::NormalizeData(obj, assay = "RNA", verbose = FALSE)
  Seurat::Idents(obj) <- label
  markers <- Seurat::FindMarkers(obj, ident.1 = target, ident.2 = NULL,
                                 assay = "RNA", slot = "data", test.use = "wilcox",
                                 only.pos = FALSE, logfc.threshold = 0, min.pct = 0,
                                 min.diff.pct = -Inf, min.cells.feature = 1,
                                 min.cells.group = 1, base = 2, fc.name = "avg_log2FC")
  markers$gene <- rownames(markers)
  valid <- is.finite(markers$p_val) & is.finite(markers$avg_log2FC)
  markers$target_higher <- valid & markers$p_val < raw_p & markers$avg_log2FC > log2fc
  markers$others_higher <- valid & markers$p_val < raw_p & markers$avg_log2FC < -log2fc
  markers
}

# Test each ontology against the actual tested, expressed, mapped gene universe.
marker_go <- function(markers, direction = c("target_higher", "others_higher")) {
  direction <- match.arg(direction)
  tested <- unique(markers$gene[is.finite(markers$p_val) & (markers$pct.1 + markers$pct.2 > 0)])
  known <- AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "SYMBOL")
  background <- intersect(tested, known)
  selected <- intersect(markers$gene[which(markers[[direction]])], background)
  if (!length(selected) || !length(background)) return(list())
  setNames(lapply(c("BP", "MF", "CC"), function(ont) {
    clusterProfiler::enrichGO(gene = selected, universe = background,
      OrgDb = org.Hs.eg.db::org.Hs.eg.db, keyType = "SYMBOL", ont = ont,
      pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
      minGSSize = 1, maxGSSize = length(background), readable = FALSE)
  }), c("BP", "MF", "CC"))
}
