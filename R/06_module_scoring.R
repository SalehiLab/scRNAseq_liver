# Separate stemness-associated and proliferation-associated signatures.
# Supply the study's curated stemness panel; its full definition is not shared.

classify_score_states <- function(csc, proliferation, high_quantile = 0.75) {
  stopifnot(length(csc) == length(proliferation), length(csc) > 0,
            all(is.finite(csc)), all(is.finite(proliferation)))
  csc_high <- csc >= stats::quantile(csc, high_quantile, names = FALSE)
  prolif_high <- proliferation >= stats::quantile(proliferation, high_quantile, names = FALSE)
  state <- ifelse(csc_high & prolif_high, "Both high",
                  ifelse(csc_high, "CSC-like only",
                         ifelse(prolif_high, "Proliferation-high only", "Neither high")))
  data.frame(CSC_high = csc_high, Proliferation_high = prolif_high,
             State = factor(state, levels = c("CSC-like only", "Proliferation-high only",
                                               "Both high", "Neither high")))
}

score_hepatocyte_states <- function(hep, stemness_genes, high_quantile = 0.75) {
  hep <- SeuratObject::JoinLayers(hep, assay = "RNA")
  if (!"data" %in% SeuratObject::Layers(hep[["RNA"]], search = NA)) {
    hep <- Seurat::NormalizeData(hep, assay = "RNA", verbose = FALSE)
  }
  expression <- SeuratObject::LayerData(hep, assay = "RNA", layer = "data")
  cycle <- unique(unlist(Seurat::cc.genes.updated.2019, use.names = FALSE))
  panels <- list(HCC_Stemness = unique(stemness_genes),
                 Proliferation = setdiff(cycle, stemness_genes))
  used <- lapply(panels, intersect, y = rownames(expression))
  for (name in names(used)) {
    detected <- Matrix::rowSums(expression[used[[name]], , drop = FALSE] > 0) > 0
    if (sum(detected) < 2L) stop("Too few expressed genes in ", name)
    hep <- Seurat::AddModuleScore(hep, features = list(used[[name]]), assay = "RNA",
                                  slot = "data", name = name, nbin = 24, ctrl = 100, seed = 123)
  }
  states <- classify_score_states(hep$HCC_Stemness1, hep$Proliferation1, high_quantile)
  rownames(states) <- colnames(hep)
  hep <- Seurat::AddMetaData(hep, states)
  list(object = hep, score_genes = used)
}

score_umap <- function(hep, score = "HCC_Stemness1") {
  Seurat::FeaturePlot(hep, features = score, reduction = "umap.cca", order = TRUE)
}

score_relationship <- function(hep) {
  ggplot2::ggplot(hep[[]], ggplot2::aes(HCC_Stemness1, Proliferation1, colour = State)) +
    ggplot2::geom_point(alpha = 0.35, size = 0.6) + ggplot2::theme_classic() +
    ggplot2::labs(x = "Stemness module score", y = "Proliferation module score")
}
