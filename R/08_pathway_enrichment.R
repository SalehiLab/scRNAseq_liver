# Ranked enrichment uses the full signed DE ranking, not just thresholded DEGs.
# Score-panel genes are excluded to reduce direct circularity in the enrichment.

prepare_ranks <- function(de, score_genes = character()) {
  stopifnot(all(c("Gene", "Ranking_statistic") %in% names(de)))
  take <- !is.na(de$Gene) & nzchar(de$Gene) & is.finite(de$Ranking_statistic) &
    !de$Gene %in% score_genes
  ranks <- setNames(de$Ranking_statistic[take], de$Gene[take])
  sort(ranks[!duplicated(names(ranks))], decreasing = TRUE)
}

ranked_enrichment <- function(de, pathways, score_genes = character(),
                               positive_group, negative_group) {
  ranks <- prepare_ranks(de, score_genes)
  if (length(ranks) < 10L || !any(ranks != 0)) stop("No usable ranked list.")
  set.seed(123)
  result <- as.data.frame(fgsea::fgseaMultilevel(pathways = pathways, stats = ranks,
    minSize = 10, maxSize = 500, nproc = 1, eps = 1e-10))
  result$Enriched_in <- ifelse(result$NES > 0, positive_group,
                               ifelse(result$NES < 0, negative_group, NA_character_))
  result$Significant <- !is.na(result$padj) & result$padj < 0.05
  result[order(result$padj), , drop = FALSE]
}

# Load one user-selected, compatible GMT file (human gene symbols).
read_gmt <- function(file) {
  entries <- strsplit(readLines(file, warn = FALSE), "\t", fixed = TRUE)
  entries <- Filter(function(x) length(x) >= 3L && nzchar(x[1L]), entries)
  if (!length(entries)) stop("No valid pathways found.")
  terms <- vapply(entries, `[[`, character(1), 1L)
  if (anyDuplicated(terms)) stop("Duplicate pathway names.")
  setNames(lapply(entries, function(x) {
    genes <- unique(trimws(x[-c(1L, 2L)]))
    genes[nzchar(genes)]
  }), terms)
}
