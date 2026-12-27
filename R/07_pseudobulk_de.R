# Donor-level DE from the CSC follow-up, adapted to accept caller-supplied metadata.
# Metadata rows are cell barcodes; required columns: Study, Patient, Group.

pseudobulk_counts <- function(counts, metadata, negative, positive, paired = FALSE,
                              min_cells = 10L, min_patients = 3L) {
  stopifnot(all(c("Study", "Patient", "Group") %in% names(metadata)),
            !anyDuplicated(rownames(metadata)), all(rownames(metadata) %in% colnames(counts)))
  d <- metadata[which(metadata$Group %in% c(negative, positive) &
                        !is.na(metadata$Patient) & !is.na(metadata$Study)), , drop = FALSE]
  if (!nrow(d)) stop("No cells have eligible group and donor labels.")
  stopifnot(all(nzchar(as.character(d$Patient))), all(nzchar(as.character(d$Study))))
  if (anyDuplicated(unique(d[, c("Patient", "Study")])$Patient)) {
    stop("Patient IDs must be unique across studies.")
  }
  if (!paired && anyDuplicated(unique(d[, c("Patient", "Group")])$Patient)) {
    stop("Each patient must belong to one group in an unpaired contrast.")
  }
  audit <- aggregate(list(Cells = rep(1L, nrow(d))), d[, c("Study", "Patient", "Group")], sum)
  eligible <- audit$Cells >= min_cells
  enough <- audit[eligible, , drop = FALSE]
  if (paired) {
    matched <- names(which(table(enough$Patient) == 2L))
    eligible <- eligible & audit$Patient %in% matched
  } else {
    both <- names(which(table(unique(enough[, c("Study", "Group")])$Study) == 2L))
    eligible <- eligible & audit$Study %in% both
  }
  keep <- audit[eligible, , drop = FALSE]
  audit$Included <- eligible
  keep$Group <- factor(keep$Group, levels = c(negative, positive))
  if (any(table(keep$Group) < min_patients)) stop("Insufficient eligible donors per group.")

  key <- function(x) paste(x$Patient, x$Group, sep = "|")
  index <- match(key(d), key(keep))
  d <- d[!is.na(index), , drop = FALSE]
  index <- index[!is.na(index)]
  memberships <- Matrix::sparseMatrix(i = seq_len(nrow(d)), j = index, x = 1,
                                      dims = c(nrow(d), nrow(keep)))
  pb <- as.matrix(counts[, rownames(d), drop = FALSE] %*% memberships)
  colnames(pb) <- key(keep)
  rownames(keep) <- colnames(pb)
  list(counts = pb, samples = keep, audit = audit)
}

fit_pseudobulk_de <- function(pb, paired = FALSE) {
  info <- pb$samples
  stopifnot(identical(colnames(pb$counts), rownames(info)))
  design <- if (paired) stats::model.matrix(~ factor(Patient) + Group, info) else
    if (length(unique(info$Study)) > 1L) stats::model.matrix(~ factor(Study) + Group, info) else
      stats::model.matrix(~ Group, info)
  if (qr(design)$rank != ncol(design) || nrow(design) <= ncol(design)) {
    stop("Design is not estimable or lacks residual degrees of freedom.")
  }
  y <- edgeR::DGEList(pb$counts, group = info$Group)
  pass <- edgeR::filterByExpr(y, group = info$Group)
  if (!any(pass)) stop("No genes passed the expression filter.")
  y <- edgeR::calcNormFactors(y[pass, , keep.lib.sizes = FALSE])
  y <- edgeR::estimateDisp(y, design)
  fit <- edgeR::glmQLFit(y, design)
  z <- as.data.frame(edgeR::topTags(edgeR::glmQLFTest(fit, coef = ncol(design)), n = Inf)$table)
  z$Gene <- rownames(z)
  z$Passes_cutoffs <- is.finite(z$FDR) & z$FDR < 0.05 & abs(z$logFC) > 0.7
  z$Ranking_statistic <- sign(z$logFC) * sqrt(pmax(z$F, 0))
  z
}

# Construct the latest study's tumour-only contrasts. Positive logFC indicates
# CSC-like (paired) or Female (unpaired) expression relative to the reference.
contrast_metadata <- function(metadata, comparison = c("CSC_vs_other", "Female_vs_Male_CSC",
                                                        "Female_vs_Male_all")) {
  comparison <- match.arg(comparison)
  stopifnot(all(c("Condition", "CSC_high", "Sex", "Patient", "Study") %in% names(metadata)))
  d <- metadata[which(metadata$Condition == "Cancer"), , drop = FALSE]
  if (comparison == "CSC_vs_other") {
    d <- d[!is.na(d$CSC_high), , drop = FALSE]
    d$Group <- ifelse(d$CSC_high, "CSC-like", "Other hepatocytes")
    return(list(metadata = d, negative = "Other hepatocytes", positive = "CSC-like", paired = TRUE))
  }
  d <- d[which(d$Sex %in% c("Female", "Male")), , drop = FALSE]
  if (comparison == "Female_vs_Male_CSC") d <- d[which(d$CSC_high), , drop = FALSE]
  d$Group <- as.character(d$Sex)
  list(metadata = d, negative = "Male", positive = "Female", paired = FALSE)
}
