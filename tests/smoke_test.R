# Lightweight tests with artificial inputs only. Run from repository root.
files <- list.files("R", pattern = "[.]R$", full.names = TRUE)
stopifnot(length(files) == 8L)
for (file in files) {
  parse(file = file)
  source(file)
}
message("All eight R example modules parse and source successfully.")

tab <- composition(c("A", "A", "B"), c("Female", "Male", "Female"))
stopifnot(all(tapply(tab$percent, tab$Group, sum) == 100),
          tab$percent[tab$Group == "A" & tab$Member == "Female"] == 50)

states <- classify_score_states(c(4, 3, 2, 1), c(1, 2, 3, 4))
stopifnot(as.character(states$State[1]) == "CSC-like only",
          as.character(states$State[4]) == "Proliferation-high only",
          as.character(states$State[2]) == "Neither high")

group <- cca_layer_groups(c(rep("A", 3), rep("B", 5), "C"),
                          c(rep("study1", 3), rep("study2", 5), "study1"), min_cells = 3)
stopifnot(tail(group, 1) == "A", length(group) == 9)

de <- data.frame(Gene = c("g1", "g2", "score_gene", "g3"),
                 Ranking_statistic = c(-1, 3, 10, 0.5))
stopifnot(identical(names(prepare_ranks(de, "score_gene")), c("g2", "g3", "g1")))

if (requireNamespace("Matrix", quietly = TRUE)) {
  cells <- paste0("synthetic_cell_", 1:12)
  md <- data.frame(Study = "toy", Patient = rep(paste0("donor_", 1:3), each = 4),
                   Group = rep(rep(c("Ref", "Target"), each = 2), 3), row.names = cells)
  cnt <- Matrix::Matrix(matrix(1:24, nrow = 2, dimnames = list(c("g1", "g2"), cells)), sparse = TRUE)
  pb <- pseudobulk_counts(cnt, md, "Ref", "Target", paired = TRUE, min_cells = 2, min_patients = 3)
  stopifnot(ncol(pb$counts) == 6L, sum(pb$counts) == sum(cnt),
            all(pb$samples$Cells == 2L), all(pb$audit$Included))
  for (j in seq_len(nrow(pb$samples))) {
    s <- pb$samples[j, ]
    expected <- Matrix::rowSums(cnt[, md$Patient == s$Patient & md$Group == s$Group, drop = FALSE])
    stopifnot(all(pb$counts[, j] == expected))
  }
  message("Synthetic pseudobulk count aggregation passed.")
} else {
  message("Matrix unavailable; skipping the optional sparse aggregation test.")
}

message("Synthetic composition, score states, CCA-layer groups and ranking tests passed.")
