# Single-cell transcriptomic analysis of hepatocellular carcinoma

**HCC · scRNA-seq · R / Seurat v5 · cancer stem-like cell states**

This repository presents selected R code from an ongoing research project investigating cellular heterogeneity in hepatocellular carcinoma (HCC), with a focus on putative cancer stem-like hepatocyte populations, proliferation-associated transcriptional programs and sex-associated differences in gene expression.

The collection is a curated **code portfolio**, not the complete research pipeline or a release of study findings. The examples demonstrate the analysis methods used in the project while excluding redundant drafts, large data objects, patient-level metadata and unpublished results.

## Research questions

- How do transcriptionally distinct cell populations emerge across independent HCC single-cell datasets?
- Can hepatocytes with high stemness-associated scores be distinguished from cells with high proliferation-associated scores?
- How do candidate stem-like states and their associated transcriptional programs differ across biological replicates and sexes?

## Analysis overview

```mermaid
flowchart TD
  A[Public GEO count matrices] --> B[Sample-level quality control and preprocessing]
  B --> C[Multi-study merge and PCA]
  C --> D[Harmony and CCA integration]
  D --> E[Clustering, UMAP and SingleR annotation]
  E --> F[Cell type, cluster and donor composition]
  E --> G[Hepatocyte subset and reclustering]
  F --> H[Marker analysis and GO over-representation]
  G --> I[Hepatocyte-specific CCA]
  I --> J[Stemness and proliferation module scores]
  J --> K[Donor-level pseudobulk differential expression]
  K --> L[Ranked pathway enrichment]
```

## Data sources

| GEO accession | Role in the project |
| --- | --- |
| [GSE299340](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299340) | Main integrated analysis: tumour and non-tumour samples |
| [GSE156625](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156625) | Main integrated analysis: selected tumour samples |
| [GSE112271](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112271) | Earlier exploratory integration, not part of the final downstream cohort |

The downstream examples reflect the integration of GSE299340 and GSE156625, rather than pooling all three historical datasets. Data can be obtained from GEO under the applicable source terms. No expression matrices, sample mappings, cell barcodes or RDS files are distributed here.

## Code examples

| Stage | Representative R code |
| --- | --- |
| 1. Quality control & preprocessing | [`01_preprocessing.R`](R/01_preprocessing.R) |
| 2. Batch correction, clustering & dimensionality reduction | [`02_integration.R`](R/02_integration.R) |
| 3. Reference-based cell annotation & markers | [`03_annotation.R`](R/03_annotation.R) |
| 4. Sex/donor composition, cell-type markers & GO | [`04_composition_and_markers.R`](R/04_composition_and_markers.R) |
| 5. Hepatocyte selection & reclustering | [`05_hepatocyte_reclustering.R`](R/05_hepatocyte_reclustering.R) |
| 6. Stemness & proliferation scoring | [`06_module_scoring.R`](R/06_module_scoring.R) |
| 7. Donor-aware differential expression | [`07_pseudobulk_de.R`](R/07_pseudobulk_de.R) |
| 8. Ranked pathway enrichment | [`08_pathway_enrichment.R`](R/08_pathway_enrichment.R) |

The examples are adapted into reusable functions with explicit inputs instead of local machine-specific paths. See [methods and input contracts](docs/METHODS.md) for the corresponding source stages, analysis settings and assumptions.

## Environment and usage

The examples use R and Seurat v5, with Harmony, SingleR, celldex, edgeR, clusterProfiler and fgsea for specific analysis stages.

From the repository root, install the packages (or use an existing compatible R/Bioconductor environment):

```sh
Rscript scripts/install_dependencies.R
```

Load the example functions in R:

```r
files <- list.files("R", pattern = "[.]R$", full.names = TRUE)
invisible(lapply(files, source))
```

For example, to preprocess one extracted 10x count matrix:

```r
# Supply your own extracted count-matrix directory and verified sample label.
sample <- preprocess_10x("path/to/10x_matrix", sample_id = "sample_A")
qc_plot(sample)
```

To inspect the expected interfaces and test the lightweight functions using artificial inputs, run:

```sh
Rscript tests/smoke_test.R
```

These are component-level examples; sourcing them does not download data, run an analysis or create output files. A complete reproduction of the ongoing study requires the private sample-selection decisions, verified donor metadata, gene set definitions, intermediate objects and full original scripts. No exact package lockfile is claimed for the original study.

## Interpretation and limitations

- A high stemness module score denotes a **candidate stem-like transcriptional state**, not experimental evidence of cancer stem-cell identity, self-renewal or tumour-initiation capacity.
- Sample composition can influence cell-level expression comparisons; the donor-aware comparisons aggregate raw counts so individual cells are not treated as independent biological replicates.
- The tumour/non-tumour labels describe the study's sample groups, not a guarantee of clinically healthy tissue or malignant identity at the single-cell level.
- The cell-type reference and batch-correction choices require validation, especially for altered tumour states. Sex-associated analyses are exploratory and depend on adequate donor representation and the design being estimable.

**Project status:** ongoing research. No unpublished findings, biological conclusions or claims of full reproducibility are made in this public code sample.
