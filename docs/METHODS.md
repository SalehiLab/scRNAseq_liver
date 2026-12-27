# Methods and example inputs

## Scope and provenance

The public examples are adapted from the project's original analysis scripts. They preserve the main analysis choices, while replacing hard-coded local paths, repeated commands and project-specific metadata assignments with function arguments. They are intentionally not a complete orchestration pipeline.

| Example | Original analysis stage | Key settings represented |
| --- | --- | --- |
| `01_preprocessing.R` | `gse299340_normalization.R`, `gse156625_normalization.R` | Genes in at least 3 cells; at least 200 features per cell at object creation; sample-specific upper feature cutoff (90th percentile); mitochondrial fraction below 25%; log-normalization |
| `02_integration.R` | `3rd_integration.R` | Raw-count merge; log-normalization, HVG selection, scaling, PCA; Harmony (theta 2) and CCA (k.anchor 5, k.weight 100); 35 dimensions; Harmony resolutions 0.25/0.15; CCA resolutions 0.25/0.4 |
| `03_annotation.R` | `3rd_integration.R` | HPCA reference, cluster-level SingleR, pruned labels, RNA markers with 25% minimum detection and 0.25 log-fold-change threshold |
| `04_composition_and_markers.R` | `Hepa_T_enrichments.R` | Cell-type and cluster composition, descriptive Wilcoxon markers (raw p < 0.05, absolute log2FC > 0.7), GO BP/MF/CC with the tested gene universe |
| `05_hepatocyte_reclustering.R` | `hepa_recluster_2.R`, `cca_hepatocytes.R` | Existing Harmony embedding (35 dimensions, resolution 0.6); re-integration of hepatocytes by CCA (30 dimensions, resolution 0.25); grouping very small CCA layers without discarding the corresponding cells |
| `06_module_scoring.R` | `Hepatocyte_CSC_vs_Proliferation.R` | Independent RNA module scores (AddModuleScore), non-overlapping proliferation set, 75th-percentile score thresholds, four joint states |
| `07_pseudobulk_de.R` | `gender_assessment.R`, `Hepatocyte_CSC_vs_Proliferation.R`, `HCC_CSC_Followup.R` | Sparse count aggregation by donor and contrast group; final follow-up edgeR quasi-likelihood model, paired or study-adjusted design, 10 cells per donor/group and 3 eligible donors per group, FDR < 0.05 and absolute log2FC > 0.7 |
| `08_pathway_enrichment.R` | `HCC_CSC_Followup.R` | Signed square root of the edgeR F statistic, no DEG threshold before ranking, exclusion of score-panel genes, fgsea multilevel enrichment, pathway size 10–500, FDR < 0.05 |

Earlier scripts investigated different cohort combinations, SCTransform, manual cell-type assignments and alternative clustering runs. Those are not presented as the final downstream methods. The latest whole-cohort integration in the supplied project code uses GSE299340 and selected tumour samples from GSE156625, with log-normalization rather than the earlier SCTransform trials. The initial hepatocyte clustering on the existing Harmony embedding and subsequent CCA are both retained because they are distinct stages used in the later analyses.

## Preparing example inputs

Obtain the relevant count matrices from the [GEO accession pages in the README](../README.md#data-sources). The 10x example expects a directory readable by `Read10X()` (features, barcodes and sparse matrix files); the combined-matrix example also expects independently verified metadata indexed by matching cell barcode.

For `integrate_samples()`, supply a named list of appropriately preprocessed objects. Each object represents one sample and must contain unique sample-level `orig.ident` values. Before merging, add curated annotations to each object using independently verified metadata:

| Field | Meaning |
| --- | --- |
| `orig.ident` | Unique sample identifier |
| `Study` | GEO accession or study identifier |
| `Condition` | Sample condition (`Cancer` or the study's non-tumour group) |
| `Patient` | Study-qualified biological donor identifier, shared across paired samples |
| `Sex` | Verified donor-level `Female`, `Male`, or `Unknown` for composition/sex analyses |

`Patient` and `Sex` are needed only at the relevant downstream stages. The repository intentionally does not distribute the original sample-to-donor and sex mapping. In particular, do not infer missing demographic values or treat tissue samples from one donor as independent patients.

## Selected interfaces

After loading the R files, the examples accept the following inputs:

```r
# Composition: use an annotated object with verified donor metadata.
# within_cell_type <- composition(obj$SingleR_harmony_025, obj$Sex)
# within_cluster <- composition(obj$harmony_clusters_res_0.25, obj$Patient)

# Module scores: use the CCA-integrated hepatocyte object and a curated panel.
# scored <- score_hepatocyte_states(hep, stemness_genes = curated_panel)
# scored$object <- AddMetaData(scored$object, verified_donor_metadata)

# Donor-level comparison: use raw RNA counts from the joined scored object.
# meta <- contrast_metadata(scored$object[[]], "CSC_vs_other")
# pb <- pseudobulk_counts(counts, meta$metadata, meta$negative,
#                         meta$positive, paired = meta$paired)
# de <- fit_pseudobulk_de(pb, paired = meta$paired)

# Ranked enrichment: supply licensed/accessible gene sets and score genes.
# pathways <- read_gmt("path/to/GO_BP.gmt")
# ranked_enrichment(de, pathways, unlist(scored$score_genes),
#                   meta$positive, meta$negative)
```

The follow-up analysis considers three tumour-sample contrasts: candidate CSC-like vs other hepatocytes within donor, female vs male among candidate CSC-like hepatocytes, and female vs male among all tumour-sample hepatocytes. The same pseudobulk building blocks also demonstrate how donor-level comparisons are performed within a cell type or cluster by selecting those cells before constructing metadata. This generalized helper follows the later quasi-likelihood approach, rather than reproducing every earlier exact-test implementation. The full study-specific gene panels, sample mapping and data curation steps are withheld.

## Statistical and biological interpretation

- The sample-level QC thresholds above reflect the original code and are not universally recommended cutoffs. The 90th-percentile filter is a heuristic; QC and doublet assessment should be evaluated on the dataset.
- SingleR annotations indicate similarity to a reference population. In a tumour, a hepatocyte-like transcriptomic annotation is not independent proof of lineage or malignancy.
- Module scores are relative transcriptional signatures. The upper-quartile thresholds reflect the complete scored hepatocyte pool; tied scores can make the high-score group contain more than exactly one quarter of cells. Tumour-only comparisons are performed after scoring. Direct overlap between stemness and proliferation genes is removed, but correlated programs and other sources of confounding remain possible.
- Marker comparisons pool cells according to the original descriptive analysis. Their nominal p-value threshold is exploratory, not a donor-level test or an FDR-controlled claim. GO uses the set of tested, detected human gene symbols as the universe; adjusted p-values should guide interpretation.
- Pseudobulk aggregation uses raw counts. The paired CSC contrast includes the same eligible donors in both groups; unpaired sex contrasts include only studies represented by both groups. Small donor counts and residual confounding must be considered. The final DE screen uses adjusted rather than raw p-values.
- Ranked enrichment is a different analysis from thresholded GO over-representation. It tests a full signed gene ranking, excluding the genes used to construct the score panels. The NES direction indicates which comparison group is enriched, not mechanistic causation. The full follow-up used GO Biological Process, KEGG and Hallmark collections. The user must obtain their own compatible gene sets and record their version.

## Original-code selection

The public module names and functions are simplified for readability. Repeated cohort-specific preprocessing loops, intermediate checkpoint writes, earlier integration drafts, manual annotations, experimental plotting variants and repeated reports are deliberately omitted. The public examples do not include unpublished result-specific assertions (such as observed cluster sizes or candidate marker findings).
