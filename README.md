# Immune-associated biomarkers in hepatocellular carcinoma: machine learning and single-cell analysis

Code for the MPhil thesis "Integrating machine learning and single-cell transcriptomic analysis to identify immune related biomarkers in hepatocellular carcinoma".
Author: Hafsa Hassan Syeda, Forman Christian College. Version: v2.0-thesis-revision.

- Thesis data and output tables (Zenodo): [DOI of the new version]

## What the pipeline does

1. WGCNA on TCGA-LIHC with an immune-score trait (MCP-counter), tumour samples only.
2. GO, KEGG and Reactome enrichment of the immune-module genes.
3. Lasso, Elastic Net, Ridge and Random Forest (70:30 split) on the immune-module genes.
4. External validation on GSE77509 using only genes that can be matched (exploratory).
5. Single-cell processing of GSE299340 (10 samples) and cell-type annotation.
6. Hub genes: ML feature genes that are also immune-enriched in the single-cell data.
7. Bulk immune infiltration (MCP-counter, CIBERSORTx) and hub-gene associations.
8. Hub-gene expression in single cells, Monocle3 inferred pseudotime, and a sample-level pseudobulk check.

## Datasets

| Data | Source | Used for |
|---|---|---|
| TCGA-LIHC RNA-seq (RSEM, log2(x+1)) and clinical | UCSC Xena | WGCNA, machine learning |
| GSE77509 (60 samples from 20 patients: adjacent normal, primary tumour, PVTT) | GEO | External validation |
| GSE299340 (10x, 10 samples from 5 patients) | GEO | Single-cell analysis |

Raw data, `.rds` and `.RData` objects are not in this repository. Raw data are downloaded by `01_download_data.R`. Output tables are in the Zenodo record.

## Script order

| Script | Purpose |
|---|---|
| `00_install_packages.R` | Install R packages (run once) |
| `01_download_data.R` | Download TCGA-LIHC, GSE77509 and GSE299340 |
| `02_bulk_wgcna_immune.R` | WGCNA and immune module selection |
| `03_enrichment_immune.R` | GO, KEGG and Reactome GSEA |
| `04_machine_learning_immune.R` | Lasso, Elastic Net, Ridge, Random Forest |
| `05_validation_GSE77509_matched.R` | Validation on matched genes only (exploratory) |
| `06_scrna_processing_and_annotation.R` | Single-cell QC, Harmony, clustering, SingleR, one label per cluster, sample labels from GEO |
| `07_hub_genes_immune.R` | Hub gene selection |
| `08_immune_infiltration_immune.R` | MCP-counter, CIBERSORTx, correlations |
| `09_hubgene_scRNA_pseudotime_immune.R` | Single-cell hub-gene statistics and Monocle3 pseudotime |
| `12_pseudobulk_hub_genes.R` | Sample-level (pseudobulk, edgeR) check |
| `13_figures_corrected_labels.R` | Group-dependent tables and figures (Fig 10B, Figure 4.29) |

Settings (paths, seed, WGCNA parameters) are in `config.R`. Helper functions are in `R/utils.R`.
Run each script in a fresh R session, in the order above. CIBERSORTx (script 08) is run on the CIBERSORTx web site: upload `results/HCC_CIBERSORTx_input.txt` and save the output as `results/CIBERSORTx_Job1_Results.csv`.

## Important notes

- **Sample numbers.** 423 TCGA-LIHC samples were downloaded (371 primary tumour, 2 recurrent tumour, 50 normal). WGCNA used 418 samples (366 primary tumour, 2 recurrent tumour, 50 normal) after 5 outlier primary tumours were removed. The immune-score correlations used the 366 primary tumours. Machine learning used 416 samples (366 tumour and 50 normal; 292 training and 124 test, with 15 normal samples in the test set). MCP-counter and CIBERSORTx scores were computed for all 423 samples. The tumour-versus-normal comparisons and hub-gene correlations used the saved expression file (421 samples: 371 primary tumour and 50 normal). See the sample-accounting table in the thesis (Appendix E).
- **Validation is exploratory.** Only genes that could be matched between TCGA and GSE77509 were used (1,026 of 1,098). No value is assigned to unmatched genes. The AUC values are not evidence that the model will generalise to other cohorts.
- **Pipeline independence.** WGCNA and module selection used the full TCGA cohort before the 70:30 split, so the pipeline is not fully independent of the test samples.
- **Single-cell labels.** Tumour/normal labels of GSE299340 come from the GEO sample descriptions (`data/metadata/GSE299340_sample_groups.csv`). The ten samples are paired samples from five patients. Four of the labels in an earlier version of the object were wrong and were corrected; every tumour-versus-normal single-cell result was recomputed.
- **Cell-level statistics are exploratory.** Wilcoxon tests treat cells as independent although they are nested within 10 samples. The sample-level pseudobulk analysis (script 12) has limited power (5 vs 4 or 5 samples per group).
- **Pseudotime is an inferred ordering.** It is not experimental time and depends on the chosen root and settings.
- **Single-cell cell counts.** 81,801 droplets in the matrices; 80,065 with at least 200 genes; 70,608 after quality control; 16 clusters (30 principal components, 20 Harmony dimensions, resolution 0.3). Per-sample counts: `GSE299340_QC_cell_counts.csv`.

## Provenance

The analysis scripts were consolidated and renamed on 20 October 2026, after the intermediate objects (WGCNA network, machine-learning models, annotated single-cell object) had been created. These objects were not regenerated. Single-cell settings that could not be recovered from scripts were read from the saved object and are listed in `GSE299340_object_settings.txt` on Zenodo. Scripts 05, 12 and 13 were written during the thesis revision and run on the saved objects. Script 06 documents the single-cell workflow with the settings read from the saved object; it was not re-run, because that would replace the object behind the reported results. The TCGA expression file used for the comparisons and hub-gene correlations (421 samples) was regenerated after the network and the immune estimates (423 samples) were made. Trajectory outputs (Monocle3 object, graph-test table and Figures 11A to 11D) come from one run on 1 November 2026 (`trajectory_file_timestamps.csv`). An exploratory reclustering of myeloid cells was not retained because it could not be traced to an executed script.

## Software

R 4.6.1 (Windows). Main packages: Seurat, harmony, SingleR, celldex, monocle3, edgeR, WGCNA, glmnet, randomForest, caret, pROC, clusterProfiler, ReactomePA, MCPcounter. Install with `00_install_packages.R`.
Random seed: set in `config.R` (`SEED`).
Note: the enrichment network figures in script 03 failed with ggplot2 4.0.4 (element_line error); the script skips a failed figure, and the tables are not affected.

## Repository layout

```
scripts/      analysis scripts (00-09, 12, 13) and config.R
R/utils.R     helper functions
data/metadata/GSE299340_sample_groups.csv   tumour/normal labels from GEO
README.md
```
