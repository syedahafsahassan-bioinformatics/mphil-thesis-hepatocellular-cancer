# Provenance notes

- The analysis scripts were consolidated and renamed on 20 October 2026, after the intermediate objects (WGCNA network, machine-learning models, annotated single-cell object) had been created. These objects were not regenerated.
- The single-cell processing settings (30 principal components, 20 Harmony dimensions, clustering resolution 0.3, at most 20% mitochondrial reads) were read from the saved object and are listed in GSE299340_object_settings.txt.
- The tumour/normal labels of GSE299340 were corrected from the GEO sample descriptions in December 2026, and all affected single-cell tables, figures and the pseudobulk analysis were recomputed.
- The expression file used for tumour-versus-normal comparisons and hub-gene correlations (TCGA_LIHC_expr.rds) contains 421 samples (primary tumour and solid normal only). The network and the MCP-counter and CIBERSORTx estimates came from the earlier 423-sample file.
- An exploratory reclustering of myeloid cells was not retained because it could not be traced to an executed script and the saved object had empty cells and clusters dominated by single samples.
- Scripts 05 (matched-gene validation) and 10 (pseudobulk) were written during the revision and were run on the saved objects.
