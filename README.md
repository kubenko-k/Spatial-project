
## Project Overview

This project focuses on the transcriptomic analysis of the human cerebral cortex and its comparison between two age groups: newborns and adults, using clustering and functional enrichment methods. The goal was to identify clusters of differentially expressed genes and characterize their functions, as well as explore their enrichment across different cell types and developmental stages.

## Donor-adjusted differential profile analysis

The revised [edgeR analysis](Difexpr/README.md) tests age-group differences in
layer-expression profiles while adjusting for donor baselines. It uses raw summed
counts, pools repeated sections by donor/layer, and jointly tests three
age-by-layer spline coefficients with BH FDR correction. Explicit donor metadata
is required. See the linked instructions for inputs, dependencies and execution.

The Python notebooks remain exploratory analyses with external data paths.
Their averaged/normalized expression matrices are not valid raw-count inputs for
edgeR. The original biological data are not included, and downstream clustering
and enrichment results have not been regenerated with the revised model.

## Project Steps

1. Data Preprocessing and Normalization  
   For exploratory profile comparisons, expression is normalized/log-transformed
   and centered within samples or donors in the notebooks. These transformations
   are separate from the raw-count input and TMM normalization used for edgeR.

2. Gene Clustering  
   Differentially expressed genes were hierarchically clustered based on normalized expression to estimate the optimal number of clusters. Then spectral clustering was applied using the selected number of clusters.

3. Average Expression Profiling  
   For each of the 8 gene clusters, average expression across cortical layers was calculated and visualized to explore spatial patterns.

4. Functional Enrichment Analysis  
   To understand the biological meaning of each cluster, overrepresentation analysis was performed using the GSEAPy package across multiple databases, including:
   - Gene Ontology (biological process, molecular function, cellular component)
   - KEGG
   - SynGO
   - Reactome
   - Azimuth cell types

5. Cell-Type Enrichment Analysis  
   Enrichment analysis was based on cell-type-specific marker genes using two independent human single-cell datasets:
   - Adult dataset: 17 cell types; differential gene expression was tested via logistic regression and used in GSEA.
   - Prenatal/neonatal dataset: 9 cell types; same approach was applied.

   The enrichment results were visualized as heatmaps of normalized enrichment scores for each cell type and gene cluster.

6. Visualization  
   Heatmaps and cluster expression profiles were created using Seaborn and Matplotlib. Saved PCA figures are in `Data_exploration/PCA_plots/`; the clustering and cell-type notebooks do not currently include saved outputs.

## Tools and Libraries

- R: edgeR
- Python: pandas, scikit-learn, scanpy, seaborn, matplotlib, GSEAPy
