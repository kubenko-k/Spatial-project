# Clustering and functional analysis

Run `python -m spatial.run adult --go` from the repository root and open [EdgeR.ipynb](EdgeR.ipynb). The adult example uses descriptive gene selection. The two-group example requires [R and edgeR](../Difexpr/README.md).

1. Adult mode keeps genes with ≥1 CPM in at least three donor–layer libraries and selects up to 500 by variance across mean layer profiles. Two-group mode uses the joint edgeR test at BH FDR < 0.05. If too few genes remain for the requested cluster count, clustering stops. Inspect the saved edgeR results before proceeding.
2. [Spectral clustering](../spatial/analysis.py) uses the centred mean profiles, cosine similarity shifted by two, and seed 4. `genes_by_cluster.csv` links identifiers to cluster labels. `profiles.csv` records means and available donor counts. Cluster labels are arbitrary.
3. For each cluster with at least three unambiguous symbols, the upper-tail hypergeometric test uses all uniquely mapped clustered genes as the background. Terms overlapping at least three and fewer than all background genes are eligible. `cluster_ora.csv` includes zero-overlap tests and BH adjustment across all eligible pairs.
4. For a two-group run with a GMT, `profile_gsea.csv` uses the full ranked list of tested genes with unambiguous symbols, sorted by decreasing joint F statistic. The unweighted GSEA score measures concentration along this unsigned ranking. It cannot identify which age group has higher expression. GSEA requires at least four overlapping genes and uses 1,000 permutations in local mode or 100 for the synthetic check.

To assess the effect of the cluster count, repeat the descriptive run with a different value and compare shapes and membership in the two output folders.

```bash
python -m spatial.run adult --clusters 6 --go --output results/adult_k6
```

A singleton may be a distinctive gene. It offers little evidence for a shared expression program. The default of eight clusters follows the exploratory project and has not been validated as optimal.
