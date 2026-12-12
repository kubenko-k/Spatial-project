"""Cell-type specificity from an independent, locally supplied reference."""
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

from .analysis import prerank
from .inputs import validate_counts


def subset_reference(adata, ages, region, cell_key):
    if not ages or isinstance(ages, str):
        raise ValueError("Provide a list of eligible age_range labels")
    obs = adata.obs
    mask = obs.age_range.isin(ages) & obs.region_broad.eq(region)
    selected = adata[mask].copy()
    if not selected.n_obs or selected.obs[cell_key].isna().any():
        raise ValueError("Check region, ages and cell-type labels")
    if not selected.var_names.is_unique:
        raise ValueError("Reference var_names must be unique gene symbols")
    return selected


def cell_enrichment(folder, reference, ages, region="FC", cell_key="lineage",
                    assay="counts", permutations=1000, name="reference"):
    import anndata as ad
    import scanpy as sc
    from scipy import sparse

    if not name.replace("_", "").isalnum():
        raise ValueError("Use a short alphanumeric reference name")
    selected = subset_reference(ad.read_h5ad(reference), ages, region, cell_key)
    x = selected.X if assay == "X" else selected.layers[assay]
    validate_counts(x.data if sparse.issparse(x) else np.asarray(x))
    # Work with just the chosen assay. No implicit use of an unfiltered .raw.
    data = ad.AnnData(X=x.astype(np.float64), obs=selected.obs.copy(), var=selected.var.copy())
    sc.pp.filter_cells(data, min_counts=1)
    sc.pp.filter_genes(data, min_cells=2)
    if not data.n_vars or np.any(np.asarray(data.X.sum(axis=1)).ravel() == 0):
        raise ValueError("Too few expressed genes in reference")
    sc.pp.normalize_total(data, target_sum=1e4)
    sc.pp.log1p(data)
    groups = data.obs[cell_key].astype(str)
    if groups.nunique() < 2 or groups.value_counts().min() < 2:
        raise ValueError("Need at least two cell types with two observations each")
    labels = pd.read_csv(folder / "genes_by_cluster.csv")
    sets = {f"cluster_{i}": part.symbol.dropna().tolist() for i, part in labels.groupby("cluster")}
    tables = []
    for group in sorted(groups.unique()):
        # Fit an explicit one-vs-rest model also for binary references.
        fit = LogisticRegression(max_iter=2000, random_state=4).fit(data.X, groups.eq(group))
        scores = pd.Series(fit.coef_[0], index=data.var_names)
        res = prerank(scores, sets, weight=1, permutations=permutations)
        tables.append(res.assign(cell_type=group, reference=name))
    result = pd.concat(tables, ignore_index=True)
    result.to_csv(folder / f"{name}_cell_gsea.csv", index=False)
    data.obs.groupby(["region_broad", "age_range", cell_key], observed=True).size().to_csv(
        folder / f"{name}_reference_coverage.csv", header=["observations"])
    return result
