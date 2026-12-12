"""Inputs for adult-only exploration and local two-cohort runs."""
import hashlib
import warnings
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd

LAYERS = ["L1", "L2", "L3", "L4", "L5", "L6", "WM"]
# The authors' sce_layer fallback in bioc/spatialLIBD, R/fetch_data.R.
URL = ("https://www.dropbox.com/s/bg8xwysh2vnjwvg/"
       "Human_DLPFC_Visium_processedData_sce_scran_sce_layer_spatialLIBD.Rdata?dl=1")
SHA256 = "0d341ed7f3ece197e60867863033e633564b97923c9d8cdaf5cb37e5aa9c2e63"


def validate_counts(x):
    if (not np.isfinite(x).all() or (x < 0).any() or (x != np.floor(x)).any()):
        raise ValueError("Expected finite nonnegative integer counts. Check the source assay.")


def adult(cache):
    """Read only the checksum-pinned Maynard et al. layer object."""
    import rdata

    path = Path(cache) / "sce_layer.Rdata"
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        payload = path.read_bytes()
    else:
        with urlopen(URL, timeout=100) as response:
            payload = response.read()
    if hashlib.sha256(payload).hexdigest() != SHA256:
        raise ValueError("Unexpected spatialLIBD file. Verify the source/version before proceeding.")
    if not path.exists():
        path.write_bytes(payload)

    with warnings.catch_warnings():
        # rdata preserves the underlying slots of Bioconductor S4 classes.
        warnings.filterwarnings("ignore", message="Missing constructor for R class .*")
        sce = rdata.read_rda(path)["sce_layer"]
    assay = sce.assays.data.listData["counts"]
    genes = sce.rowRanges.elementMetadata.listData
    obs = sce.colData.listData
    matrix = assay.to_pandas()
    if not (np.array_equal(matrix.index, genes["gene_id"]) and
            np.array_equal(matrix.columns, sce.colData.rownames)):
        raise ValueError("Misaligned spatialLIBD annotations")
    validate_counts(matrix.to_numpy())
    meta = pd.DataFrame({
        "sample_id": obs["sample_name"], "donor_id": obs["subject"],
        "layer": pd.Series(obs["layer_guess"]).astype(str).str.replace("Layer", "L").values,
        "condition": "adult", "position": obs["position"], "replicate": obs["replicate"]
    }, index=matrix.columns)
    if (matrix.shape != (22331, 76) or not matrix.index.is_unique or
            not meta.layer.isin(LAYERS).all() or meta.sample_id.nunique() != 12 or
            meta.donor_id.nunique() != 3 or meta.duplicated(["sample_id", "layer"]).any()):
        raise ValueError("Unexpected Maynard layer data structure")
    symbols = pd.Series(genes["gene_name"], index=matrix.index, name="symbol")
    return matrix.astype("int64"), meta, symbols


def spots_to_counts(adata, donors, assay):
    """Aggregate a local spot object by section and layer, preserving gene IDs."""
    from scipy import sparse

    x = adata.X if assay == "X" else adata.layers[assay]
    validate_counts(x.data if sparse.issparse(x) else np.asarray(x))
    if not adata.var_names.is_unique or not adata.var_names.str.fullmatch(r"ENSG\d+").all():
        raise ValueError("Use unique, unversioned human Ensembl gene IDs in var_names")
    obs = adata.obs[["sample_id", "label"]].copy()
    if obs.isna().any().any():
        raise ValueError("Resolve missing sample and layer annotations before aggregation")
    obs = obs.astype(str)
    if obs.sample_id.str.strip().eq("").any() or obs.sample_id.str.strip().ne(obs.sample_id).any():
        raise ValueError("Check empty section IDs or surrounding whitespace")
    obs["label"] = obs.label.replace({"L6a": "L6", "L6b": "L6"})
    if not obs.label.isin(LAYERS).all():
        raise ValueError("Resolve unlabelled spots and unknown layers before aggregation")
    if donors.index.has_duplicates or donors.index.hasnans or donors.isna().any():
        raise ValueError("Supply one nonempty donor ID per section")
    donors = donors.astype(str)
    if donors.str.strip().eq("").any() or donors.str.strip().ne(donors).any():
        raise ValueError("Check empty donor IDs or surrounding whitespace")
    if not obs.sample_id.isin(donors.index).all():
        raise ValueError("Incomplete section-to-donor map")
    rows, vectors = [], []
    for (sample, layer), indices in obs.groupby(["sample_id", "label"]).indices.items():
        vectors.append(np.asarray(x[indices].sum(axis=0, dtype=np.int64)).ravel())
        rows.append((sample, donors.loc[sample], layer, "neonatal", len(indices)))
    ids = [f"local_{i:04d}" for i in range(len(rows))]
    meta = pd.DataFrame(rows, index=ids,
                        columns=["sample_id", "donor_id", "layer", "condition", "spots"])
    return pd.DataFrame(np.column_stack(vectors), index=adata.var_names, columns=ids), meta


def combine(adult_data, local_counts, local_meta):
    counts, meta, symbols = adult_data
    if set(meta.donor_id) & set(local_meta.donor_id):
        raise ValueError("Donor IDs must be unique across cohorts")
    common = counts.index.intersection(local_counts.index)
    if common.empty:
        raise ValueError("No matching Ensembl gene IDs")
    print(f"Shared genes {len(common)} of {len(counts)} adult and {len(local_counts)} local")
    # Keep only assayed genes in both cohorts. Missing measurements are not zeros.
    return (pd.concat([counts.loc[common], local_counts.loc[common]], axis=1),
            pd.concat([meta, local_meta]), symbols.loc[common])


def save_inputs(data, directory):
    counts, meta, symbols = data
    if not (counts.columns.is_unique and counts.columns.equals(meta.index)
            and counts.index.is_unique and counts.index.equals(symbols.index)):
        raise ValueError("Mismatched or duplicated identifiers")
    if (counts.sum(axis=0) == 0).any():
        raise ValueError("Empty library after feature matching")
    directory.mkdir(parents=True, exist_ok=True)
    counts.to_csv(directory / "expr.csv", index_label="gene")
    meta.to_csv(directory / "annot.csv", index_label="pseudobulk_id")
    symbols.to_csv(directory / "genes.csv", index_label="gene")
    coverage = pd.crosstab(meta.donor_id, meta.layer).reindex(columns=LAYERS, fill_value=0)
    coverage.to_csv(directory / "sections_per_layer.csv")
    print(coverage)
