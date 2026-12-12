"""Deterministic software checks with invented genes and observations."""
import numpy as np
import pandas as pd

from .inputs import LAYERS


def synthetic(folder):
    import anndata as ad
    rng = np.random.default_rng(42)
    genes = pd.Index([f"MOCK{i:04d}" for i in range(600)])
    rows, values = [], []
    for i in range(6):
        group = "demo_A" if i < 3 else "demo_B"
        for j, layer in enumerate(LAYERS):
            rows.append((f"S{i}", f"D{i}", layer, group))
            mu = np.full(len(genes), 300.)
            if group == "demo_B":
                for k in range(8):
                    mu[12*k:12*(k+1)] *= 2 ** (2.5 * np.cos(j * .85 + k * np.pi / 4))
            values.append(rng.negative_binomial(50, 50 / (mu + 50)))
    meta = pd.DataFrame(rows, index=[f"mock_{i}" for i in range(len(rows))],
                        columns=["sample_id", "donor_id", "layer", "condition"])
    counts = pd.DataFrame(np.column_stack(values), index=genes, columns=meta.index)
    with (folder / "demo.gmt").open("w") as handle:
        for i in range(12):
            print(f"mock_pathway_{i}", "synthetic", *genes[i*12:(i+1)*12], sep="\t", file=handle)
    obs = pd.DataFrame({"region_broad": ["FC"] * 48 + ["other"] * 12,
                        "age_range": ["eligible"] * 36 + ["excluded"] * 12 + ["eligible"] * 12,
                        "lineage": np.repeat(["type_A", "type_B", "type_C", "excluded_age", "other_region"], 12)},
                       index=[f"cell_{i}" for i in range(60)])
    x = rng.poisson(1, (60, len(genes)))
    for i in range(3):
        x[i*12:(i+1)*12, i*12:(i+1)*12] += 10
    ad.AnnData(X=x, obs=obs, var=pd.DataFrame(index=genes)).write_h5ad(folder / "demo.h5ad")
    return counts, meta, pd.Series(genes, index=genes, name="symbol")
