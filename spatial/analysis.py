"""Layer profiles, clustering and local gene set analysis."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, hypergeom
from sklearn.cluster import SpectralClustering
from sklearn.metrics.pairwise import cosine_similarity

from .inputs import LAYERS


def profiles(folder):
    counts = pd.read_csv(folder / "expr.csv", index_col=0)
    meta = pd.read_csv(folder / "annot.csv", index_col=0, dtype=str).loc[counts.columns]
    if (meta.groupby("donor_id").condition.nunique() != 1).any():
        raise ValueError("A donor appears in both age groups")
    pooled = counts.T.groupby([meta.condition, meta.donor_id, meta.layer]).sum()
    cpm = pooled.div(pooled.sum(axis=1), axis=0) * 1e6
    log = np.log2(cpm + 1)
    # Centre each donor using the same baseline set of observed layers.
    support = pd.crosstab(log.index.get_level_values("donor_id"),
                          log.index.get_level_values("layer"))
    shared = support.columns[support.gt(0).all(axis=0)]
    if len(shared) < 2:
        raise ValueError("Too few layers shared by all donors for profile centering")
    base = log.loc[log.index.get_level_values("layer").isin(shared)].groupby(level="donor_id").mean()
    centered = log.sub(base, axis=0, level="donor_id")
    return centered, cpm


def cluster(folder, k=8):
    centered, cpm = profiles(folder)
    means = centered.groupby(level=["condition", "layer"]).mean()
    order = [(group, layer) for group in means.index.levels[0] for layer in LAYERS
             if (group, layer) in means.index]
    means = means.loc[order]
    if len(means.index.unique("condition")) == 1:
        # Exploratory adult-only gene selection. No age effects can be estimated.
        expressed = (cpm >= 1).sum() >= 3
        genes = means.loc[:, expressed].var().nlargest(500).index
    else:
        sig = pd.read_csv(folder / "edger/sig_edger.csv")
        genes = pd.Index(sig["gene"])
        if not genes.isin(means.columns).all():
            raise ValueError("edgeR genes missing from this expression matrix")
    features = means.loc[:, genes].T
    features = features.loc[features.var(axis=1) > 0]
    if len(features) <= k:
        raise ValueError(f"Only {len(features)} variable genes for {k} clusters. Review selection.")
    # Use the same nonnegative cosine kernel and seed as the exploratory notebooks.
    affinity = cosine_similarity(features) + 2
    labels = SpectralClustering(n_clusters=k, affinity="precomputed",
                                random_state=4).fit_predict(affinity)
    output = pd.DataFrame({"cluster": labels}, index=features.index)
    output.index.name = "gene"
    output = output.join(read_symbols(folder))
    output.to_csv(folder / "genes_by_cluster.csv")
    curves = features.groupby(labels).mean().T
    curves.insert(0, "donors", centered.groupby(level=["condition", "layer"]).size())
    curves.to_csv(folder / "profiles.csv")
    return output, features, curves


def read_symbols(folder):
    # Exclude ambiguous symbols only from symbol-based enrichment.
    sym = pd.read_csv(folder / "genes.csv", index_col=0)["symbol"].str.strip()
    return sym.mask(sym.duplicated(keep=False) | sym.eq(""))


def gene_sets(path):
    sets = {}
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            if not line.strip():
                continue
            term, _, *genes = line.rstrip("\n").split("\t")
            if term in sets or not genes:
                raise ValueError(f"Invalid or duplicate GMT term {term}")
            sets[term] = set(genes)
    return sets


def ora(labels, sets):
    """Test whether terms concentrate in a cluster relative to all clustered genes."""
    universe = set(labels.symbol.dropna())
    terms = {name: genes & universe for name, genes in sets.items()}
    terms = {name: genes for name, genes in terms.items() if 3 <= len(genes) < len(universe)}
    if not terms:
        raise ValueError("No matching terms with at least three unambiguous symbols")
    tables = []
    for group, part in labels.groupby("cluster"):
        targets = set(part.symbol.dropna())
        if len(targets) < 3:
            print(f"Skipping cluster {group} with fewer than three mapped genes for ORA")
            continue
        hits = np.array([len(targets & genes) for genes in terms.values()])
        sizes = np.array([len(genes) for genes in terms.values()])
        p = hypergeom.sf(hits - 1, len(universe), sizes, len(targets))
        tables.append(pd.DataFrame(dict(cluster=group, term=list(terms), overlap=hits,
                                        term_size=sizes, cluster_size=len(targets),
                                        background_size=len(universe), p=p)))
    if not tables:
        raise ValueError("No clusters with at least three mapped genes")
    result = pd.concat(tables, ignore_index=True)
    result["FDR"] = false_discovery_control(result.p)
    return result.sort_values(["cluster", "FDR", "p"])


def prerank(scores, sets, *, weight, permutations=1000):
    import gseapy as gp

    if scores.index.has_duplicates or not np.isfinite(scores).all():
        raise ValueError("Ranking needs unique genes and finite scores")
    ranking = scores.sort_values(ascending=False, kind="stable").rename_axis("gene").reset_index(name="score")
    universe = set(scores.index)
    matched = {key: sorted(set(genes) & universe) for key, genes in sets.items()}
    matched = {k: v for k, v in matched.items() if 4 <= len(v) < len(scores)}
    if not matched:
        raise ValueError("No gene sets with sufficient overlap. Check identifiers and set sizes.")
    return gp.prerank(rnk=ranking, gene_sets=matched, min_size=4, max_size=len(scores)-1,
                      ascending=False, weight=weight, threads=1, seed=6,
                      permutation_num=permutations, outdir=None, no_plot=True).res2d


def functional(folder, gmt, permutations=1000):
    sets = gene_sets(gmt)
    labels = pd.read_csv(folder / "genes_by_cluster.csv", index_col=0)
    enrichment = ora(labels, sets)
    enrichment.to_csv(folder / "cluster_ora.csv", index=False)
    if (folder / "edger/edgeR_age_sampleid.csv").is_file():
        test = pd.read_csv(folder / "edger/edgeR_age_sampleid.csv", index_col="gene")
        # A joint F test is unsigned. Use a classic unweighted rank statistic.
        scores = test[["F"]].join(read_symbols(folder)).dropna(subset=["symbol"]).set_index("symbol").F
        gsea = prerank(scores, sets, weight=0, permutations=permutations)
        gsea.to_csv(folder / "profile_gsea.csv", index=False)
    return enrichment
