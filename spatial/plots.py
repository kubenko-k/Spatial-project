"""Visual checks for one run. All labels come from metadata."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.decomposition import PCA

from .analysis import profiles, read_symbols
from .inputs import LAYERS


def overview(folder):
    centered, cpm = profiles(folder)
    meta = centered.index.to_frame(index=False)
    groups = sorted(meta.condition.unique())
    pca = PCA(n_components=2, random_state=4)
    xy = pca.fit_transform(centered)
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.7), layout="constrained")
    colors = dict(zip(LAYERS, ["#6845a4", "#4464b5", "#197ea1", "#07877a",
                               "#84a03b", "#da8733", "#ac414f"]))
    for layer in LAYERS:
        for i, group in enumerate(groups):
            keep = (meta.layer == layer) & (meta.condition == group)
            if keep.any():
                left.scatter(*xy[keep].T, s=60, color=colors[layer], marker=["o", "^"][i],
                             label=layer if len(groups) == 1 else f"{layer} {group}")
    left.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.1%})")
    left.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.1%})")
    left.set_title("Donor × layer profiles", loc="left")
    left.legend(ncol=2, fontsize=8, frameon=False, loc="best")
    left.axhline(0, color="0.88", lw=0.7, zorder=-1)
    left.axvline(0, color="0.88", lw=0.7, zorder=-1)
    sns.despine(ax=left)
    if groups == ["adult"]:
        symbols = read_symbols(folder)
        panel = ["RELN", "CUX2", "RORB", "BCL11B", "TLE4", "MBP", "MOG"]
        selected = centered.loc[:, symbols.isin(panel)].rename(columns=symbols.to_dict())
        avg = selected.groupby(level="layer").mean().T.loc[panel, LAYERS]
        n = meta.layer.value_counts()
        avg.columns = [f"{layer}\nn={n[layer]}" for layer in LAYERS]
        sns.heatmap(avg, ax=right, center=0, cmap="vlag", linewidths=.6,
                    cbar_kws={"label": "Mean centred log₂(CPM + 1)"})
        right.set_title("Selected genes by layer", loc="left")
        right.set_ylabel("")
        right.tick_params(axis="both", rotation=0)
        title = "Adult human DLPFC   /   Maynard et al. (2021)"
    else:
        coverage = pd.crosstab(meta.donor_id, meta.layer).reindex(columns=LAYERS, fill_value=0)
        sns.heatmap(coverage, ax=right, cmap="Blues", annot=True, cbar=False)
        right.set_title("Observed donor–layer pairs", loc="left")
        title = "Synthetic example" if groups == ["demo_A", "demo_B"] else "Local age comparison"
    fig.suptitle(title, fontsize=15, fontweight="bold")
    return fig


def cluster_plot(folder):
    curves = pd.read_csv(folder / "profiles.csv")
    labels = pd.read_csv(folder / "genes_by_cluster.csv")
    groups = curves.condition.unique()
    fig, axes = plt.subplots(1, len(groups), figsize=(6 * len(groups), 4.5),
                             squeeze=False, layout="constrained")
    values = curves.drop(columns=["condition", "layer", "donors"])
    vmax = np.max(np.abs(values.to_numpy()))
    for ax, group in zip(axes.flat, groups):
        subset = curves[curves.condition == group]
        matrix = values.loc[subset.index].T
        matrix.columns = [f"{row.layer}\nn={row.donors}" for row in subset.itertuples()]
        matrix.index = [f"C{i} ({(labels.cluster == int(i)).sum()} genes)" for i in matrix.index]
        sns.heatmap(matrix, ax=ax, cmap="vlag", vmin=-vmax, vmax=vmax, center=0, linewidths=.4)
        ax.set_title(f"{group} · mean centred log₂(CPM + 1)")
    return fig
