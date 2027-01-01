"""All figures. Each function saves a PNG and returns its path."""
from __future__ import annotations

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage


def _save(fig, outdir, name):
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, name)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return path


def pca_plot(scores, explained, groups=None, outdir="figures"):
    fig, ax = plt.subplots(figsize=(6, 5))
    if groups is not None:
        for g in sorted(groups.dropna().unique(), key=str):
            idx = groups[groups == g].index.intersection(scores.index)
            ax.scatter(scores.loc[idx, "PC1"], scores.loc[idx, "PC2"], label=str(g), s=40, alpha=0.8)
        ax.legend(title="Group")
    else:
        ax.scatter(scores["PC1"], scores["PC2"], s=40, alpha=0.8)
    ax.set_xlabel(f"PC1 ({explained[0] * 100:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({explained[1] * 100:.1f}% variance)")
    ax.set_title("PCA of samples")
    return _save(fig, outdir, "pca_plot.png")


def cluster_plot(scores, clusters, groups=None, outdir="figures"):
    fig, ax = plt.subplots(figsize=(6, 5))
    markers = ["o", "s", "^", "D", "v", "P"]
    if groups is not None:
        gl = sorted(groups.dropna().unique(), key=str)
        for gi, g in enumerate(gl):
            idx = groups[groups == g].index.intersection(scores.index)
            ax.scatter(scores.loc[idx, "PC1"], scores.loc[idx, "PC2"], c=clusters.loc[idx],
                       cmap="tab10", vmin=0, vmax=9, marker=markers[gi % 6], s=45,
                       edgecolor="k", linewidth=0.4, label=f"group: {g}")
        ax.legend(fontsize=8)
    else:
        ax.scatter(scores["PC1"], scores["PC2"], c=clusters, cmap="tab10", vmin=0, vmax=9, s=45)
    ax.set_xlabel("PC1"); ax.set_ylabel("PC2")
    ax.set_title("K-means clusters (colour) vs known groups (shape)")
    return _save(fig, outdir, "cluster_plot.png")


def heatmap(z, groups=None, n_genes=50, rank_by=None, outdir="figures"):
    """Heatmap of the most informative genes with hierarchical ordering."""
    genes = (rank_by[:n_genes] if rank_by is not None
             else z.var(axis=1).sort_values(ascending=False).index[:n_genes])
    genes = [g for g in genes if g in z.index]
    sub = z.loc[genes]
    row_order = leaves_list(linkage(sub.values, method="average"))
    col_order = leaves_list(linkage(sub.values.T, method="average"))
    sub = sub.iloc[row_order, col_order]
    fig, ax = plt.subplots(figsize=(8, max(5, len(genes) * 0.16)))
    im = ax.imshow(sub.values, aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5)
    ax.set_yticks(range(len(sub.index))); ax.set_yticklabels(sub.index, fontsize=6)
    ax.set_xticks([])
    ax.set_xlabel(f"{sub.shape[1]} samples (hierarchically ordered)")
    ax.set_title(f"Top {len(genes)} genes: expression (z-score)", pad=16)
    fig.colorbar(im, ax=ax, label="z-score", shrink=0.7)
    if groups is not None:
        ordered = groups.reindex(sub.columns).astype(str)
        codes = pd.factorize(ordered)[0]
        bar = fig.add_axes([ax.get_position().x0, ax.get_position().y1 + 0.005,
                            ax.get_position().width, 0.02])
        bar.imshow(codes[None, :], aspect="auto", cmap="Set2"); bar.axis("off")
    return _save(fig, outdir, "heatmap.png")


def summary_charts(explained, silhouette, de=None, outdir="figures"):
    n = 3 if de is not None else 2
    fig, axes = plt.subplots(1, n, figsize=(5 * n, 4))
    axes[0].bar(range(1, len(explained) + 1), explained * 100, color="#4C72B0")
    axes[0].set_xlabel("Principal component"); axes[0].set_ylabel("% variance explained")
    axes[0].set_title("Scree plot")
    ks = sorted(silhouette)
    axes[1].plot(ks, [silhouette[k] for k in ks], marker="o", color="#C44E52")
    axes[1].set_xlabel("Number of clusters (k)"); axes[1].set_ylabel("Silhouette score")
    axes[1].set_title("Choosing k")
    if de is not None:
        sig = de["fdr"] < 0.05
        axes[2].scatter(de.loc[~sig, "log2_fold_change"], -np.log10(de.loc[~sig, "p_value"]), s=6, c="grey")
        axes[2].scatter(de.loc[sig, "log2_fold_change"], -np.log10(de.loc[sig, "p_value"]), s=8, c="crimson")
        axes[2].set_xlabel("log2 fold change"); axes[2].set_ylabel("-log10 p-value")
        axes[2].set_title("Volcano plot (red: FDR < 0.05)")
    fig.tight_layout()
    return _save(fig, outdir, "summary_charts.png")
