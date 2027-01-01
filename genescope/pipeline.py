"""End-to-end pipeline.  Examples:
    python -m genescope.pipeline --synthetic
    python -m genescope.pipeline --gse GSE2034
    python -m genescope.pipeline --csv my_expression.csv --labels my_labels.csv
"""
from __future__ import annotations

import argparse
import json
import os

import pandas as pd

from . import analysis, plots, preprocess
from .data import load_csv, load_geo, pick_label_column
from .synthetic import make_synthetic


def run(expr, groups=None, outdir="results", n_heatmap_genes=50, info=None):
    os.makedirs(outdir, exist_ok=True)
    figdir = os.path.join(outdir, "figures")
    summary = {"dataset": info or {}}

    clean, report = preprocess.clean(expr)
    summary["preprocessing"] = report
    z = preprocess.zscore_genes(clean)

    scores, explained = analysis.run_pca(z)
    best_k, sil = analysis.choose_k(scores)
    clusters = analysis.cluster_samples(scores, best_k)
    summary["pca_variance_pc1_pc2"] = [float(explained[0]), float(explained[1])]
    summary["best_k"] = best_k
    summary["silhouette_by_k"] = sil

    de, rank_genes = None, None
    if groups is not None:
        groups = groups.reindex(clean.columns).dropna()
        summary["group_sizes"] = {str(k): int(v) for k, v in groups.value_counts().items()}
        summary["cluster_vs_group_ARI"] = analysis.agreement(clusters, groups)
        levels = sorted(groups.unique(), key=str)
        if len(levels) == 2:
            de = analysis.differential_expression(clean, groups, levels[0], levels[1])
            de.to_csv(os.path.join(outdir, "differential_expression.csv"), index=False)
            summary["significant_genes_fdr_0.05"] = int((de["fdr"] < 0.05).sum())
            summary["comparison"] = f"{levels[1]} vs {levels[0]}"
            rank_genes = list(de["gene"][:n_heatmap_genes])

    plots.pca_plot(scores, explained, groups, figdir)
    plots.cluster_plot(scores, clusters, groups, figdir)
    plots.heatmap(z, groups, n_heatmap_genes, rank_genes, figdir)
    plots.summary_charts(explained, sil, de, figdir)

    with open(os.path.join(outdir, "summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2, default=str)
    return summary, de


def main():
    ap = argparse.ArgumentParser(description="GeneScope AI pipeline")
    ap.add_argument("--gse"); ap.add_argument("--csv"); ap.add_argument("--labels")
    ap.add_argument("--label-column"); ap.add_argument("--synthetic", action="store_true")
    ap.add_argument("--out", default="results")
    a = ap.parse_args()

    groups, info = None, None
    if a.synthetic:
        expr, groups, _ = make_synthetic(); info = {"accession": "synthetic"}
    elif a.gse:
        expr, meta, info = load_geo(a.gse)
        if a.label_column and a.label_column not in meta.columns:
            ap.error(f"label column {a.label_column!r} was not found. Available columns: {list(meta.columns)}")
        col = a.label_column or pick_label_column(meta)
        print("Metadata columns:", list(meta.columns))
        print("Using label column:", col)
        groups = meta[col] if col else None
        if col:
            info = {**info, "label_column": col}
    elif a.csv:
        expr = load_csv(a.csv)
        if a.labels:
            groups = pd.read_csv(a.labels, index_col=0).iloc[:, 0]
    else:
        ap.error("choose --gse, --csv or --synthetic")

    summary, _ = run(expr, groups, a.out, info=info)
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
