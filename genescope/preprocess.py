"""Cleaning and normalization. Every step is logged in a report dictionary."""
from __future__ import annotations

import numpy as np
import pandas as pd


def quantile_normalize(df: pd.DataFrame) -> pd.DataFrame:
    """Force every sample (column) to share the same value distribution."""
    ranks = df.rank(method="first").astype(int) - 1
    mean_sorted = np.sort(df.values, axis=0).mean(axis=1)
    out = pd.DataFrame(mean_sorted[ranks.values], index=df.index, columns=df.columns)
    return out


def clean(expr: pd.DataFrame, keep_top_variance: float = 0.5, quantile_norm: bool = True):
    """Return (cleaned genes x samples, report)."""
    if not 0 < keep_top_variance <= 1:
        raise ValueError("keep_top_variance must be greater than 0 and at most 1.")
    report = {"genes_in": int(expr.shape[0]), "samples": int(expr.shape[1])}
    expr = expr.replace([np.inf, -np.inf], np.nan)
    report["missing_values"] = int(expr.isna().sum().sum())

    expr = expr.dropna(how="all").dropna(axis=1, how="all")
    expr = expr.T.fillna(expr.median(axis=1)).T          # impute with the gene's median
    expr = expr[~expr.index.duplicated(keep="first")]

    if expr.min().min() >= 0 and expr.max().max() > 100:  # looks like raw intensities
        expr = np.log2(expr + 1)
        report["log2_applied"] = True
    else:
        report["log2_applied"] = False

    if quantile_norm:
        expr = quantile_normalize(expr)
    report["quantile_normalized"] = quantile_norm

    var = expr.var(axis=1)
    expr = expr[var > var.quantile(1 - keep_top_variance)]
    report["genes_kept"] = int(expr.shape[0])
    return expr, report


def zscore_genes(expr: pd.DataFrame) -> pd.DataFrame:
    """Standardize each gene across samples (mean 0, sd 1)."""
    sd = expr.std(axis=1).replace(0, 1)
    return expr.sub(expr.mean(axis=1), axis=0).div(sd, axis=0)
