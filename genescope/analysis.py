"""PCA, clustering and differential expression."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score, silhouette_score


def run_pca(z: pd.DataFrame, n_components: int = 10):
    """z is genes x samples (z-scored). Returns sample scores and explained variance."""
    if z.shape[0] < 2 or z.shape[1] < 3:
        raise ValueError("PCA needs at least two genes and three samples.")
    if not np.isfinite(z.to_numpy(dtype=float)).all():
        raise ValueError("PCA input must contain only finite values.")
    n = min(n_components, z.shape[1] - 1, z.shape[0])
    if n < 2:
        raise ValueError("PCA needs at least two components for the plots.")
    pca = PCA(n_components=n, random_state=0)
    scores = pca.fit_transform(z.T.values)
    cols = [f"PC{i + 1}" for i in range(n)]
    return pd.DataFrame(scores, index=z.columns, columns=cols), pca.explained_variance_ratio_


def choose_k(scores: pd.DataFrame, k_max: int = 8, n_pcs: int = 10):
    """Choose number of clusters by the best silhouette score."""
    if len(scores) < 3:
        raise ValueError("Silhouette-based clustering needs at least three samples.")
    if k_max < 2 or n_pcs < 1:
        raise ValueError("k_max must be at least 2 and n_pcs must be positive.")
    X = scores.iloc[:, :n_pcs].to_numpy(dtype=float)
    if X.shape[1] == 0 or not np.isfinite(X).all():
        raise ValueError("Clustering input must contain finite principal components.")
    sil = {}
    for k in range(2, min(k_max, len(X) - 1) + 1):
        labels = KMeans(n_clusters=k, n_init=10, random_state=0).fit_predict(X)
        if 1 < len(np.unique(labels)) < len(X):
            sil[k] = float(silhouette_score(X, labels))
    if not sil:
        raise ValueError("No valid clustering could be scored for this dataset.")
    return max(sil, key=sil.get), sil


def cluster_samples(scores: pd.DataFrame, k: int, n_pcs: int = 10) -> pd.Series:
    if not 2 <= k < len(scores):
        raise ValueError("k must be at least 2 and smaller than the sample count.")
    X = scores.iloc[:, :n_pcs].to_numpy(dtype=float)
    if X.shape[1] == 0 or not np.isfinite(X).all():
        raise ValueError("Clustering input must contain finite principal components.")
    labels = KMeans(n_clusters=k, n_init=10, random_state=0).fit_predict(X)
    return pd.Series(labels, index=scores.index, name="cluster")


def agreement(clusters: pd.Series, groups: pd.Series) -> float:
    """Adjusted Rand Index: 1 = clusters match known groups, ~0 = no better than chance."""
    common = clusters.index.intersection(groups.index)
    return float(adjusted_rand_score(groups.loc[common], clusters.loc[common]))


def bh_fdr(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg false discovery rate correction."""
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(ranked, 0, 1)
    return out


def differential_expression(expr: pd.DataFrame, groups: pd.Series, a: str, b: str) -> pd.DataFrame:
    """Welch t-test per gene, group b vs group a, with FDR correction."""
    if a == b:
        raise ValueError("Differential expression needs two different groups.")
    groups = groups.reindex(expr.columns)
    ga_columns = groups[groups == a].index
    gb_columns = groups[groups == b].index
    if len(ga_columns) < 2 or len(gb_columns) < 2:
        raise ValueError("Differential expression needs at least two samples in each group.")
    ga = expr.loc[:, ga_columns]
    gb = expr.loc[:, gb_columns]
    t, p = stats.ttest_ind(gb.values, ga.values, axis=1, equal_var=False)
    res = pd.DataFrame({
        "gene": expr.index,
        "log2_fold_change": gb.mean(axis=1).values - ga.mean(axis=1).values,
        "t_stat": t,
        "p_value": p,
    }).dropna()
    res["fdr"] = bh_fdr(res["p_value"].values)
    return res.sort_values("p_value").reset_index(drop=True)
