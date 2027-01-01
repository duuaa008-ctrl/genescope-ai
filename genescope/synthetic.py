"""Synthetic expression data with a known answer, for testing and offline demos."""
import numpy as np
import pandas as pd


def make_synthetic(n_genes=2000, n_per_group=30, n_diff=150, effect=1.6, seed=0):
    rng = np.random.default_rng(seed)
    genes = [f"GENE{i:04d}" for i in range(n_genes)]
    samples = [f"S{i:03d}" for i in range(2 * n_per_group)]
    base = rng.normal(8, 2, size=(n_genes, 1))
    data = base + rng.normal(0, 0.8, size=(n_genes, 2 * n_per_group))
    diff_idx = rng.choice(n_genes, n_diff, replace=False)
    data[np.ix_(diff_idx, range(n_per_group, 2 * n_per_group))] += rng.choice([-1, 1], n_diff)[:, None] * effect
    expr = pd.DataFrame(data, index=genes, columns=samples)
    groups = pd.Series(["control"] * n_per_group + ["disease"] * n_per_group, index=samples, name="group")
    return expr, groups, {genes[i] for i in diff_idx}
