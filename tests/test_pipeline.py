import numpy as np
import pandas as pd
import pytest
from genescope.synthetic import make_synthetic
from genescope import analysis, preprocess
from genescope.pipeline import run


def test_bh_fdr_monotone():
    p = np.array([0.001, 0.01, 0.02, 0.5])
    q = analysis.bh_fdr(p)
    assert (q >= p).all() and q.max() <= 1


def test_clean_handles_missing_and_log():
    expr, _, _ = make_synthetic()
    expr = (2 ** expr) * 10
    expr.iloc[0, 0] = np.nan
    cleaned, rep = preprocess.clean(expr)
    assert rep["log2_applied"] and rep["missing_values"] == 1
    assert not cleaned.isna().any().any()


def test_pipeline_recovers_known_signal(tmp_path):
    expr, groups, truth = make_synthetic()
    summary, de = run(expr, groups, str(tmp_path))
    assert summary["cluster_vs_group_ARI"] > 0.8
    top = set(de["gene"][:150])
    assert len(top & truth) / 150 > 0.7
    assert (tmp_path / "figures" / "heatmap.png").exists()


def test_pca_rejects_too_few_samples():
    z = pd.DataFrame([[1, 2], [2, 3]], index=["g1", "g2"], columns=["s1", "s2"])
    with pytest.raises(ValueError, match="three samples"):
        analysis.run_pca(z)


def test_differential_expression_rejects_small_groups():
    expr = pd.DataFrame([[1.0, 2.0, 3.0]], index=["g1"], columns=["s1", "s2", "s3"])
    groups = pd.Series(["control", "control", "disease"], index=expr.columns)
    with pytest.raises(ValueError, match="two samples in each group"):
        analysis.differential_expression(expr, groups, "control", "disease")
