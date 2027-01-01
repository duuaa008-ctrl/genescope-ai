import pandas as pd
import pytest

from genescope.data import metadata_column_report, pick_label_column, validate_label_column


def test_metadata_report_counts_missing_values():
    meta = pd.DataFrame({"relapse": ["yes", "no", None], "title": ["a", "b", "c"]})
    report = metadata_column_report(meta)
    assert report["relapse"] == {"yes": 1, "no": 1, "<missing>": 1}


def test_pick_label_column_prefers_clinical_hint():
    meta = pd.DataFrame({
        "title": [f"sample {i}" for i in range(8)],
        "relapse_status": ["yes"] * 4 + ["no"] * 4,
        "batch": ["a"] * 4 + ["b"] * 4,
    })
    assert pick_label_column(meta) == "relapse_status"


def test_validate_label_column_returns_exact_series():
    meta = pd.DataFrame({"relapse": [0, 1]}, index=["s1", "s2"])
    assert validate_label_column(meta, "relapse").tolist() == [0, 1]


def test_validate_label_column_reports_available_columns():
    meta = pd.DataFrame({"status": ["a", "b"]})
    with pytest.raises(KeyError, match="Available columns"):
        validate_label_column(meta, "missing")
