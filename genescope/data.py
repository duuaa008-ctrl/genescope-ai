"""Load gene-expression data from NCBI GEO (or a CSV) and inspect sample metadata."""
from __future__ import annotations

import re

import pandas as pd

LABEL_HINTS = (
    "disease", "status", "group", "condition", "tissue", "type", "cancer",
    "tumor", "treatment", "phenotype", "response", "estrogen", "receptor",
    "relapse", "metastasis", "subtype",
)


def load_geo(accession: str, destdir: str = "data"):
    """Return expression (genes x samples), metadata (samples x fields), and GEO info.

    GEO characteristics are not guaranteed to include the study's full clinical
    outcome table. Inspect metadata columns and confirm the source of any labels.
    """
    import GEOparse

    gse = GEOparse.get_GEO(geo=accession, destdir=destdir, silent=True)
    expr = gse.pivot_samples("VALUE").astype(float)

    rows = {}
    for name, gsm in gse.gsms.items():
        chars = {}
        for item in gsm.metadata.get("characteristics_ch1", []):
            if ":" in item:
                key, val = item.split(":", 1)
                chars[key.strip().lower()] = val.strip()
        chars["title"] = " ".join(gsm.metadata.get("title", []))
        rows[name] = chars
    meta = pd.DataFrame(rows).T
    expr = probes_to_genes(expr, gse)
    info = {
        "accession": accession,
        "title": " ".join(gse.metadata.get("title", [])),
        "summary": " ".join(gse.metadata.get("summary", []))[:600],
    }
    return expr, meta, info


def probes_to_genes(expr: pd.DataFrame, gse) -> pd.DataFrame:
    """Best-effort probe-to-symbol mapping; retain the highest-mean probe per gene."""
    for gpl in gse.gpls.values():
        table = gpl.table
        col = next((c for c in table.columns if re.search(r"gene.?symbol", str(c), re.I)), None)
        if col is None or "ID" not in table.columns:
            continue
        mapping = table.set_index("ID")[col].astype(str).str.split(r" /// | // ", regex=True).str[0]
        mapping = mapping[~mapping.isin(["nan", "", "---"])]
        sub = expr.loc[expr.index.intersection(mapping.index)].copy()
        sub["gene"] = mapping.loc[sub.index].values
        sub["_mean"] = sub.drop(columns="gene").mean(axis=1)
        sub = sub.sort_values("_mean", ascending=False).drop_duplicates("gene")
        return sub.set_index("gene").drop(columns="_mean")
    return expr


def metadata_column_report(meta: pd.DataFrame) -> dict:
    """Describe available metadata fields and their observed value counts."""
    report = {}
    for column in meta.columns:
        counts = meta[column].fillna("<missing>").astype(str).value_counts(dropna=False)
        report[str(column)] = {str(k): int(v) for k, v in counts.items()}
    return report


def pick_label_column(meta: pd.DataFrame, min_per_group: int = 3):
    """Suggest a plausible low-cardinality field; never treat this as clinical validation."""
    best, best_score = None, -1
    for col in meta.columns:
        if col == "title":
            continue
        counts = meta[col].dropna().astype(str).value_counts()
        if not (2 <= len(counts) <= 6) or counts.min() < min_per_group:
            continue
        score = 1 + sum(h in str(col).lower() for h in LABEL_HINTS)
        if score > best_score:
            best, best_score = col, score
    return best


def validate_label_column(meta: pd.DataFrame, column: str) -> pd.Series:
    """Return a selected metadata field, raising a useful error if it is absent."""
    if column not in meta.columns:
        raise KeyError(f"Unknown label column {column!r}. Available columns: {list(meta.columns)}")
    return meta[column]


def load_csv(path: str) -> pd.DataFrame:
    """CSV with genes as rows, samples as columns, first column = gene names."""
    return pd.read_csv(path, index_col=0)
