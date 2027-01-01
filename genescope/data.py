"""Load gene-expression data from NCBI GEO (or a CSV) and detect sample groups."""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

LABEL_HINTS = ("disease", "status", "group", "condition", "tissue", "type", "cancer",
               "tumor", "treatment", "phenotype", "response", "estrogen", "receptor",
               "relapse", "metastasis", "subtype")


def load_geo(accession: str, destdir: str = "data"):
    """Download a GEO Series (e.g. 'GSE2034') and return (expression, metadata, info).

    expression: genes (or probes) x samples DataFrame
    metadata:   samples x characteristics DataFrame
    """
    import GEOparse  # imported lazily so the rest of the package works offline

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
    """Best-effort conversion of probe IDs to gene symbols (keeps highest-mean probe per gene)."""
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


def load_csv(path: str) -> pd.DataFrame:
    """CSV with genes as rows, samples as columns, first column = gene names."""
    return pd.read_csv(path, index_col=0)


def pick_label_column(meta: pd.DataFrame, min_per_group: int = 3):
    """Pick the metadata column that most plausibly defines sample groups."""
    best, best_score = None, -1
    for col in meta.columns:
        if col == "title":
            continue
        counts = meta[col].value_counts()
        if not (2 <= len(counts) <= 6) or counts.min() < min_per_group:
            continue
        score = 1 + sum(h in col for h in LABEL_HINTS)
        if score > best_score:
            best, best_score = col, score
    return best
