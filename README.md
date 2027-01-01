# GeneScope AI

GeneScope is an exploratory gene-expression analysis project for public datasets and user-provided CSV files. It performs preprocessing, PCA, sample clustering, and differential-expression tests with Benjamini-Hochberg correction.

> Research and learning project, not a diagnostic tool. Results are not clinical findings and must not be used for diagnosis or treatment.

## Run locally

Use Python 3.10 or newer.

```bash
python -m venv .venv
python -m pip install -r requirements.txt
python -m genescope.pipeline --synthetic --out results/demo
python -m pytest -q
```

For a GEO Series, inspect available sample metadata before choosing labels:

```bash
python -m genescope.pipeline --gse GSE2034 --list-columns
python -m genescope.pipeline --gse GSE2034 --label-column "EXACT COLUMN NAME" --out results/gse2034
```

The column-list command prints the actual fields and observed values from GEO sample characteristics. It does not silently assume that those fields include a separate patient-level clinical outcome table. The selected label column is recorded in `summary.json`; group sizes and analysis metrics are also recorded. You can alternatively provide an expression CSV (genes in rows, samples in columns) and a labels CSV.

Open [`notebooks/GeneScope_AI.ipynb`](notebooks/GeneScope_AI.ipynb) in Colab for a guided walkthrough.

## Included GSE2034 output snapshot

The currently committed historical output used 286 samples and retained 6,619 of 13,238 genes after preprocessing. Its automatically selected groups were 217 and 69 samples, not the 180 relapse-free and 106 distant-metastasis groups described in the GEO series summary. The old silhouette score was 0.204, adjusted Rand index was -0.035, and 214 genes were below FDR 0.05 for that old comparison.

**These historical numbers are not a validated relapse/metastasis analysis.** They are retained only as a record of the previous exploratory run. Do not interpret its differential-expression table as an outcome analysis. A valid clinical-label analysis requires the correct patient-level clinical outcome table to be joined to expression samples by their GSM accession identifiers, with the source, outcome definition, missing follow-up handling, and final group sizes documented.

The GEO series summary reports 180 relapse-free and 106 patients who developed distant metastasis. The GEO sample-characteristics fields parsed by this project may not contain those clinical outcomes. If the clinical table is not present in the downloaded GEO sample metadata, obtain and document it separately before running the outcome comparison. See the [NCBI GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE2034).

![PCA of the historical GSE2034 run](results/figures/pca_plot.png)

![Clusters and selected metadata groups](results/figures/cluster_plot.png)

Additional figures and the full ranked table are in [`results/`](results/).

## Validation and limitations

The synthetic-data test checks recovery of known planted signal (adjusted Rand index above 0.8 and at least 70% of the planted genes in the top 150). This validates code behavior on a controlled example, not biological findings.

- Clustering is unsupervised. Selected metadata labels are used afterward to calculate agreement.
- A heuristic label suggestion is not proof that a field represents a clinical outcome.
- Batch effects and other confounders can explain apparent differences.
- Probe-to-gene mapping is best-effort and keeps the highest-mean probe for each gene.
- A small p-value does not establish causality, clinical value, or reproducibility.

The 65 MB GEO archive is intentionally not included. GEOparse downloads it when you run the GEO example. Cite the original study and check the [NCBI GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE2034) if you reuse the data.

## License

MIT.
