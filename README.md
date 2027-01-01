# GeneScope AI

GeneScope is an exploratory gene-expression analysis project for public datasets and user-provided CSV files. It performs preprocessing, PCA, sample clustering, and differential-expression tests with Benjamini-Hochberg correction.

> research and learning project, not a diagnostic tool. Results are not clinical findings and must not be used for diagnosis or treatment.

## Run locally

Use Python 3.10 or newer.

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -m genescope.pipeline --synthetic --out results/demo
python -m pytest -q
```

For a GEO Series, the first run downloads the public dataset through GEOparse:

```powershell
python -m genescope.pipeline --gse GSE2034 --out results/gse2034
```

GeneScope prints the available metadata columns and its automatically selected group column. Check the GEO record and the printed labels before interpreting results. You can select a column explicitly with `--label-column`. The pipeline also accepts an expression CSV with genes in rows and samples in columns, plus an optional labels CSV.

Open [`notebooks/GeneScope_AI.ipynb`](notebooks/GeneScope_AI.ipynb) in Colab for a guided walkthrough.

## Included GSE2034 output snapshot

This archive's saved output uses 286 samples and retains 6,619 of 13,238 genes after preprocessing. Its selected metadata groups contain 217 and 69 samples. The two-cluster solution has a silhouette score of 0.204; its adjusted Rand index against the selected labels is **-0.035**, so the clusters do not reproduce those labels. The Welch tests report 214 genes below FDR 0.05 for the saved group comparison.

The group column name was not recorded with this snapshot. Confirm the intended clinical metadata field before relying on its differential-expression table. These are exploratory associations, not a relapse prediction or evidence that any gene causes an outcome.

![PCA of the included GSE2034 run](results/figures/pca_plot.png)

![Clusters and selected metadata groups](results/figures/cluster_plot.png)

Additional figures and the full ranked table are in [`results/`](results/).

## Validation and limitations

The synthetic-data test checks recovery of known planted signal (adjusted Rand index above 0.8 and at least 70% of the planted genes in the top 150). This validates code behavior on a controlled example, not biological findings.

- Clustering is unsupervised. The selected metadata labels are used afterward to calculate agreement.
- Group detection is heuristic; inspect the chosen column and group sizes.
- Batch effects and other confounders can explain apparent differences.
- Probe-to-gene mapping is best-effort and keeps the highest-mean probe for each gene.
- A small p-value does not establish causality, clinical value, or reproducibility.

The 65 MB GEO archive is intentionally not included. GEOparse downloads it when you run the GEO example. Cite the original study and check the [NCBI GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE2034) if you reuse the data.

## License

MIT.
