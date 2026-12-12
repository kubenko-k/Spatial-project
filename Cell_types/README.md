# Cell-type specificity

Run `python -m spatial.run demo` from the repository root after installing the [Python and R environments](../README.md). Open [the notebook](Copy_of_Cell_types.ipynb). The mock reference includes deliberately ineligible cells to test joint age and region selection.

## Optional reference analysis

Supply an independently authorised, quality-controlled H5AD with unique human gene **symbols** in `var_names`. The observation table must contain `age_range`, `region_broad` and a cell-type field such as `lineage`. Harmonise labels explicitly. Check that the selected assay holds raw counts.

Run locally in Python after a completed local clustering run. Replace the illustrative paths and labels with verified values from the reference metadata.

```python
from pathlib import Path
from spatial.reference import cell_enrichment

folder = Path("results/local/run1")
table = cell_enrichment(
    folder,
    Path("/path/to/reference.h5ad"),
    ages=["replace_with_verified_age_label"],
    region="FC",
    cell_key="lineage",
    assay="counts",
    name="ref1",
)
```

Use a distinct `name` for each reference to avoid replacing previous files. Set `SPATIAL_RUN=results/local/run1` and `SPATIAL_REFERENCE=ref1` before starting Jupyter. Read `ref1_reference_coverage.csv` to verify the retained observations.

The [reference code](../spatial/reference.py) applies both filters together, removes empty cells and genes detected in fewer than two cells, normalizes to 10,000 counts per cell and applies log1p. A one-vs-rest logistic regression ranks genes by coefficient for each cell type. Weighted preranked GSEA tests clusters with at least four matching genes. Q-values apply within each cell-type ranking. These are exploratory associations subject to cell composition, donor and protocol effects in the reference.
