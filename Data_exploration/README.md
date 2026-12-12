# From sections to donors

Run `python -m spatial.run adult` from the repository root for the public [notebook](Data_exploration.ipynb). The loader checks row and column identifiers, gene count, layer vocabulary, donor and section counts and the source checksum. Inspect `sections_per_layer.csv` before reading any plots. Each value is the number of contributing sections. `annot.csv` preserves the adult position and replicate labels from spatialLIBD.

The exploratory analysis sums count vectors by donor and layer, computes log₂(CPM + 1), then subtracts the donor mean for each gene over layers shared by every donor. For the adult example the baseline spans L3–L6 and WM. Layer means weight available donors equally. PCA uses the centred profiles. The edgeR model separately reads the untransformed sums in `expr.csv`.

## Optional local comparison

Use only in an environment authorised for both datasets. No real neonatal H5AD is distributed. Review the data dictionary and harmonise both cohorts before running.

| Input | Required information |
| --- | --- |
| H5AD observations | One row per retained spot. `sample_id` identifies a section. `label` is L1–L6 or WM. L6a and L6b are combined into L6. Resolve missing or unassigned labels before use. |
| H5AD variables | Unique unversioned human Ensembl gene IDs in `var_names`. Confirm compatible annotation releases. |
| Count assay | Explicitly specify a raw count layer, or `X` if documented as raw. Integer checks cannot establish assay provenance. |
| Donor CSV | Columns `sample_id,donor_id` with one row per section. Repeat a donor ID for sections from the same person. Use distinct pseudonyms across studies. |

After [installing Python and R](../README.md), replace the paths below with approved local paths.

```bash
python -m spatial.run local \
  --spots /path/to/retained_spots.h5ad \
  --donors /path/to/section_map.csv \
  --assay counts \
  --output results/local/run1
```

Use `--gmt /path/to/library.gmt` for local gene set analysis. The adult object must be cached for an offline run. Inside the checkout, local runs write only under `results/local/`. An output directory outside the checkout is also supported. Use an authorised location for all metadata, diagnostic plots and model objects.

Counts are summed by section and layer, then aligned on the Ensembl intersection. The adult layer object was prefiltered. Review the shared gene count and possible selection bias. The model requires at least two donors per group, at least four distinct layer positions per group and a full-rank design. Verify that sampling positions can reasonably be pooled within donors. WM is included as an ordered position by default. Assess sensitivity to its exclusion using the [standalone R analysis](../Difexpr/README.md).
