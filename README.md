# Spatial gene expression across human cortical layers

How do gene expression profiles vary from layer 1 to white matter in adult dorsolateral prefrontal cortex (DLPFC)? This project uses Python to aggregate counts, inspect donor coverage, cluster profiles and test functional enrichment. A separate R/edgeR model asks whether profiles differ between two groups when both are available.

![Adult DLPFC PCA and layer expression of seven selected genes, with two donors for L1 and L2 and three for all other layers](docs/adult_overview.png)

**Public example.** Each point represents one donor and one layer. RELN has its highest mean centred expression in L1, while MBP and MOG peak in white matter. L1 and L2 have fewer donors, so the donor composition changes across the plot. These are descriptive patterns from three adults. The figure contains no age comparison.

## Run the public example

Use Python 3.12 from the repository root. R is optional for the adult example.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m spatial.run adult --go
```

Open `results/adult/overview.png` and `results/adult/clusters.png`. For interactive analysis, select this Python environment in your notebook editor and run [data exploration](Data_exploration/Data_exploration.ipynb) followed by [clustering and enrichment](Clustering/EdgeR.ipynb). The notebooks read the generated files. Use a fresh `--output` directory for a repeat run and set `SPATIAL_RUN` to that directory before opening Jupyter.

| Mode | Input | What it demonstrates |
| --- | --- | --- |
| `adult` | Public spatialLIBD layer counts | Donor coverage, PCA, layer profiles, spectral clustering and optional local overrepresentation tests |
| `demo` | Generated counts, gene sets and cell reference | Two-group edgeR, clustering, gene set tests and cell-type analysis without downloads |
| `local` | Adult counts and a separately authorised neonatal dataset | A donor-adjusted comparison subject to cohort compatibility checks |

## Data and provenance

The adult source is [Maynard et al., Nature Neuroscience (2021)](https://doi.org/10.1038/s41593-020-00787-0), *Transcriptome-scale spatial gene expression in the human dorsolateral prefrontal cortex*. The [loader](spatial/inputs.py) downloads the authors' `sce_layer` object using the fallback URL in [spatialLIBD](https://github.com/bioc/spatialLIBD/blob/devel/R/fetch_data.R) and verifies its SHA-256 before parsing. See the [package documentation](https://research.libd.org/spatialLIBD/reference/fetch_data.html).

- The `counts` assay contains section-by-layer sums for 22,331 retained genes in 76 libraries. This processed object does not support repeating spot-level QC.
- The 12 sections come from three donors. Pooling yields 19 observed donor–layer pairs. One donor lacks L1 and L2. Missing pairs remain absent.
- `--go` downloads the GO Biological Process 2023 GMT from [Enrichr](https://maayanlab.cloud/Enrichr/#libraries). Genes are matched locally. Omit the flag to skip enrichment or specify `--gmt path/to/library.gmt`. Downloads are cached under `data/cache`. The run records the GMT checksum.

The default eight-cluster run on the adult data included one singleton. The other seven clusters were eligible for overrepresentation testing. **No term–cluster pair passed BH FDR < 0.05** across 3,017 tests in the checked run. The GMT SHA-256 was `4be7e1b5ed62ab3a8a4837743fa8c9520fc572c5d28dcad8478ed136189908b9`. Results depend on gene selection, the number of clusters and the gene set version. See [methods and sensitivity checks](Clustering/README.md).

## Run the two-group demonstration

Install [the R environment](Difexpr/environment.yml) and activate the Python environment created above. Both `Rscript` and the Python interpreter must be available in the same shell.

```bash
conda env create -f Difexpr/environment.yml
conda activate spatial-edger
source .venv/bin/activate
python -m spatial.run demo
python -m unittest discover -s tests -v
Rscript tests/test_edger.R
```

The demonstration uses six fictional donors and 600 invented genes. Inspect `results/demo/edger/` and the [cell-type notebook](Cell_types/Copy_of_Cell_types.ipynb). Set `SPATIAL_RUN=results/demo` to view this example in the first two notebooks. The optional adult integration test runs when the verified input has been cached.

## Local analysis and data sharing

The neonatal data and single-cell references are external inputs. No original neonatal results have been reproduced here. Only use data and outputs you are authorised to process and share. Keep restricted inputs outside the checkout. Generated files under `results/` and downloads under `data/` are ignored by Git. Notebook outputs and images can still contain sensitive information. Clear outputs and check staged changes before sharing.

- [Prepare local counts and donor metadata](Data_exploration/README.md).
- [Review the edgeR model and assumptions](Difexpr/README.md).
- [Run cell-type enrichment with a separate reference](Cell_types/README.md).

The model tests group differences in the **shape** of layer profiles. Donor adjustment cannot distinguish age from study-specific layer effects when each age group comes from a different study. Check tissue sampling, annotation, chemistry, gene filtering and pooling assumptions before interpreting a local run.
