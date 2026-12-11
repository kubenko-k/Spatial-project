# Donor-adjusted age differences in layer profiles

`edgeR.R` tests whether the shape of the expression profile across layers differs
between two age groups, after adjusting for each donor's baseline expression.
It is a standalone analysis step. The exploratory Python notebooks have not yet
been rerun against its corrected outputs.

## Model and interpretation

For each gene, the log expected count is modelled using:

- an offset for the TMM-adjusted library size;
- one intercept per donor;
- a shared natural cubic spline of layer position (`df = 3`);
- three age-group-by-spline interaction coefficients.

The joint quasi-likelihood F-test tests all three interaction coefficients at
once. Coefficients are selected by name, never by fixed column positions. Donors
are nested within age group: an additional age main effect would be confounded
with the donor intercepts and is deliberately omitted. The reference group is
the alphabetically first condition label; it is recorded in `analysis_info.txt`.
Swapping the group reference changes the parameterization, not the joint null.

A significant result means the **layer profiles differ between age groups**.
It is not a test of overall age-associated expression, and it does not supply a
single interpretable up/down fold change. Any `logFC` columns describe spline
coefficients; do not use them as a signed age effect for preranked GSEA.

The original ordinal encoding is retained: L1-L6 are positions 1-6 and WM is 7.
WM is white matter, not a seventh cortical layer; fitting it on the same smooth
curve is an explicit assumption. To restrict the analysis to cortex, remove WM
from both input files before running. The spacing represents ordered categories,
not measured anatomical distance.

Donor intercepts adjust baseline differences. They do not model donor-specific
random slopes, and cannot separate age from a study/protocol-by-layer effect if
all neonatal samples and all adult samples come from different experiments.

## Inputs

Two CSV files are required. The first column is an identifier and is read as row
names. Counts columns and annotation row IDs must match exactly; annotation rows
are then reordered to match counts. Gene IDs must be unique.

`expr.csv`: **raw counts summed over spots**, genes by section-layer pseudobulks
(or already pooled donor-layer pseudobulks).

```csv
gene,L1_section_A,L2_section_A,L1_section_B
GENE1,120,190,135
GENE2,85,110,93
```

`annot.csv`: one row per count column. `donor_id`, `condition` and `layer` are
required; `sample_id` may be retained as an optional section identifier.

```csv
pseudobulk_id,donor_id,condition,layer,sample_id
L1_section_A,adult_1,adult,L1,section_A
L2_section_A,adult_1,adult,L2,section_A
L1_section_B,adult_1,adult,L1,section_B
```

These three rows illustrate the schema only; they are not enough to fit a model.
The script requires two age groups, at least two independent donors per group,
at least four distinct layer positions per group, at least two positions per
donor, a full-rank design and positive residual degrees of freedom.

Use globally unique donor IDs: a donor cannot belong to both age groups. Do not
assume that every `sample_id` is a separate donor. The original script mapped
sections 151507-151510 to one donor, 151669-151672 to another, and 151673-151676 to
a third. Verify this against the source metadata and explicitly supply donor IDs
for **both** age groups. The revised script does not infer donor identity.

Repeated sections for the same donor and layer are summed into one library. This
prevents treating these sections as independent biological replicates. The full
input-to-pooled-library mapping is saved for inspection. Pooling assumes sections
are technical samples of the same donor/layer and are suitable for combination;
if sections represent different brain regions or experimental treatments, do not
combine them with this script.

### Raw counts versus exploratory expression

The existing `Data_exploration.ipynb` uses `.X.mean(axis=0)` to create its expression
profiles, then normalizes/log-transforms them for exploration. **Those matrices
must not be passed directly to this edgeR script.** Create the DE input separately
from the raw spot-count matrix, before normalization or centering, using sums for
each section/layer. With a raw-count AnnData object and a boolean spot mask:

```python
summed_counts = np.asarray(raw_counts_adata[spot_mask].X.sum(axis=0)).ravel()
```

Confirm that `.X` actually contains raw counts, or select the documented raw-count
layer first. Merely switching `mean` to `sum` on normalized data is not sufficient.
The script rejects negative, nonfinite and fractional entries, but integer-valued
input alone cannot prove that counts are raw. No rounding of means is appropriate.

## Installation and run

The supplied environment pins the R and analysis-package versions used for
synthetic validation (it is not a full transitive dependency lock):

```bash
conda env create -f Difexpr/environment.yml
conda activate spatial-edger
```

Alternatively, install into an existing compatible R environment:

Use R with edgeR >= 4.0.0 (the modern `legacy = FALSE` QL method) and `statmod`.
Install dependencies once in R; the analysis itself does not install packages:

```r
install.packages("BiocManager")
BiocManager::install(c("edgeR", "statmod"), update = FALSE, ask = FALSE)
```

From the repository root:

```bash
Rscript Difexpr/edgeR.R /path/to/expr.csv /path/to/annot.csv results/edger
```

Use a new output directory for each analysis; files with the same names are
replaced on rerun. Inputs are never modified.

Low-expression genes are filtered with `filterByExpr(y, design = design)` and its
default count thresholds. This replaces the old permissive `min.count = 0.1`
filter. TMM normalization is followed by robust dispersion estimation and robust
QL fitting. Significance is defined by **Benjamini-Hochberg FDR < 0.05**, replacing
the old raw-p-value cutoff. These changes, raw-count input and donor-layer pooling
can change the gene list; rerun downstream analyses before reporting new results.

## Outputs

| File | Contents |
| --- | --- |
| `edgeR_age_sampleid.csv` | All tested genes, explicit `gene` column, QL statistics, raw p-values and BH FDR |
| `sig_edger.csv` | Subset with FDR < 0.05, readable by the notebooks' `edge_r.gene` lookup |
| `gene_filter.csv` | Input genes and whether they passed filtering |
| `design_matrix.csv` | Exact fitted design, including the three tested interaction columns |
| `samples_used.csv` | Pooled donor/layer metadata and effective-library-size components |
| `pseudobulk_mapping.csv` | Mapping of input section-layer columns to pooled donor-layer libraries |
| `model.rds` | DGEList, fitted model, test and spline basis for inspection |
| `diagnostics.pdf` | MDS, biological coefficient of variation and QL dispersion plots |
| `analysis_info.txt` | Test definition, group reference, assumptions, counts and R session/package versions |

Downstream notebooks still need their data paths set to these outputs. Do not
reuse old significant-gene lists, cluster assignments or enrichment results with
new results without rerunning the corresponding steps.

## Validation

Run the regression checks from the repository root:

```bash
Rscript tests/test_edger.R
```

Tests use synthetic data to check identifier alignment, invalid-input rejection,
section pooling, donor nuisance effects, the interaction hypothesis, and a full
edgeR run. Synthetic validation is not a rerun of the original biological data.

Method reference: [edgeR User's Guide](https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf),
sections on QL tests, blocking, and comparisons between and within subjects.
