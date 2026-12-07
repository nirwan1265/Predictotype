# Genomic prediction with machine learning and deep learning

Reusable R functions and worked examples for predicting continuous traits from
genetic markers. This repository grew from sorghum environmental-trait experiments
and now includes completed maize and wheat benchmarks with explicit sample splits,
training-derived preprocessing, and reproducible model comparisons.

**Current results:** all-marker rrBLUP has the best average test performance on
maize flowering time; radial support-vector regression (SVR) leads on wheat
standardized grain yield in environment 1. These are **fixed-setting exploratory
benchmarks**, not a claim that one method is universally best.

![Five-split maize and wheat prediction comparison](docs/figures/benchmark_comparison.png)

Dots show mean held-out Pearson correlation; lines show **±1 descriptive SD**.
The five 80/20 holdouts overlap, so these are not confidence intervals or five-fold
cross-validation. All methods within a dataset use the same outer sample splits.
[PDF figure](docs/figures/benchmark_comparison.pdf) ·
[Summary data](docs/results/benchmark_summary.csv) ·
[Per-split data](docs/results/benchmark_splits.csv)

## Two completed examples

| Dataset | Outcome | Samples per split | Marker inputs |
|---|---|---|---|
| TASSEL maize panel | Days to pollination (`dpoll`) | 220 train / 56 test | 3,093 starting SNPs; 48 invalid-marker exclusions; 2,515–2,532 SNPs after training QC |
| BGLR wheat | Standardized grain yield, environment 1 | 479 train / 120 test | 1,279 starting 0/1 DArT markers; retain training-variable usable markers |

The maize input has 281 genotyped lines; 276 have aligned, observed `dpoll` values.
Missing outcomes are excluded, not imputed for evaluation. Wheat includes 599
lines and is already imputed in the distributed dataset. DArT presence/absence
markers are not ordinary diploid SNP dosages.

Sources: [TASSEL tutorial data](https://tassel.maizegenetics.net/user_manual/appendix/tasseltutorialdatasets/)
and [BGLR dataset documentation](https://cloud.r-project.org/web/packages/BGLR/refman/BGLR.html).

### Maize: all QC-passing SNPs

| Model | Test correlation (mean ± SD) ↑ | RMSE (mean) ↓ | MAE (mean) ↓ |
|---|---:|---:|---:|
| **rrBLUP** | 0.738 ± 0.053 | 4.045 | 3.261 |
| LSTM (one timestep) | 0.679 ± 0.037 | 4.459 | 3.481 |
| Elastic net | 0.663 ± 0.043 | 4.481 | 3.566 |
| XGBoost | 0.669 ± 0.062 | 4.500 | 3.505 |
| LASSO | 0.654 ± 0.041 | 4.561 | 3.586 |
| DNN | 0.648 ± 0.072 | 4.631 | 3.598 |
| Random forest | 0.702 ± 0.066 | 4.679 | 3.613 |
| CNN | 0.531 ± 0.106 | 5.304 | 4.123 |
| SVR (radial) | 0.666 ± 0.067 | 5.358 | 4.143 |

### Wheat: all usable DArT markers

| Model | Test correlation (mean ± SD) ↑ | RMSE (mean) ↓ | MAE (mean) ↓ |
|---|---:|---:|---:|
| **SVR (radial)** | 0.571 ± 0.077 | 0.810 | 0.636 |
| Random forest | 0.542 ± 0.087 | 0.825 | 0.648 |
| XGBoost | 0.524 ± 0.076 | 0.833 | 0.657 |
| rrBLUP | 0.494 ± 0.059 | 0.853 | 0.677 |
| LSTM (one timestep) | 0.484 ± 0.065 | 0.864 | 0.683 |
| DNN | 0.473 ± 0.096 | 0.873 | 0.686 |
| Elastic net | 0.431 ± 0.076 | 0.885 | 0.702 |
| CNN | 0.362 ± 0.122 | 0.931 | 0.738 |

All displayed model/dataset combinations completed all five splits. Wheat LASSO
was run as an initial single-split check only, so it is excluded from this
five-split table and figure. Wheat and maize have different outcome scales;
**their RMSE/MAE values should not be compared directly**.

### Did GWAS preselection help on maize?

A separate experiment reran rrBLUP mixed-model GWAS **within each training split**,
using three training-derived PCs and kinship, and selected raw `p < 0.05` SNPs.
The 113–127 retained SNPs (mean 121) performed worse than all QC-passing SNPs
on every split for both rrBLUP and LASSO by correlation and RMSE.

| Model | All-marker mean correlation | GWAS-selected mean correlation | All-marker mean RMSE | GWAS-selected mean RMSE |
|---|---:|---:|---:|---:|
| rrBLUP | 0.738 | 0.590 | 4.045 | 4.862 |
| LASSO | 0.654 | 0.590 | 4.561 | 4.857 |

This is evidence about this particular prediction filter, not a rejection of
GWAS. Raw p < 0.05 is a screening threshold, not genome-wide significance.

## Algorithms benchmarked

| Method | R backend | Settings/design used |
|---|---|---|
| rrBLUP | `rrBLUP` | Centered marker ridge regression |
| LASSO | `glmnet` | alpha=1; lambda.min from five-fold CV inside training; maize five-split benchmark |
| Elastic net | `glmnet` | alpha=0.5; training-only five-fold lambda CV |
| Random forest | `ranger` | 500 trees; remaining regression defaults; one thread |
| XGBoost | `xgboost` | Squared-error objective; 500 rounds; depth 3; learning rate 0.01; one thread |
| SVR | `e1071` | Radial epsilon-regression; default kernel controls; training-derived input scaling |
| DNN | `keras3` | Dense 256/128/64/32, ReLU, dropout 0.1; L2=0.001 on first two layers |
| CNN | `keras3` | Conv1D filters 32/16/8; kernels 14/10/8; pooled features, dense 64/32 |
| LSTM / RNN | `keras3` | One timestep containing all marker features; LSTM 64, dense 32, linear output |

Neural models use Adamax (learning rate 0.001), batch size 32, at most 100 epochs,
and early stopping with patience 15 and best-weight restoration. They reserve
20% of outer training for validation: **176 fitting + 44 validation** for maize,
**384 fitting + 95 validation** for wheat. Classical models fit all outer-training
samples; no full-training neural refit follows epoch selection.

**Architecture limits:** the maize CNN uses separate chromosome branches. Wheat
has no supplied genomic map, so its CNN explicitly convolves over the supplied
column order; it does not establish physical genomic neighborhoods. The RNN is
a single-step gated-vector model, not recurrence over SNP positions. Neither
architecture uses attention heads.

Also implemented, but **not included in these completed five-split benchmarks**:
gradient boosting via `gbm`, Bayesian ridge/LASSO via `BGLR`, and a DNN+RNN hybrid.
These Bayesian methods are not BayesR. Historical `src/BayesR.R` is unfinished
and is not evidence of a completed BayesR benchmark.

## Preprocessing and evaluation

1. Read marker calls with an explicit encoding and align samples by ID.
2. Treat documented missing calls as `NA`, never automatically as reference.
   In maize, exclude and report 48 markers whose calls conflict with their
   declared alleles; do not guess a strand correction or alternate genotype.
3. Split samples 80/20 with seeds **123–127**. Within training, remove constant,
   insufficiently observed, or excessively missing markers. Maize additionally
   uses MAF ≥0.05; wheat DArT does not use this diploid SNP filter.
4. Learn marker means and scaling from training samples and apply those same
   values to test data. Full-marker comparisons do not use phenotype-based
   feature selection. The separate GWAS experiment uses only training outcomes.
5. Evaluate each method on matching test samples. Save predictions, marker order,
   QC, settings, sample IDs, and software versions; failures remain visible.

The five splits are repeated random holdouts, **not independent replicates**.
Means/SDs describe these runs; no formal significance or universal superiority
is claimed. The test splits were reused while exploring model families, so a
new final test set or nested validation is needed for model-selection claims.
Neural stopping and glmnet tuning happen after outer-training preprocessing;
their internal validation scores are tuning aids, not independently preprocessed
accuracy estimates. Random splitting can share relatives/population structure
between sets; group-based holdouts address a different, harder transfer task.

The user executed the preprocessing checks, rrBLUP adapter check and benchmark
scripts. The published numbers were collected from saved summaries and per-split
outputs; duplicated rrBLUP baselines were checked for agreement. The assistant
rendered the figure from saved CSVs without rerunning training or GWAS.

## Run the examples

Open this repository as the R working directory. The functions are sourceable R
files, not an installed R package.

```r
packages <- c("BGLR", "rrBLUP", "glmnet", "ranger", "xgboost", "e1071")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)
source("tests/check_preprocessing.R")
source("tests/check_rrblup.R")  # fits two tiny models for an adapter check
```

**Maize:** obtain `mdp_genotype.hmp.txt` and `mdp_traits.txt` from TASSEL, then:

```r
Sys.setenv(MAIZE_DATA_DIR = "/path/to/maize_tassel")
source("examples/maize_five_splits.R")
# Use the output directory printed by that run:
Sys.setenv(MAIZE_BASELINE_DIR = "/path/to/maize-five-splits-YOUR-RUN")
source("examples/maize_ml_five_splits.R")
```

**Wheat:** the data are included in BGLR:

```r
source("examples/wheat_ml_five_splits.R")
Sys.setenv(WHEAT_BASELINE_DIR = "/path/to/wheat-ml-five-splits-YOUR-RUN")
```

Neural scripts require `keras3` plus a configured Python backend. See the
[full run guide](docs/RUN_GUIDE.md) for installation, each CNN/DNN/RNN command,
outputs and settings. Baseline-path defaults point to the original local runs;
**set the environment variables above for a fresh checkout**. Full fitted models
and raw run directories are kept locally rather than committed; compact benchmark
summaries and all per-split scores are included in `docs/results/`.

Regenerate only the figure (no model fitting):

```sh
Rscript scripts/plot_benchmarks.R
```

## Repository layout

- `R/`: shared preprocessing and model interfaces.
- `examples/`: user-run single-split and five-split experiments.
- `tests/`: preprocessing invariants and direct rrBLUP agreement check.
- `docs/results/`: curated benchmark metrics with original source-run identifiers.
- `docs/figures/`: PNG and PDF comparison figure.
- `scripts/plot_benchmarks.R`: reproducible figure generation.
- `src/`: historical exploratory scripts; use `R/` and `examples/` for the new workflow.
- `data/`: historical sorghum/GWAS and separate clinical files; the external
  sorghum genotype matrix is not included.

## Next dataset

A practical next step is **rice plant height**: the public C7AIR resource lists
7,098 SNPs for 544 Oryza accessions, with plant-height measurements for a subset.
The [Rice Diversity data page](https://www.ricediversity.org/data/) provides
S4 (genotypes plus phenotype subset), S3 (marker manifest), and S1 (ancestry and
subpopulation assignments). Actual usable sample counts must be checked after
matching observed phenotypes. This supports a manageable denser-marker example
and a later random-versus-subpopulation holdout comparison. It has not yet been
imported or benchmarked here.

For a larger step, the same site provides the 44K rice diversity panel with
413 accessions and 34 traits. Start with one measured trait and inspect IDs,
encoding, missingness and population structure before choosing splits.

## References

- [TASSEL tutorial panel](https://tassel.maizegenetics.net/user_manual/appendix/tasseltutorialdatasets/)
- [BGLR package and wheat data](https://cloud.r-project.org/web/packages/BGLR/refman/BGLR.html)
- [rrBLUP](https://cran.r-project.org/package=rrBLUP)
- [glmnet](https://cran.r-project.org/package=glmnet), [ranger](https://cran.r-project.org/package=ranger), [XGBoost](https://cran.r-project.org/package=xgboost), [e1071](https://cran.r-project.org/package=e1071)
- [Keras 3 for R](https://keras3.posit.co/)
- [GWAS-based feature selection and independent evaluation](https://pmc.ncbi.nlm.nih.gov/articles/PMC4476450/)
