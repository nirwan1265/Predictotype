# Phenotype prediction with machine learning

This repository contains historical exploratory code in `src/`, sorghum
environmental-trait/GWAS data, saved results, and new reusable prediction
functions in `R/`. The old README described maize/SEED data; the historical
scripts primarily reference sorghum and an external genotype matrix.

The new functions are sourceable R code, not an installed R package yet.
No analysis runs when `R/preprocessing.R` or `R/models.R` is sourced.
Historical scripts are retained as-is, including existing local deletions.

## Quick start

Open the project in RStudio, with this directory as the working directory.
Install only the packages needed for your chosen model:

```r
install.packages(c("rrBLUP", "glmnet", "BGLR"))
source("R/preprocessing.R")
source("R/models.R")
```

First run the small preprocessing checks (no GWAS or model fitting):

```r
source("tests/check_preprocessing.R")
```

An optional tiny model-adapter check is `source("tests/check_rrblup.R")`.
It fits rrBLUP directly and through the wrapper and compares predictions.

Then choose a complete example; these scripts **do fit models**:

```r
source("examples/maize.R")  # local TASSEL data; all SNPs vs training-only GWAS
source("examples/wheat.R")  # BGLR wheat; all markers
```

For the requested five-split maize comparison, run:

```r
source("examples/maize_five_splits.R")
```

This uses seeds 123–127 for five repeated 80/20 holdouts, **not five-fold CV**.
It repeats training-only QC, imputation and GWAS for each split, keeping the
existing thresholds fixed. Both SNP strategies use the same test samples and
LASSO inner fold assignments within a split. Seed 123 repeats the previously
examined split; the other four provide additional comparisons.

The new `maize-five-splits-*` directory contains `per_split_metrics.csv`,
`summary.csv` (mean/SD and success counts), `paired_differences.csv`
(GWAS minus all SNPs), and test predictions. Each split also saves sample IDs,
preprocessing, selected markers, GWAS results and fitted classical models.
Baseline fits are saved before GWAS, and metrics are checkpointed as work
progresses. Failed fits or GWAS scans are explicitly reported; the script does
not change thresholds, silently substitute all SNPs, or retry until success.
The run records configuration, input checksums, function source and package
versions. The script has not been executed by the assistant.

For paired differences, positive correlation means GWAS selection did better;
negative RMSE/MAE means GWAS selection did better. Compare only matched successful
fits. Repeated test sets overlap, so the five results are not independent trials:
their SD is descriptive, not a standard error or confidence interval. Do not
pool repeated sample predictions as if they were independent observations.

### DNN versus rrBLUP on the saved five splits

In a fresh R session, install the R interface and its Python backend once:

```r
install.packages(c("keras3", "reticulate"))
keras3::install_keras(envname = "r-phenotype-keras", backend = "tensorflow")
```

Restart R after installation. Before loading any other Python-backed package:

```r
reticulate::use_virtualenv("r-phenotype-keras", required = TRUE)
library(keras3)
keras3::use_backend("tensorflow")
reticulate::py_config()
source("examples/maize_dnn_five_splits.R")
maize_dnn_five_splits$summary
```

No GPU is required. This uses `keras3`, not the legacy `keras` or `kerasR`
packages. If installation fails, resolve that first in a fresh session instead
of running the old `src/1.packages_installed.R` script. Official installation
instructions: https://keras3.posit.co/articles/getting_started.html .

The script defaults to the existing `maize-five-splits-13e382ff42a3e` directory.
For a different location, set `Sys.setenv(MAIZE_BASELINE_DIR = "/path/to/run")`
before sourcing it. It verifies saved IDs, outcomes and marker order, then loads
the original all-SNP matrices and rrBLUP predictions. It runs no GWAS and does
not refit rrBLUP or load the old LASSO model into the comparison.

Fixed DNN settings: 256/128/64/32 hidden units, ReLU, 0.1 dropout after the first
layer, L2=0.001 on the first two layers, Adamax learning rate 0.001, batch size
32, at most 100 epochs, early-stopping patience 15 with best weights restored.
There is one seeded initialization per outer split. Forty-four of each split's
220 training samples are reserved for early stopping; 176 update neural weights.
rrBLUP used all 220. There is no full-training DNN refit after epoch selection.
Outer-training imputation/scaling were fitted on those 220 samples, so the inner
validation score is a stopping aid, not an independently preprocessed evaluation.
The same 56 held-out test outcomes remain untouched until scoring.

Outputs go to a new `maize-dnn-five-splits-*` directory: per-split metrics,
mean/SD summary, paired DNN-minus-rrBLUP differences, and predictions. Each split
also saves the DNN as `model.keras`, training history, and R metadata containing
input scaling, target scaling, marker order and internal sample IDs. Completed
results are checkpointed, and training errors stop the run without silent retries.
No training or R execution was performed by the assistant while adding this
script. Treat these reused holdouts as exploratory comparisons, not a fresh final
test set for selecting and tuning architectures.

### CNN on the same saved five splits

After the same Keras setup (no new dependencies), run:

```r
source("examples/maize_cnn_five_splits.R")
maize_cnn_five_splits$summary
```

This reads the same saved all-SNP inputs and rrBLUP predictions as the DNN
comparison, checks the marker map before fitting, and trains only the CNN.
It neither reruns the DNN nor changes its architecture or existing results.
Output goes to a separate `maize-cnn-five-splits-*` directory with model files,
preprocessing/scaling metadata, histories, predictions and paired CNN-minus-rrBLUP
differences. The script has not been executed by the assistant.

The fixed CNN uses one branch per chromosome: Conv1D filters 32/16/8, kernel
sizes 14/10/8, strides 4/3/2, same padding, ReLU and 0.2 dropout after the first
convolution. Global-average-pooled chromosome features feed dense layers of
64 and 32 units with batch normalization, then one linear regression output.
Convolutions cannot span chromosomes, although adjacent markers still have
unequal physical distances. These are chromosome branches, not attention heads.
Training uses the DNN comparison's same seeds, 100-epoch maximum, learning rate
0.001, batch size 32, and 20% internal validation split with patience 15 and
best-weight restoration. Thus both neural workflows reserve 44 training samples
for early stopping while rrBLUP fits all 220.

A poorer neural score does not identify whether capacity, regularization or
optimization is responsible. Inspect saved training/validation histories before
changing depth or width. Any architecture/parameter search should be selected
using validation within outer training samples, with preprocessing refitted
inside inner folds for a rigorous nested comparison. Do not choose a winning
configuration by repeatedly inspecting these outer test outcomes.

### RNN on the same saved five splits

Use the same configured Keras session; no additional dependencies are needed:

```r
source("examples/maize_rnn_five_splits.R")
maize_rnn_five_splits$summary
```

The script reuses the original all-SNP matrices and rrBLUP predictions for seeds
123–127. It fits only the RNN, preserving all previous runs. Output goes to a
new `maize-rnn-five-splits-*` directory, with per-split metrics, predictions,
paired RNN-minus-rrBLUP differences, histories, `.keras` models and R metadata.
It has not been executed by the assistant.

The architecture matches the historical single-timestep idea: reshape each
sample to `[1, SNPs]`, apply an LSTM with 64 units, a 32-unit ReLU dense layer,
then one linear regression output. This is a gated-vector model, **not recurrence
over a genomic sequence**. No attention heads are used. Controls match the DNN
and CNN comparisons: Adamax learning rate 0.001, batch size 32, up to 100 epochs,
20% internal validation, early-stopping patience 15 and best-weight restoration.
Thus 176 samples update weights, 44 support early stopping, and the original
56 test samples are used only for scoring in each split.

### Elastic net, random forest, XGBoost and SVR on the saved splits

Install the R packages once (no Python, Keras or GPU required):

```r
install.packages(c("glmnet", "ranger", "xgboost", "e1071"))
source("examples/maize_ml_five_splits.R")
maize_ml_five_splits$summary
```

The script loads and verifies the saved all-SNP data for seeds 123–127 and
reuses rrBLUP predictions. It fits 20 new models: four algorithms on each split,
using all 220 outer-training samples and the same 56 held-out samples.
Neither GWAS, rrBLUP nor the neural networks are rerun. It uses the same
`MAIZE_BASELINE_DIR` override as the neural scripts.

Fixed baseline settings (not an exhaustive tuning search):

| Model | Settings |
|---|---|
| Elastic net | alpha 0.5; lambda.min from five-fold CV inside training data. |
| Random forest | ranger regression, 500 trees, one thread; other package defaults. |
| XGBoost | Squared-error regression, 500 rounds, depth 3, learning rate 0.01, one thread; no test-based early stopping. |
| SVM (`svm`) | e1071 epsilon-SVR with radial kernel; package defaults, input scaling fitted on training only. |

The elastic-net inner folds are reproducible from the same seed and training
sample order as earlier LASSO runs. Imputation precedes that internal lambda CV,
so inner scores are tuning aids rather than an independently preprocessed
evaluation; the outer test outcomes remain excluded from fitting.

Results go to `maize-ml-five-splits-*`: `summary.csv`, per-split metrics,
predictions, paired candidate-minus-rrBLUP differences, configurations, package
versions and fitted models. XGBoost uses its native `.ubj` model file plus RDS
metadata with scaling and marker order; other fits use RDS. Metrics checkpoint
after each model. Fit failures are recorded explicitly and the other models
continue, with no automatic retry or replacement. A serialization error stops
the run after checkpointing scores. The assistant has not executed this script.

Inspect success counts before comparing means, and use matched successful
splits for paired comparisons. Save any hyperparameter search for validation
within training data; these reused test splits are exploratory benchmarks.

### Five-split wheat comparison

```r
# Only install missing dependencies; these were used in earlier examples.
packages <- c("BGLR", "rrBLUP", "glmnet", "ranger", "xgboost", "e1071")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)
source("examples/wheat_ml_five_splits.R")
wheat_ml_five_splits$summary
```

This fits rrBLUP, elastic net, random forest, XGBoost and SVR on BGLR wheat
environment-1 standardized grain yield. Seeds 123–127 define five repeated
80/20 sample holdouts (479 training and 120 test samples when all 599 outcomes
are finite), not five-fold CV. Every method uses the same prepared matrices
within each split. Model settings match the maize four-model comparison;
rrBLUP is fitted anew for each wheat split. No maize results are overwritten.

All usable 0/1 DArT markers are included, with training-constant/unusable markers
removed per split. This packaged dataset is already imputed; the experiment
does not evaluate imputation from raw calls. No SNP MAF filter, fabricated marker
positions, or GWAS selection is applied. The existing single-split wheat example
is retained unchanged. With the same package data, seed 123 reproduces its split.

A new `wheat-ml-five-splits-*` directory holds an input snapshot, configuration,
package versions, marker QC, sample IDs, per-model fits and predictions, per-split
metrics, mean/SD summaries and paired differences against rrBLUP. Failed fits
are reported and other models continue; results checkpoint after each fit.
The script has been statically reviewed but not executed by the assistant.
SD is descriptive because holdouts overlap. Wheat yield is standardized, so
its RMSE is not directly comparable to maize flowering-time RMSE.

### Wheat DNN versus saved rrBLUP results

In the same working Keras session used for maize:

```r
source("examples/wheat_dnn_five_splits.R")
wheat_dnn_five_splits$summary
```

No additional packages are needed. After restarting R, select the existing
environment before initializing Python:

```r
reticulate::use_virtualenv("r-phenotype-keras", required = TRUE)
library(keras3)
keras3::use_backend("tensorflow")
```

The script defaults to `wheat-ml-five-splits-154985db99316`. Override with
`Sys.setenv(WHEAT_BASELINE_DIR = "/path/to/wheat/run")` if needed. It checks
environment 1, binary DArT encoding and seeds 123–127, and reuses each saved
`all_prepared.rds` and `rrblup.rds`. It verifies marker order, sample IDs and
held-out outcomes before training. It does not regenerate splits, refit rrBLUP,
run GWAS or overwrite the earlier wheat/maize results.

DNN architecture and controls are unchanged from the maize DNN comparison:
256/128/64/32 ReLU hidden units, dropout 0.1, L2=0.001 on the first two layers,
Adamax learning rate 0.001, batch size 32, maximum 100 epochs, early-stopping
patience 15 and best-weight restoration. Of 479 outer-training samples, 95 are
reserved for stopping and 384 update weights; rrBLUP used all 479. Both score
the same 120 test samples. There is no full-training refit after stopping.

A new `wheat-dnn-five-splits-*` directory stores predictions, per-split metrics,
mean/SD summaries, paired DNN-minus-rrBLUP differences, histories, `.keras` model
files, preprocessing/scaling metadata and package versions. Completed scores
are checkpointed before model serialization; training errors stop with a saved
message and no automatic retries. The assistant has not run the script or R.

### Wheat CNN and RNN on the saved splits

Use the same configured Keras session and baseline directory as the wheat DNN:

```r
source("examples/wheat_cnn_five_splits.R")
wheat_cnn_five_splits$summary

source("examples/wheat_rnn_five_splits.R")
wheat_rnn_five_splits$summary
```

Both scripts reuse the exact saved environment-1 wheat matrices and rrBLUP
predictions for seeds 123–127. No new dependencies, GWAS, baseline refitting,
or DNN fitting are required. Controls and the 384/95/120 fitting/validation/test
counts match the wheat DNN run. Results are saved separately under
`wheat-cnn-five-splits-*` and `wheat-rnn-five-splits-*`, with histories, models,
scaling metadata, paired differences and summary metrics. Neither script has
been executed by the assistant.

**Wheat CNN limitation:** there is no chromosome-position map in the loaded
dataset. This script explicitly sets `cnn_allow_unmapped = TRUE` and uses one
branch over the supplied marker-column order. It emits an expected warning and
records `extra$cnn_order = "supplied_column_order_no_genomic_map"`. No chromosome
or position labels are invented. This is an exploratory feature-order CNN, not
evidence of learned genomic neighborhoods; arbitrary ordering can affect results.
Filters 32/16/8, kernels 14/10/8, strides 4/3/2, dropout 0.2 and pooled dense
64/32/1 layers otherwise follow the current CNN implementation. The default
CNN still requires a map; maize retains its chromosome-specific branches.

The wheat RNN retains the same single-timestep LSTM-64 / dense-32 / linear-output
design as maize. It does not model recurrence across marker positions. These
are fixed exploratory comparisons, not models selected by inner tuning.

The maize example defaults to `../bioana-testdata/maize_tassel`.
Override with `Sys.setenv(MAIZE_DATA_DIR = "/your/data/folder")` if needed.
The local maize file contains calls inconsistent with its declared allele pairs
(for example, `CC` at a marker declared `G/T`). The example explicitly uses
`invalid_calls = "drop_marker"` and saves `hapmap_import_qc.csv`. Entire affected
markers are excluded, without guessing alleles or recoding mismatches to reference.
The reader's default remains `invalid_calls = "error"`. This import-integrity
check uses genotype call validity, not phenotype association; subsequent missingness,
MAF, constant-marker filtering and imputation still use training samples only.
Each example writes a new results directory, preserving earlier runs.
Inspect the `status` and `error` columns: an unavailable dependency or failed
model is recorded as failed, never as zero accuracy. No timing is promised.

**Validation status:** the user ran the preprocessing checks, rrBLUP adapter check,
and the maize/wheat benchmark scripts successfully. The assistant did not run
model fitting or GWAS. Published results come from the saved user-run outputs;
untested model families are identified separately in the main README.

## Functions and data contract

| Function | Purpose |
|---|---|
| `gp_read_hapmap(path)` | Read biallelic nucleotide HapMap; convert two-letter/IUPAC calls to 0/1/2 dosage, missing calls to NA; return marker map. |
| `gp_read_tassel_traits(path, trait)` | Read a named numeric outcome, translating -999 to NA. |
| `gp_load_wheat(environment)` | Load BGLR's already-imputed 0/1 DArT data and standardized yield. |
| `gp_split(X, y, ...)` | Align IDs, exclude unobserved outcomes, split individuals or named groups. |
| `gp_fit_preprocessor(X_train, ...)` | Learn QC decisions and marker means from training samples. |
| `gp_apply_preprocessor(X, preprocessor)` | Reuse training marker order and means on any matching matrix. |
| `gp_select_gwas(X_train, y_train, map, ...)` | Run rrBLUP's mixed-model GWAS using training data only. |
| `gp_prepare(X, y, ...)` | Combine splitting, QC, imputation and optional GWAS selection. |
| `gp_fit(prepared, model, ...)` | Fit one model; return test predictions, metrics, fitted backend, preprocessing and provenance. |
| `gp_compare(prepared, models, ...)` | Compare models on the exact same prepared split and markers. |
| `gp_metrics(observed, predicted)` | Correlation, RMSE and MAE; constant predictions have undefined correlation. |

`X` is a **sample-by-marker numeric matrix**, with unique sample row names and
unique marker column names. `y` is a numeric vector named by sample ID. Match
by these names, never by the apparent row order of two files. A marker map has
`marker`, `chromosome`, and numeric `position` columns.

Declare `encoding` as `dosage012`, `additive101`, or `binary01`. HapMap dosage
counts the second allele in the `alleles` field, which need not be a reference
genome allele. The default numeric missing sentinel is -9; set `missing_codes`
explicitly for other input files. Legitimate zero genotypes remain zero.

## Why preprocessing comes before SNP selection

1. Read the **full candidate marker matrix**, not just full-panel GWAS hits.
   Convert documented missing calls to NA. Exclude samples without a measured
   target from evaluation; never impute their target for scoring.
2. Split sample IDs into training and test groups. Both initially have the same
   candidate marker columns. Hold out families/locations when that matches the
   intended prediction task (`groups`, a vector named by sample ID).
3. Use training data to drop all-missing, constant, insufficiently observed,
   excessively missing, or low-MAF SNPs. Default `max_missing = 0.2` is a
   configurable screening choice, not a universal biological cutoff.
4. Calculate each remaining marker's observed training mean; fill missing
   training AND test calls with that same value. For observed dosages 0,0,2,2,
   the estimate is 1. This is an average dosage, not an asserted heterozygous
   genotype. For DArT data the mean is a presence frequency; no SNP MAF filter
   is imposed.
5. For `selection = "gwas"`, rerun GWAS on the training samples and select
   raw `p < p_threshold` (default 0.05). Training kinship and PCs are computed
   without test samples. Apply the resulting marker list to both matrices.
   If no SNP passes, stop and report it; do not silently fall back or use test
   accuracy to relax the threshold.
6. Fit the model and score held-out outcomes. Save the split, QC report,
   imputation means, selected markers, GWAS table, controls and package versions.

Constant means no observed training variation. A marker may vary in the test
set and still be unusable for learning from this training set. QC is performed
before filling gaps so its missingness measurements describe the actual data.

For a new outer split, repeat QC/imputation/GWAS selection. Different splits
can legitimately select different SNP sets. For method comparisons, reuse the
same split seed or one prepared object. The seed helper preserves R's caller
RNG state; neural fitting also sets Python/backend seeds. Exact GPU determinism
is not guaranteed.

This initial API provides single holdout experiments. A repeated experiment
must call `gp_prepare()` afresh for each seed. It does not implement fully nested
hyperparameter search: glmnet's lambda CV and neural early stopping occur inside
the outer training data, after outer preprocessing/selection. Those inner scores
are tuning aids, not unbiased accuracy estimates. Do not repeatedly pick models
or thresholds using the held-out test score; use a nested design or a separate
final test set for that research question.

## Models

| `model` | Optional dependency | Notes |
|---|---|---|
| `rrblup` | rrBLUP | Centered marker ridge regression; recommended first baseline. |
| `lasso`, `elastic_net` | glmnet | Lambda chosen by inner CV; elastic-net alpha configurable. |
| `svm` | e1071 | Radial regression with training-derived scaling. |
| `gbm` | gbm | Gaussian gradient boosting. |
| `xgboost` | xgboost | Squared-error regression through `xgb.train`. |
| `random_forest` | ranger | Single-thread forest with explicit seed. |
| `bayesian_ridge`, `bayesian_lasso` | BGLR | BRR/BL marker regression; these are NOT BayesR. |
| `dnn`, `cnn`, `rnn`, `dnn_rnn` | keras3 + configured backend | Corrected neural variants; optional and not needed for the first experiment. |

These are adaptations of the repository's predictive model families, not a
verbatim wrapper around every historical script. The exploratory PCA weighting,
clinical-data analyses, external MultiSURF notebook and unfinished BayesR code
are not run by this pipeline. The original BayesR call did not identify a usable
backend/API; it has not been relabeled as a working BayesR implementation.

Neural variants use the Keras 3 API, seeds before initialization, training-only
input transforms, standardized targets, an explicit inner validation subset,
and early stopping with best weights restored. They return training histories.
The CNN processes each chromosome separately, with globally pooled features,
so kernels do not cross chromosome boundaries; distance between filtered SNPs
is still unequal. It requires a real marker map. The RNN retains the old
single-timestep gated-vector architecture: **it does not learn recurrence across
SNP positions**. DNN+RNN is an end-to-end gated latent-vector model, replacing the
inconsistent separate feature-extraction step. These architectural corrections
mean old neural results are not directly reproducible from these new functions.

Configure Keras separately following https://keras3.posit.co/ . Installing the R
package alone may not install its Python backend. Start with a small epoch count.
Save neural backends with `keras3::save_model(fit$fit, "model.keras")`; do not rely
on `saveRDS()` to serialize live Python models. Save preprocessing/marker order,
input scaling and `extra$y_center` / `extra$y_scale` alongside the model.

## Data and methodological references

- TASSEL maize panel: https://tassel.maizegenetics.net/user_manual/appendix/tasseltutorialdatasets/
- TASSEL mean/KNN imputation: https://tassel.maizegenetics.net/user_manual/numericalimpute/
- TASSEL also has haplotype methods; mean imputation is not equivalent to FILLIN:
  https://tassel.maizegenetics.net/user_manual/fillin/
- BGLR wheat (599 lines, 1,279 DArT markers; pre-imputed):
  https://cloud.r-project.org/web/packages/BGLR/refman/BGLR.html
- rrBLUP GWAS and relationship matrices:
  https://cran.rstudio.com/web/packages/rrBLUP/refman/rrBLUP.html
- GWAS preselection and independent evaluation:
  https://pmc.ncbi.nlm.nih.gov/articles/PMC4476450/

The wheat example is a convenient prediction benchmark, not a raw missing-data
imputation benchmark or a SNP mapping example. Maize flowering time is a measured
plant trait; predicting soil conditions at collection sites is a different task
and may require geographic/population holdouts to assess transfer to new sites.
