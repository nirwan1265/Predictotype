# Predictotype: installation, first trial and your own data

The R package name is `predictotype` (lowercase). The repository currently uses
`nirwan1265/Phentype-Prediction-using-ML-DL`; its planned new name is
`nirwan1265/Predictotype`. After the rename, use the new name in GitHub install
and clone commands. `library(predictotype)` stays the same.

## 1. Install the R package

In R/RStudio:

```r
install.packages("remotes")
remotes::install_github("nirwan1265/Phentype-Prediction-using-ML-DL")
# After the repository is renamed, use instead:
# remotes::install_github("nirwan1265/Predictotype")
library(predictotype)
```

Install only the backends you need. The first trial below needs two packages:

```r
install.packages(c("BGLR", "rrBLUP"))
# For additional classical models:
# install.packages(c("glmnet", "ranger", "xgboost", "e1071"))
# For rice Excel import:
# install.packages("readxl")
```

## 2. Optional Conda setup for neural networks

Classical models do not need Python. For DNN/CNN/RNN, install Conda first if it
is not already installed. In Terminal, clone the repository and create its Python
backend environment (skip creation if `predictotype` already exists):

```sh
git clone https://github.com/nirwan1265/Phentype-Prediction-using-ML-DL.git
cd Phentype-Prediction-using-ML-DL
conda env create -f environments/predictotype.yml
```

After the rename, use `https://github.com/nirwan1265/Predictotype.git` and
`cd Predictotype` instead. R and RStudio stay outside Conda.

Install the R interface packages once:

```r
install.packages(c("reticulate", "keras3"))
```

Restart R, then select the environment before Python initializes:

```r
reticulate::use_condaenv("predictotype", required = TRUE)
library(keras3)
use_backend("tensorflow", gpu = FALSE)
reticulate::py_config()
library(predictotype)
```

This selection is repeated each fresh R session. From the cloned repository,
`source("scripts/use_conda_backend.R")` does the selection and checks for
conflicting settings. See the [Python setup guide](PYTHON_SETUP.md) for paths,
existing virtual environments, version pins and troubleshooting.

## 3. Run a small real-data trial

The BGLR wheat dataset ships with BGLR, so no genotype file download is needed.
This runs **one rrBLUP fit on one 80/20 holdout**. It is a functionality trial,
not a stable performance estimate. It requires no Conda environment.

```r
library(predictotype)
trial <- gp_wheat(
  environment = 1,
  models = "rrblup",
  seeds = 123L,
  tune = FALSE,
  output_dir = tempfile("wheat-trial-", tmpdir = getwd())
)
trial$summary
head(trial$predictions)
trial$per_split[, c("model", "status", "error")]
```

To run the five-split classical comparison:

```r
# install.packages(c("glmnet", "ranger", "xgboost", "e1071"))
results <- gp_wheat(seeds = 123:127, tune = FALSE,
  output_dir = tempfile("wheat-five-splits-", tmpdir = getwd()))
results$summary
```

These calls train models. Package loading and reading help do not. Each new
output directory receives CSV summaries and predictions plus RDS settings and
results. Inspect `status` and `error`; failures are not converted into zero scores.

## 4. Format your own input data

**Genotypes:** one row per sample, one column per marker. The first column is
`sample`. Marker names and sample IDs must be unique and nonempty.
For diploid allele dosage, use 0, 1, 2; the counted allele must be consistent for
each marker across samples. Fractional dosages in [0,2] are also accepted.
Use `NA` for missing calls, never zero unless it is an observed zero dosage.

`genotypes.csv` (format illustration only; three samples are too few to fit):

```csv
sample,SNP_1,SNP_2,SNP_3
line_001,0,1,2
line_002,2,NA,0
line_003,1,2,1
```

**Phenotypes:** one row per sample with a unique `sample` ID and one numeric
outcome column, here `height_cm`. ID matching is case-sensitive. Keep identifiers
as text, especially if they contain leading zeros. Missing outcomes are excluded
from evaluation, not imputed. These functions perform regression, not classification.

`phenotypes.csv`:

```csv
sample,height_cm
line_001,108.5
line_002,92.0
line_003,115.2
```

The package requires at least ten training samples per model fit; tuning and
neural validation need more. Real evaluation needs a suitably sized population,
not this three-row illustration. Remove identifiers, outcomes and covariates
from the marker matrix. Repeated observations of the same genotype should be
aggregated appropriately or handled in a separate design, not treated as
independent samples with invented IDs.

## 5. Read and validate your CSVs, then compare models

This example expects standard comma-separated files and `NA`/blank missing cells.
It deliberately stops on nonnumeric genotype text rather than silently replacing
it. If your source documents `-9` as missing, replace it with NA before fitting.
Do not do that for an encoding in which the value has a legitimate meaning.

```r
library(predictotype)
g <- read.csv("genotypes.csv", colClasses = "character",
              check.names = FALSE, na.strings = c("", "NA"))
p <- read.csv("phenotypes.csv", colClasses = "character",
              check.names = FALSE, na.strings = c("", "NA"))
stopifnot(names(g)[1] == "sample", ncol(g) >= 2,
          all(c("sample", "height_cm") %in% names(p)))
valid_ids <- function(z) !anyNA(z) && all(nzchar(z)) && !anyDuplicated(z)
stopifnot(valid_ids(g$sample), valid_ids(p$sample),
          valid_ids(names(g)[-1]))
num <- function(z) {
  x <- suppressWarnings(as.numeric(z))
  if (any(!is.na(z) & !is.finite(x))) stop("Unexpected nonnumeric value")
  x
}
X <- do.call(cbind, lapply(g[-1], num))
rownames(X) <- g$sample
colnames(X) <- names(g)[-1]
# Only if -9 is the documented missing sentinel:
# X[X == -9] <- NA_real_
stopifnot(all(is.na(X) | (X >= 0 & X <= 2)))
y <- setNames(num(p$height_cm), p$sample)
cat("Genotype samples without phenotype IDs:",
    length(setdiff(rownames(X), names(y))), "\n")
cat("Phenotype samples without genotype IDs:",
    length(setdiff(names(y), rownames(X))), "\n")

# This trains models when run:
result <- gp_benchmark(
  X, y, encoding = "dosage012",
  models = c("rrblup", "elastic_net"), seeds = 123:127,
  preprocessing = list(max_missing = 0.2, min_maf = 0.05),
  tune = FALSE,
  output_dir = tempfile("my-trait-", tmpdir = getwd())
)
result$summary
```

Supported alternatives are `encoding="additive101"` for -1/0/1 genotypes and
`encoding="binary01"` for 0/1 presence/absence markers. For binary01, set
`min_maf=0`. Change the range check above to match your encoding.
Do not pre-impute, scale, or select SNPs using the full dataset before splitting.
The runner learns these operations from training data.

## 6. Optional marker map, GWAS and neural models

A map is required for GWAS selection and for physically ordered CNNs:

```csv
marker,chromosome,position
SNP_1,1,10235
SNP_2,1,58201
SNP_3,2,19300
```

Use real chromosome labels and base-pair positions from the same reference build.
Every marker used must have a map entry, and `marker` must match `colnames(X)`.

```r
map <- read.csv("marker_map.csv", colClasses = c("character", "character", "numeric"))
# Pass map=map to gp_benchmark().
# selection="gwas" runs GWAS on training samples only.
```

For an optional neural trial after selecting the Conda backend:

```r
# Uses the X and y loaded above. This DOES train one DNN:
# neural <- gp_benchmark(X, y, models = "dnn", seeds = 123L,
#   controls = list(dnn = list(epochs = 10, patience = 3,
#                             learning_rate = 0.001)), tune = FALSE)
```

Ten epochs is a smoke trial, not a tuned result. For full tuning, use
`tune=TRUE`, `folds=3`, and model-specific `grids` as shown in the
[package guide](PACKAGE_GUIDE.md). Parameter selection uses only training folds.
For related samples or population transfer, supply sample-named `groups` to
keep groups together in outer splits and inner tuning folds.

## 7. Predict new samples with a fitted model

`gp_benchmark()` keeps scores, not backend model objects. To retain a model:

```r
# These commands fit a model when run:
# prepared <- gp_prepare(X, y, encoding = "dosage012", seed = 123)
# fit <- gp_fit(prepared, "rrblup")
# new_predictions <- gp_predict(fit, X_new)
```

`X_new` has unique sample row names and the same genotype encoding and allele
orientation. It must contain all markers required by the fitted preprocessor;
extra markers are ignored. Missing values use the stored training means.
New phenotype values are not needed. For Keras/XGBoost persistence, use native
backend model formats and retain preprocessing metadata as described in the
package guide.
