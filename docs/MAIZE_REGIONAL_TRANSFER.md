# Regional transductive prediction: Ames → Goodman plant height

This experiment fits nine models on the provisional Ames PH cohort and evaluates the strict, unambiguous Goodman cohort for chromosome 1, positions 1–5,000,000. It is a single fixed source-to-target comparison, not five random within-panel splits.

Expected input cohorts are 1,942 Ames and 207 Goodman accessions. Exact exported counts are recorded and printed when the user runs the script. **Every evaluated Goodman sample was also an imputation reference.** This is explicitly transductive; it must not be presented as independent external validation. The PH labels remain withheld from fitting and tuning, but target genotypes influenced Ames imputation.

## Run from the repository root

Start a fresh R/RStudio session. Existing Predictotype model dependencies are reused. If any are missing:

```r
install.packages(c("data.table", "jsonlite", "rrBLUP", "glmnet", "ranger",
                  "xgboost", "e1071", "reticulate", "keras3"))
```

The existing `predictotype` Conda environment supplies Python, NumPy and TensorFlow/Keras. Then:

```r
source("scripts/use_conda_backend.R")
source("examples/maize_regional_transfer_models.R")

maize_regional_transfer$summary
maize_regional_transfer$output_dir
```

Do not initialize another Python backend first. The example invokes the Python panel exporter, then trains the nine models. It does not launch imputation or genotype-concordance analysis.

## Inputs and filtering

Default final imputation directory:

```text
~/Documents/Research/data/Maize/Ames_Goodman/maize-ames-imputation-20261211-110328/
```

- Ames predictors use **DS** from `ames.imputed.vcf.gz`, the final all-anchor output. The masked-validation `imputed.vcf.gz` is never used for prediction.
- Goodman predictors use observed **GT** from `reference.unphased.vcf`. Missing calls remain NA during export.
- Coordinates and alleles must align exactly or by REF/ALT reversal. Duplicate positions, unexpected samples and incompatible alleles stop the export.
- Evaluation is restricted to unique phenotype-name matches with `direct_concordance_ge_095`. B73's ambiguous phenotype rows and unresolved aliases are not restored.
- Retain variants with estimated Beagle DR2 ≥0.8. This is an estimated-quality filter, not empirical proof of accuracy at untyped sites. The exporter records every retained/dropped marker and stops if fewer than two pass.
- R learns missingness/MAF/constant-marker filtering from Ames only (`max_missing=0.05`, `min_maf=0.01`). Ames marker means fill missing values in both panels. Model scaling is source-based.
- No GWAS selection, LD pruning, arbitrary SNP cap or target-outcome tuning is performed. The regional experiment uses all markers passing the stated filters, in genomic order.

The model families are rrBLUP, LASSO, elastic net, random forest, XGBoost, SVM, DNN, CNN and RNN, plus a source-mean baseline. Settings follow the existing benchmark adapters: neural maximum 100 epochs, patience 15 and batch size 32; neural validation comes only from Ames. LASSO/elastic net use five source-only CV folds for lambda. These are initial benchmark settings, not an exhaustive tuning exercise. The RNN retains the existing one-step LSTM implementation.

## Outputs

Each run creates a new `maize-regional-transfer-*` directory alongside the imputation directory, containing:

- `inputs/`: aligned genotypes, phenotypes, map, DR2 audit and explicit design manifest.
- `source_marker_qc.csv` and `preprocessing.rds`: source-only marker decisions and transformations.
- `metrics.csv`, `summary.csv`, `target_predictions.csv`: correlation, RMSE, MAE, signed bias (predicted minus observed), failure messages and per-sample predictions.
- `settings.rds`, model training details, script snapshots and `sessionInfo.txt`.

Metrics and predictions are checkpointed after each model. Failed models are explicitly labeled; they are not assigned zero accuracy. No test-set offset correction is fitted. Compare error metrics and the source-mean baseline as well as correlation.

The earlier Ames validation covered only 27 masked observed anchor sites; it does not establish accuracy at previously untyped variants. Sample identity decisions and shared trial/BLUP construction remain limitations. Results here are exploratory regional transfer results, not whole-genome performance or confirmation of independent generalization.

## Optional input-path overrides

Set these before sourcing the example if using a different completed run:

```r
Sys.setenv(MAIZE_IMPUTATION_DIR="/path/to/completed/ames-imputation")
# Optional: MAIZE_SAMPLE_AUDIT and MAIZE_CONCORDANCE_DIR
```

For controlled parameter changes, define the function without launching training:

```r
options(predictotype.maize_transfer_define_only=TRUE)
source("examples/maize_regional_transfer_models.R")
options(predictotype.maize_transfer_define_only=FALSE)
maize_regional_transfer <- run_maize_regional_transfer(min_dr2=0.8, seed=123L)
```

Code preparation was checked with synthetic exporter tests and R syntax parsing only. No real-data export, model training or phenotype predictions were run by the assistant.
