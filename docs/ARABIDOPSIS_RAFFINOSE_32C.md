# Raffinose at 32°C: 1001 Genomes to AtPoly

Predict **raffinose concentration after four hours at 32°C**, in **nmol/g fresh
weight**, using [AraPheno 1910](https://arapheno.1001genomes.org/phenotype/1910/).
This is metabolite accumulation under warm conditions, not a direct assay of
heat survival. Keep the supplied accession values on their original scale;
do not substitute the 22°C control phenotype (AraPheno 1911), transform outcomes,
or clip predictions in this initial comparison.

## Cohort

The metadata audit found the following exact-ID matches. `prepare` recomputes
these counts from the cached observations and local sample files, and freezes
the IDs and phenotype checksums for subsequent steps.

| Role | Accessions |
|---|---:|
| Measured source accessions with 1001 genotypes, excluding all targets | 207 |
| All AtPoly prediction targets | 194 |
| Targets with AraPheno measurements reserved for evaluation | 43 |
| Targets without measurements in this study | 151 |

Raffinose is absent from the downloaded AtPoly `phenotypes.pheno` file. The
43 target measurements come from AraPheno, not that file. Source and target
measurements belong to the same study: this tests prediction across genotype
panels, not replication in a different phenotyping environment. Exact-ID
exclusion does not rule out aliases or close relatives.

## Selection and models

Recompute source-only genotype QC using MAF ≥0.01 and missingness ≤0.05, then
PLINK LD pruning with a 50-kb window, step 1 and r² = 0.2. Retain all surviving
markers; no GWAS selection or SNP cap. The starting eligible panel uses the
existing genome-wide AtPoly imputation: observed anchors or imputed sites with
estimated DR2 ≥0.8. That quality rule uses target genotype information, but not
target outcomes. The final SNP count is unknown until selection finishes.

Source training means fill remaining genotype missingness in both panels.
Marker usability, model scaling and internal validation use source training
data. Target outcomes are removed before fitting any prediction model, including
neural early stopping, and restored only for evaluation.

Compare **rrBLUP, LASSO, elastic net, random forest, XGBoost, SVM, DNN, CNN and
RNN (one-step LSTM)**, plus a source-mean baseline. Settings match the previous
external comparisons: seed 123, source-only five-fold lambda CV for LASSO and
elastic net (alpha 0.5), random forest with 500 trees, XGBoost with 500 rounds,
depth 3 and learning rate 0.01. Neural networks use at most 100 epochs,
patience 15, batch size 32 and learning rate 0.001; architectures and other
defaults remain in `R/models.R`.

This is one fixed external comparison, not five outer splits or a fully nested
tuning experiment. Genotype preprocessing precedes internal model validation.
Correlation, RMSE, MAE and bias use only the 43 measured targets. The other
151 outcomes remain `NA`; their predictions have no measured accuracy estimate.

## Run from the repository root

The scripts have been prepared for you to run. No real preparation, QC/LD,
genotype export or model fitting was run while writing them.

In Terminal:

```bash
conda activate predictotype
python scripts/arabidopsis_raffinose_32c.py prepare
python scripts/arabidopsis_raffinose_32c.py check-tools
python scripts/arabidopsis_raffinose_32c.py select
python scripts/arabidopsis_raffinose_32c.py export
```

Run each command only after the previous one succeeds. `check-tools` discovers
PLINK without launching it. If discovery fails, add this argument to
`check-tools` and `select`:

```bash
--plink "$HOME/Documents/software/plink_mac_20231211/plink"
```

Then start a **fresh R session** in the repository root:

```r
source("scripts/use_conda_backend.R")
source("examples/arabidopsis_raffinose_32c_models.R")
raffinose_32c_models$summary
raffinose_32c_models$output_dir
```

Sourcing the model example starts all nine models. Individual model failures
remain visible in the summary; completed model predictions are saved as the run
progresses. No GWAS is launched.

## Dependencies

The working environment used for the previous traits should already contain
everything needed: Python 3 with NumPy, PLINK 1.9, and R packages `data.table`,
`jsonlite`, `rrBLUP`, `glmnet`, `ranger`, `xgboost`, `e1071`, `keras3` and
`reticulate`, with TensorFlow in the `predictotype` Conda environment. GEMMA
is not required. If an R dependency is missing:

```r
needed <- c("data.table", "jsonlite", "rrBLUP", "glmnet", "ranger",
            "xgboost", "e1071", "keras3", "reticulate")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)
```

Reuse the existing backend; see [Conda setup](PYTHON_SETUP.md) if rebuilding
the environment. Installing the R package `keras3` alone does not install its
Python backend.

## Files and overrides

Large inputs and outputs stay outside Git under
`~/Documents/Research/data/Arabidopsis/1001_Genomes_Data/`:

- `raffinose-32c-phenotype-audit/`: raw observations, source and measured-target
  phenotype CSVs, cohort manifest and summary.
- `atpoly-raffinose-32c-ld/`: source QC/LD outputs, `selection_summary.json`,
  retained `ld.snps` and exported `ld_panel/`.
- A unique `atpoly-raffinose-32c-genomewide-ld-external-models-*` directory inside
  that selection folder: metrics, all target predictions, training settings,
  preprocessing details and session information.

The model wrapper additionally saves `measured_target_predictions.csv` and
`unmeasured_target_predictions.csv`, plus `results.rds` and `summary.csv`.
Model weights are not retained by the shared prediction runner.

To change locations, pass `--audit-dir`, `--selection-dir`, `--genomewide` or
`--fam` to the Python wrapper as appropriate, keeping the same locations across
stages. For a custom selection directory, set this before sourcing the R example:

```r
Sys.setenv(ATPOLY_RAFFINOSE_32C_SELECTION_DIR = "/absolute/path/to/selection")
```

The metadata stage reuses the downloaded 1910 JSON in
`next-trait-coverage-audit/` when available; otherwise it downloads AraPheno 1910.
Frozen cohort or selection settings cannot be silently replaced. If changing
inputs, choose new audit and selection directories.

## Optional synthetic checks

These tests use temporary toy metadata and a mocked model runner, not the real
genotype files or fitted models. They are provided for local checking:

```bash
python tests/check_raffinose_32c_workflow.py
Rscript --vanilla tests/check_raffinose_32c_example.R
```

## Six-model predicted-score GWAS

The completed prediction run used 207 source accessions and 82,882 LD-selected
markers. On the 43 measured targets, RNN had the highest correlation (0.4671)
and lowest RMSE (72.44287); rrBLUP had the lowest MAE (58.05348).
The source-mean RMSE was 78.62739. SVM, DNN and XGBoost exceeded that baseline
RMSE despite positive correlations. LASSO and elastic net matched the constant
baseline and had undefined correlations.

At the user's request, scan **rrBLUP, random forest, XGBoost, SVM, DNN and RNN**;
exclude CNN, LASSO, elastic net and the source-mean baseline. This choice was
made after inspecting target performance and is recorded in the scan design.

With the prediction object still in R:

```r
source("examples/arabidopsis_raffinose_32c_gwas.R")
raffinose_32c_gwas$summary
raffinose_32c_gwas$output_dir
```

After restarting R, first set the saved run directory (not the selection folder):

```r
Sys.setenv(ATPOLY_RAFFINOSE_32C_MODEL_DIR = "/absolute/path/to/completed/model-run")
source("examples/arabidopsis_raffinose_32c_gwas.R")
```

These are scans of predicted scores for **all 194 targets**, not just the 43
measured ones. No measured outcomes are substituted. The existing engine uses
kinship and three genotype PCs, a separate rrBLUP P3D null fit per score, and
blockwise GLS F tests. Target MAF/variance QC may reduce the marker count.
Bonferroni correction across all six requested models × retained markers is
saved alongside per-model Bonferroni and BH adjustment; failures do not shrink
the correction denominator. The scan saves associations, scores, design,
checksums and failure-aware summaries in a new folder within the prediction run.

This maps genotype-derived predictions and is not independent evidence of
raffinose loci or proof that a model predicts accurately. No scans or model
fits were run while preparing these scripts. Existing R packages data.table,
jsonlite and rrBLUP suffice; no new installation is expected.
