# Regional 1001 Genomes → AtPoly phenotype prediction

This experiment trains nine model families on source phenotypes and directly
predicts an external target panel. It is **not neural fine-tuning**: target
phenotypes are used only for final scoring. It currently covers chromosome 1,
positions 1–3,000,000, not the whole genome.

## Run

From the repository root, in a fresh R session:

```r
# Only if any dependencies are missing:
# install.packages(c("data.table", "rrBLUP", "glmnet", "ranger", "xgboost",
#                    "e1071", "keras3", "reticulate"))
source("scripts/use_conda_backend.R")
source("examples/arabidopsis_atpoly_external_models.R")
atpoly_external_models$summary
atpoly_external_models$output_dir
```

The R script automatically invokes `scripts/prepare_atpoly_external_prediction.py`
using the selected Conda Python. NumPy is already available in that environment.
No additional Beagle runs are needed. Input preparation and all model fits happen
only when the user runs these commands.

## Design

- Train on the 868 phenotyped members of the 1,000-accession imputation reference;
  all 194 AtPoly target IDs are excluded. Score the same 194 targets for every model.
- One fixed external study comparison, not five random train/test splits. Seed 123
  controls stochastic fits. These results do not get a between-split SD.
- Keep observed high-concordance anchors and untyped sites with estimated Beagle
  DR2 >=0.8: currently 46,023 SNPs before additional source training QC. This
  genotype-quality filter uses target genotype information, not target phenotypes;
  it is not a wholly source-only feature-selection pipeline.
- Match exact marker IDs, positions, sample IDs and counted nucleotides between
  source BED and target imputed dosages. The matrix counts PLINK A1 / exported VCF
  ALT consistently, not an assumed FASTA alternative allele.
- Fit missingness/MAF/constant-marker filtering and mean imputation on the 868
  source training accessions (max missingness 0.05; min MAF 0.01). Subsequent model
  scaling is source-trained. No GWAS or external phenotype-based marker selection.
- rrBLUP, LASSO, elastic net, random forest, XGBoost, SVM, DNN, CNN and RNN use the
  same processed features and external test panel. A source-mean baseline is added.
- LASSO/elastic net select lambda using five-fold source-only CV; elastic net alpha
  is fixed at 0.5. RF uses 500 trees; XGBoost uses 500 rounds, depth 3, eta 0.01;
  SVM uses the existing radial-kernel wrapper defaults. No broad hyperparameter search.
- Neural controls match prior benchmarks: maximum 100 epochs, patience 15, batch
  size 32, learning rate 0.001, 20% internal source validation. Thus about 695 source
  samples update network weights and 173 support early stopping. Networks are not
  refitted on all 868 samples. Existing DNN/CNN architectures and the one-timestep
  64-unit LSTM are retained. This LSTM is not a genomic-window sequence model.

The phenotype endpoints differ: source FT10 is first open flower, while the Atwell
FT10 record describes first buds. Report bias (mean predicted minus observed),
RMSE and MAE as well as correlation. No offset correction is fitted on target labels.
All target accessions, including previously flagged ones, remain in this exploratory
comparison. Aliases and upstream genotype-imputation history remain unresolved.

## Outputs

A new external `atpoly-regional-external-models-*` directory contains:

- `inputs/`: exported genotypes, source/target phenotypes, marker map, input
  checksums and preparation settings. No large tables enter Git.
- `source_training_marker_qc.csv`, `preprocessing.rds`: fitted source preprocessing,
  final marker list and exact source/test membership.
- `metrics.csv`, `target_predictions.csv`: checkpointed after each model. Failures
  are recorded with errors rather than silently omitted.
- `summary.csv`, `results.rds`: final comparison, including the source-mean baseline.
- `*_training_details.rds`: actual controls, neural training/validation IDs and
  histories where applicable. Backend fitted models themselves are not persisted.
- Script snapshots, settings and R session information.

A high external score in this selected region would be exploratory evidence, not
proof of general transfer learning. A low score can reflect phenotype shifts,
population differences, incomplete genomic coverage or imputation errors. The
previous within-panel scores are not a matched baseline for this external task.
Repeatedly choosing models/settings using the external scores turns this panel
into development data; independent evaluation would then be needed for final claims.

Synthetic input-alignment checks (no models):

```bash
conda activate predictotype
python tests/check_atpoly_external_inputs.py
```
