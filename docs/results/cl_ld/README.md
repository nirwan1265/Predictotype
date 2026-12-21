# Cauline leaf number: LD-selected prediction from 1001 Genomes to AtPolyDB

This archive contains the completed **LD arm only**: 818 source accessions,
141,292 SNPs and 194 AtPoly targets. Outcomes are cauline leaf number (AraPheno
705). There are measured values for 86 targets and no measured values for 108
targets in this phenotype file. All targets are predicted; only the 86 observed
values contribute to accuracy metrics. No missing outcomes were filled in.

- [summary.csv](summary.csv): nine models and the source-mean baseline, with
  correlation, RMSE, MAE, bias, sample/marker counts, ML/DL category and status.
- [target_predictions.csv](target_predictions.csv): 1,940 rows (194 targets ×
  10 predictors), with `NA` observations retained for 108 targets per predictor.
- [provenance.csv](provenance.csv): original file locations relative to the external
  1001 Genomes data directory, archive paths and SHA-256 checksums.
- `run/`: original summary, checkpoint metrics, predictions, phenotype inputs,
  preparation settings/checksums and R session information, copied byte-for-byte.

`n_train=818` is the outer training cohort; neural fits reserve 20% internally
for early stopping. `n_predicted=194` counts all target predictions and `n=86`
counts scored targets. RMSE, MAE and bias are in leaves. Bias is mean(predicted −
observed). The constant source-mean predictor has undefined correlation (`NA`).
ML includes statistical methods such as rrBLUP. The RNN is a one-step LSTM.

This is one fixed held-out accession/genotype-platform evaluation, seed 123,
not a five-split mean. Source and measured-target outcomes come from the same
phenotype study; this does not establish independent growing-experiment replication.
LD selection is source-only, while the upstream imputation-quality pool uses
target genotype information. Exact-ID exclusions do not resolve aliases or
near-duplicates. Imputation quality estimates are not measured target accuracy.

The exporter checks membership against the frozen CL cohort, source/test
separation, all 194 predictions per model, 86 observed outcomes and 108 missing
outcomes, then recomputes every reported metric using only the observed subset.
It also checks agreement with the saved combined comparison's LD rows. No GWAS-arm
scores are exported here. Genotype matrices and fitted objects stay outside Git.

From the repository root:

```bash
# Requires the original local output folders; fits no models.
python3 scripts/export_cl_ld_results.py
# Optional: --data-root /path/to/1001_Genomes_Data

# Requires only the archived CSV and ggplot2.
Rscript scripts/plot_cl_ld.R
```

The figure uses the supplied 24-point `plot_theme`, ranks models from highest to
lowest correlation, colors ML blue and DL orange, and omits embedded titles and
uncertainty bars. Context and title appear in the
[README caption](../../../EARLIER_EXPERIMENTS.md#transfer-learning-cauline-leaf-number-from-1001-genomes-to-atpolydb).
