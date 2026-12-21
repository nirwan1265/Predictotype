# Transfer learning: 1001 Genomes to AtPolyDB flowering-time predictions

These are completed user-run predictions from 868 1001 Genomes training accessions
to 194 AtPolyDB targets. Source-trained models predict flowering time from target
genotypes without target-data fine-tuning. Each experiment is one fixed external evaluation, seed
123, not a five-split mean. All nine models and the source-mean baseline succeeded.

| Experiment | Source-QC markers fitted | Summary |
|---|---:|---|
| Chromosome 1: 1–3 Mb, quality-filtered | 45,803 | [regional_summary.csv](regional_summary.csv) |
| Genome-wide source-only LD selection | 141,491 | [ld_summary.csv](ld_summary.csv) |
| Genome-wide source-only GWAS p < 0.05 | 165,144 | [gwas_summary.csv](gwas_summary.csv) |

[summary.csv](summary.csv) combines all 30 model/experiment scores.
[target_predictions.csv](target_predictions.csv) contains 5,820 rows: 194 targets
× 10 predictors × 3 experiments. The same individuals recur across models and
experiments; these rows are not independent biological replicates.

`n_train` is the outer source count (868). Neural fits reserve 20% internally for
early stopping; all 868 do not update network weights. `n` is the evaluated target
count (194). `correlation` is Pearson correlation; RMSE, MAE and bias are in days.
`bias` means mean(predicted − observed). No calibration or target-mean correction
was applied. `family` is the plotting group: ML includes rrBLUP/statistical methods,
DL includes DNN/CNN/RNN, and Baseline identifies the constant source-mean predictor.
Its undefined correlation is `NA`, not zero.

FT10 is days to first open flower in the source and days to first buds in the
target. High correlation does not remove this endpoint difference or the positive
prediction bias. These runs use target-imputation quality to define the eligible
genotype pool, followed by source-only QC and, for the genome-wide arms, source-only
selection. The panels have different sizes and are not a matched marker-count test.

## Original outputs and verification

`runs/regional/`, `runs/ld/` and `runs/gwas/` preserve original summaries, metrics,
predictions, phenotype tables, preparation settings, input checksums and R session
information. `provenance.csv` records the original path relative to the external
1001 Genomes data folder and SHA-256 for each archived file. It does not rely on
timestamps or select the newest run automatically. `selection_summary.json` records
the completed genome-wide filtering counts. Genotype matrices and fitted objects
are not copied into this archive.

Before writing the archive, the export script checks matching source/target IDs
and outcomes across all three runs, exact-ID separation, complete model coverage,
and agreement with the saved LD/GWAS combined comparison. It recalculates each
correlation, RMSE, MAE and bias from the saved target predictions to verify the
scores, including the constant source-mean baseline. Values retain their original
CSV precision. Original files are copied byte-for-byte.

From the repository root:

```sh
# Needs the original local output folders; Python standard library only.
python3 scripts/export_ft10_transfer_results.py
# Optional: --data-root /path/to/1001_Genomes_Data

# Needs only the archived CSV and ggplot2; never runs models.
Rscript scripts/plot_ft10_transfer.R
```

The figure script writes one ranked PNG/PDF for each experiment, uses the supplied
24-point `plot_theme`, colors by ML/DL, and puts titles and study context in the
[repository captions](../../../EARLIER_EXPERIMENTS.md#transfer-learning-train-on-1001-genomes-predict-atpolydb).
No SD bars are inferred from one external cohort. All metrics and the constant
baseline remain available even though figures rank only finite correlations.
