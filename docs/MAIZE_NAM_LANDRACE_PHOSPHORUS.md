# Ames grain phosphorus predictions in NAM and landraces

Submitted on December 13, 2026. These pipelines train nine individual models
on the 1,455 Ames grain phosphorus records and predict each new target panel.
No target phosphorus labels are read and no observed-phosphorus scan or
accuracy metric is generated for these populations.

The completed target genotype panels are reused. Imputation is not repeated.
Source MAF >=0.01 and nonconstant-marker checks are recalculated in the phosphorus
training subset. NAM excludes the IBM-labelled line before prediction.

| Target | Ames training lines | Predicted targets | Prediction SNPs |
| --- | ---: | ---: | ---: |
| NAM | 1,455 | 3,847 | 60,299 |
| Romero Navarro landraces | 1,455 | 3,539 | 32,182 |

Models are rrBLUP, LASSO, elastic net, random forest, XGBoost, SVR, DNN, CNN and
RNN. The fixed neural settings use at most 100 epochs, patience 15, batch size
32 and learning rate 0.001. All effective controls are recorded with each run.
Predictions are retained on the original phosphorus scale in micrograms per gram.
Negative predictions, if present, are recorded rather than silently truncated.

After all nine fits complete, each population gets nine predicted-score GWAS
scans with shared target MAF >=0.01, missingness <=0.05 and variance QC, genomic
kinship and three PCs. NAM additionally includes the 25 recorded family effects.
The rrBLUP P3D engine estimates covariance once per outcome and scans GLS F tests
in blocks of 1,024 markers. Constant or fixed-covariate-explained scores are
recorded as skipped rather than cancelling the remaining annotations.
Primary Bonferroni correction includes all nine requested scans times all
retained markers within each target population, including skipped scans in the
denominator. Per-model Bonferroni and BH-FDR are also saved separately.

Annotation uses AGPv4 gene bodies with a 25-kb window and official v5 ID
cross-references. Coordinates remain AGPv4. These analyses map genotype-derived
predicted scores and do not independently validate effects on grain phosphorus.
The previous landrace regional dosage r2 of 0.248 remains a limitation.
No flowering-time reference-gene list is used to evaluate phosphorus hits.

| Target | Preparation | Nine-model array | GWAS preparation | Nine-scan array | Annotation |
| --- | --- | --- | --- | --- | --- |
| NAM | 2776945 | 2776946 | 2776947 | 2776948 | 2776949 |
| Landrace | 2776950 | 2776951 | 2776952 | 2776953 | 2776954 |

Both preparation jobs completed successfully. The subsequent stages are linked
by successful-completion dependencies. The arrays allow 50 concurrent tasks,
with four CPUs, 40 GB RAM and a 24-hour limit per task. Actual start times depend
on scheduler availability.

HPC working directory is
`/share/maize/ntanduk/imputation/Predictotype-new-targets-v1`.
Outputs are under `phosphorus/nam` and `phosphorus/landrace`.
Combined predictions will be `phosphorus_predictions.csv` and
`phosphorus_predictions_wide.csv`. Association and gene tables will be in
`gwas`, `gwas/gene_annotation` and `gwas/v5`.

Entry points are `scripts/maize_new_target_phosphorus.R` and
`scripts/maize_new_target_phosphorus_gwas.R`. Submit with
`bash scripts/slurm/submit_maize_new_target_phosphorus.sh` only in a fresh prepared
working directory. The submission script refuses a duplicate manifest.
Existing jobs have already been submitted and should not be resubmitted.
