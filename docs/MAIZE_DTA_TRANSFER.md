# Regional Ames → Goodman days-to-anthesis prediction

From the repository root in a fresh R session:

```r
source("scripts/use_conda_backend.R")
source("examples/maize_dta_regional_models.R")
maize_dta_transfer$summary
maize_dta_transfer$output_dir
```

Uses the same installed dependencies as plant height: rrBLUP, glmnet, ranger,
xgboost, e1071, data.table, jsonlite, keras3 and reticulate, with the existing
predictotype Conda backend. No additional packages or imputation are required.

The default input is `maize-regional-transfer-15498c727032/inputs`, using the
pre-source-QC regional genotype export. Source MAF/missingness/variance filtering,
mean imputation and model preprocessing are learned again for the available DTA
training cohort. DTA is read from the sample-audit phenotype tables, not substituted
from PH. Missing/nonpositive DTA is excluded with an explicit phenotype-QC table.

The identity-screened PH imputation cohort is retained, including its overlap and
B73 exclusions; this does not recruit additional DTA accessions. Goodman DTA labels
are masked before preprocessing and model fitting. Nine predictors plus a
source-mean baseline are evaluated on the same Goodman targets. Settings match
the PH benchmark (neural maximum 100 epochs, patience 15, batch size 32).

This is one exploratory regional transductive experiment, not five splits or
independent external validation: target genotypes were imputation references.
The region was already inspected for flowering-related candidates. Prediction
performance is unknown until run; neither useful predictions nor causal genes
are assumed. No GWAS is launched.

Outputs are checkpointed in a new `maize-dta-regional-transfer-*` folder beside
the PH run. Includes metrics, predictions, DTA phenotype QC, source marker QC,
design, preprocessing and training details. PH results are not overwritten.

Optional paths: set `MAIZE_PH_RUN` and `MAIZE_SAMPLE_AUDIT` before sourcing.
For function-only loading, set `options(predictotype.maize_dta_define_only=TRUE)`.
