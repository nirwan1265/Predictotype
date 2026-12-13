# Leaf carbon isotope composition: 1001 Genomes to AtPoly

Predict **δ¹³C**, [AraPheno phenotype 752](https://arapheno.1001genomes.org/phenotype/752/),
from Dittberner et al. (2018), *Natural variation in stomata size contributes to
the local adaptation of water-use efficiency in Arabidopsis thaliana*
([publication](https://doi.org/10.1111/mec.14838)). This is measured leaf carbon
isotope composition, associated with water-use physiology; it is not rainfall,
direct water-use efficiency, or a direct drought-tolerance score.

The study measured isotope composition of dried seven-week-old rosettes grown
under controlled conditions. Units are **‰ relative to VPDB**. Preserve negative
values; do not log-transform, reverse their sign or replace them with zero.

## Cohort and evaluation

The audited download has 310 distinct measured accessions. Matching exact IDs
to the local 1001 genotypes and excluding all 194 AtPoly targets gives:

| Role | Accessions |
|---|---:|
| Source training | 270 |
| AtPoly targets with measured δ¹³C in this study, held out for scoring | 40 |
| AtPoly targets without measured δ¹³C in this study | 154 |
| Total predicted targets | 194 |

This trait is absent from the downloaded AtPoly phenotype file. Forty target
accessions nevertheless have observations in AraPheno 752. Keep them out of
training and use them to assess prediction; the other 154 receive estimates
without observed-value accuracy scores. Missing observations remain `NA`.
These counts describe our current 194-accession target subset, not all AtPoly.

The measured source and target values come from the same experiment. This is
held-out accession/genotype-platform prediction, not an independent growing
experiment or fine-tuning on target labels. Exact-ID exclusion does not resolve
aliases/near-duplicates, relatedness or population structure. The 40-target
evaluation is small; observed rankings are exploratory, not proof of superiority.

## Fixed design

- Reuse the existing genome-wide AtPoly imputation. Eligible variants are
  observed anchors or imputed sites with Beagle estimated DR2 ≥0.8. This quality
  filter uses target genotypes, not target phenotypes; estimated DR2 is not measured accuracy.
- Fresh source-only QC: MAF ≥0.01, missingness ≤0.05; LD pruning uses a 50 kb
  window, step 1 and r²=0.2. No GWAS selection and no SNP cap. Counts are reported
  after selection; flowering-time, CL and rainfall marker lists are not reused.
- Prediction preprocessing learns marker means and unusable-marker exclusions
  from source samples. Nine models: rrBLUP, LASSO, elastic net, random forest,
  XGBoost, SVM, DNN, CNN and one-step LSTM/RNN, plus a source-mean baseline.
- Same fixed controls as the earlier external comparisons: seed 123;
  LASSO/elastic net five-fold source lambda CV (elastic-net alpha 0.5); RF 500 trees;
  XGBoost 500 trees, depth 3, learning rate 0.01; neural maximum 100 epochs,
  patience 15, batch size 32, learning rate 0.001 and 20% source validation.
  Other settings use the repository model defaults saved with each run.
- One fixed external evaluation, **not five repeated test splits**. No target
  outcomes enter fitting or early stopping. Internal source CV follows source-wide
  marker selection and is not reported as unbiased nested validation.
- Report Pearson correlation, RMSE, MAE and mean(predicted − observed) bias on
  the 40 observed targets. Error metrics remain on the original per-mille scale.
  Keep settings fixed rather than tune repeatedly against these 40 outcomes.

## Run from the repository root

Use the existing `predictotype` Conda environment, NumPy, PLINK 1.9 and your
existing R/model packages. No GEMMA or new imputation is needed. If R dependencies
are missing: `install.packages(c("data.table", "jsonlite", "rrBLUP", "glmnet",
"ranger", "xgboost", "e1071", "keras3", "reticulate"))`.

```bash
conda activate predictotype
python scripts/arabidopsis_d13c.py prepare
python scripts/arabidopsis_d13c.py check-tools
python scripts/arabidopsis_d13c.py select
python scripts/arabidopsis_d13c.py export
```

`prepare` reads only small phenotype/ID metadata and freezes the cohort. It
reuses the cached AraPheno download or downloads it if absent. Re-running with
changed observations fails rather than silently replacing the frozen cohort.
`select` runs PLINK QC/LD only; `export` subsets existing imputed dosages.
If needed, add `--plink "$HOME/Documents/software/plink_mac_20231211/plink"`
to `check-tools` and `select`. The default is two PLINK threads.

Outputs stay outside Git under
`~/Documents/Research/data/Arabidopsis/1001_Genomes_Data/`:
`d13c-phenotype-audit/` and `atpoly-d13c-ld/`.
`atpoly-d13c-ld/selection_summary.json` reports actual SNP counts and the lower
bound for one dense genotype matrix; R/neural fitting can require several copies.
Run this after the current rainfall job if memory is limited.

Then start a **fresh R session** in the repository:

```r
source("scripts/use_conda_backend.R")
source("examples/arabidopsis_d13c_models.R")
d13c_models$summary
d13c_models$output_dir
```

The result folder contains `summary.csv`, checkpoint `metrics.csv`, all
`target_predictions.csv`, `measured_target_predictions.csv` and
`unmeasured_target_predictions.csv`. With all nine models and the baseline
successful, these contain 1,940, 400 and 1,540 prediction rows respectively.
`n_train` counts all 270 source accessions (neural fitting reserves a subset for
validation); `n_predicted=194` and `n=40`. Failed fits retain error messages.
Source-mean correlation is undefined, but its RMSE/MAE provide a useful baseline.

No GWAS is launched. Mapping these genotype-predicted values later would be
exploratory score mapping, not independent validation of trait-associated loci.

## Optional: map all 194 prediction scores

After prediction completes, this separate command runs nine exploratory target
scans, one for each model. It uses each model's **predicted** value for all 194
targets, including the 40 with known measurements. It never combines measured
outcomes with predictions. The constant source-mean baseline cannot be mapped.

```r
source("scripts/arabidopsis_d13c_gwas.R") # Defines functions only
d13c_gwas <- run_d13c_gwas(d13c_models$output_dir)
d13c_gwas$summary
d13c_gwas$output_dir
```

If you restarted R, pass the exact completed model directory instead:

```r
d13c_gwas <- run_d13c_gwas(
  "~/Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-d13c-ld/atpoly-d13c-genomewide-ld-external-models-1549829d840d6"
)
```

Only existing R packages `rrBLUP`, `data.table` and `jsonlite` are needed. No
Python backend, neural training or GEMMA is used by these scans. To explicitly
limit a later run, use `models=c("svm", "rrblup")`; the default is all nine models.

The reported prediction run retained **83,032 source-LD SNPs**. Association
mapping uses those markers, with additional target MAF ≥0.01 and nonzero-variance
checks. The final scanned count can therefore be lower. This is not a scan of
all imputed SNPs. Kinship and three genotype PCs are calculated once on the
194-target panel and shared across models; rrBLUP estimates a separate null
covariance for each score and the script runs blockwise P3D/GLS F tests.

Each model gets an `<model>_associations.csv` containing marker coordinates,
counted allele, beta, standard error and p-value. Beta is per dosage unit on the
predicted δ¹³C scale. The files include within-model Bonferroni/BH adjustment
and Bonferroni over **all requested models × retained markers**. Marker hit
counts are not independent locus counts. Failed/untestable scans do not shrink
the multiple-testing denominator. Outputs also preserve input checksums,
prediction scores, target marker QC, the shared design, null parameters and code.

**Interpretation:** these predictions are functions of the same genotypes being
scanned. Associations describe genetic signals in the models' outputs; even
corrected p-values do not provide independent evidence for δ¹³C loci or validate
the 154 unknown phenotypes. The scans do not propagate prediction/imputation
uncertainty. Kinship from the scanned panel may also absorb local signal. Model
comparisons after examining the 40-target accuracy scores remain exploratory.

### Positional gene annotation

The completed score scans have been annotated with the TAIR10 GFF3 referenced
by Landadapt. See [the annotated genes, hit overlap and CSV files](results/d13c_score_annotation/README.md).
The strict across-model set contains 23 distinct SNPs, eight of which overlap
nine genes.

The [literature assessment and GWAS method](results/d13c_score_annotation/LITERATURE.md)
explain the mixed-model scan and distinguish experimental stomatal evidence
from indirect or unverified links to δ¹³C and water-use efficiency.

Regenerate the annotation without fitting anything:

```bash
python3 scripts/annotate_d13c_gwas.py
```

## Lightweight checks without fitting

```bash
python tests/check_d13c_workflow.py
Rscript --vanilla tests/check_d13c_example.R
Rscript --vanilla tests/check_d13c_gwas.R
```

These use synthetic metadata and a mocked model runner. No real genotype
selection, model fitting, GWAS or imputation is performed by the checks.
