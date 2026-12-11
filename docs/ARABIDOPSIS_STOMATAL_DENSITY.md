# Stomatal density: 1001 Genomes to AtPoly

This next experiment predicts **stomatal density** using measured source labels
from [AraPheno 748](https://arapheno.1001genomes.org/phenotype/748/).
These are microscopy-based accession means from seven-week-old plants in the
Dittberner et al. study. The original paper specifies **stomata per mm²**;
AraPheno's unit ontology is less specific. Use the published values without
rescaling or log transformation for this initial regression comparison.
[Original study](https://greymonroe.github.io/assets/pubs/mec.14838.pdf).

Stomatal density is related to gas-exchange anatomy, but is not itself WUE or
drought tolerance. The original study did not find a significant density–δ¹³C
correlation. This is a separate outcome, not a replacement label for δ¹³C, and
we do not assume any model will perform better on it.

## Audited cohort

The header of `~/Downloads/AtPolyDB_call_method_75_Horton2012.tar.gz`'s
`phenotypes.pheno` was checked on 10 December 2026: stomatal density is absent.
However, separate AraPheno measurements exist for some of our target accessions.

| Role | Accessions |
|---|---:|
| Source with measured density and local 1001 genotypes, excluding every target | 286 |
| AtPoly targets with separate AraPheno measurements, held out for scoring | 44 |
| AtPoly targets without measurements in this phenotype dataset | 150 |
| All predicted AtPoly targets | 194 |

There are 330 distinct measured accessions in the cached phenotype download.
Exact source/target ID overlap is zero. The 44 observed targets never enter
prediction fitting, early stopping or marker selection. Only these 44 contribute
to correlation, RMSE, MAE and bias. The other 150 receive predictions with
observed values left as `NA`. No accuracy can be measured for those 150.

Source and held-out measurements come from the same growth experiment. This is
accession/genotyping-platform transfer, not validation in an independent growing
environment. Exact-ID exclusion does not eliminate aliases or close relatives.

## Fixed comparison

- Reuse completed target imputation; eligible markers are observed anchors or
  imputed sites with estimated Beagle DR2 ≥0.8.
- Recalculate source-only QC and LD for this cohort: MAF ≥0.01, missingness ≤0.05,
  50 kb window, step 1, r²=0.2. **No GWAS selection and no SNP cap.**
- Learn genotype missing-value means and unusable-marker exclusions from source
  training accessions. The final marker count is known only after selection.
- Compare rrBLUP, LASSO, elastic net, random forest, XGBoost, SVM, DNN, CNN and
  one-step LSTM/RNN, plus a source-mean baseline, using the existing controls.
- Seed 123; LASSO/elastic-net five-fold source lambda CV; elastic-net alpha 0.5;
  random forest 500 trees; XGBoost 500 trees, depth 3, learning rate 0.01;
  neural maximum 100 epochs, patience 15, batch size 32, learning rate 0.001,
  with source-only validation. No target-label tuning.
- One fixed external evaluation, not five repeated outer splits. Source-wide
  marker selection precedes internal CV; internal scores are not presented as
  unbiased nested-validation estimates.
- Compare error metrics with the source-mean baseline as well as correlation.
  No predicted-score GWAS is launched by this workflow.

## Run locally

The metadata cohort is already prepared. These commands are safe to repeat with
unchanged inputs. Run from the repository root in your existing environment:

```bash
conda activate predictotype
python scripts/arabidopsis_stomatal_density.py prepare
python scripts/arabidopsis_stomatal_density.py check-tools
python scripts/arabidopsis_stomatal_density.py select
python scripts/arabidopsis_stomatal_density.py export
```

Then start a fresh R session in the repository:

```r
source("scripts/use_conda_backend.R")
source("examples/arabidopsis_stomatal_density_models.R")
stomatal_density_models$summary
stomatal_density_models$output_dir
```

No new dependencies beyond the working δ¹³C setup: Python/NumPy, PLINK 1.9,
and R packages `data.table`, `jsonlite`, `rrBLUP`, `glmnet`, `ranger`, `xgboost`,
`e1071`, `keras3` and `reticulate`, with the existing TensorFlow backend.
Use the Conda Python, not an unrelated system Python lacking NumPy.
If PLINK discovery fails, add
`--plink "$HOME/Documents/software/plink_mac_20231211/plink"` to `check-tools`
and `select`. GEMMA is not needed.

Data and run outputs remain outside Git under
`~/Documents/Research/data/Arabidopsis/1001_Genomes_Data/`:

- `stomatal-density-phenotype-audit/`: cached raw observations, frozen cohort,
  source/target label CSVs, checksums and cohort summary.
- `atpoly-stomatal-density-ld/`: selection settings, SNP list, exported panel
  and subsequent model result directories.

The model run saves `summary.csv`, checkpoint metrics, all target predictions,
and separate `measured_target_predictions.csv` and
`unmeasured_target_predictions.csv`. With nine models and the baseline successful,
these separate prediction tables contain 440 and 1,500 rows respectively.

## Checks performed without model fitting

Metadata preparation confirmed the cohort above. Synthetic checks cover missing
and invalid labels, duplicate accessions, source/target exclusion, frozen cohort
protection, LD-only command dispatch, and separate measured/unmeasured outputs.
The R example test replaces the model runner with a stub; it fits no models.

```bash
python tests/check_stomatal_density_workflow.py
Rscript --vanilla tests/check_stomatal_density_example.R
```

QC/LD selection, genotype export, imputation, prediction fitting and GWAS were
not run while preparing this experiment.

## Optional: GWAS of all nine predicted scores

After prediction completes, run this separate script in R from the repository
root. Sourcing it defines functions only; the next call starts the scans.

```r
source("scripts/arabidopsis_stomatal_density_gwas.R")
stomatal_density_gwas <- run_stomatal_density_gwas(
  stomatal_density_models$output_dir
)
stomatal_density_gwas$summary
stomatal_density_gwas$output_dir
```

If R was restarted, use the completed run directory directly:

```r
source("scripts/arabidopsis_stomatal_density_gwas.R")
stomatal_density_gwas <- run_stomatal_density_gwas(
  "~/Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-stomatal-density-ld/atpoly-stomatal-density-genomewide-ld-external-models-154982d6b09e4"
)
```

Only `rrBLUP`, `data.table` and `jsonlite` are needed; these are already part of
the prediction setup. Neither TensorFlow nor GEMMA is used by the scans.

All nine prediction models are included by default. For each model the outcome
is its predicted density for **all 194 targets**, including the 44 with measured
values. Measured values are not substituted or used by these scans. The constant
source-mean baseline is excluded; a constant fitted-model score is reported as
a failed scan rather than assigned spurious associations.

The completed prediction panel contains **85,815 SNPs**. The scans start with
that exact panel, then apply target MAF ≥0.01 and nonzero-variance checks, so the
final count may be smaller. They do not scan every imputed SNP or perform another
phenotype-based marker selection.

Every score uses the same mixed-model procedure: shared target kinship and
three genotype PCs; a separate rrBLUP null fit per outcome; then blockwise
P3D-style GLS F tests. SNP beta coefficients are per dosage unit, in stomata/mm².
This reuses the tested engine from the δ¹³C scans. No prediction models are
retrained, and no chromosome-specific/LOCO kinship is used.

Outputs are saved in a new `stomatal-density-predicted-score-gwas-*` directory
inside the prediction run. They include per-model association CSVs, summary
counts, predicted scores, marker QC, design/settings, null parameters, input
checksums and script snapshots. Both within-model Bonferroni/BH and Bonferroni
across all requested models × scanned markers are saved. The latter is the
primary threshold for across-model candidate annotation; hit counts are SNP
counts, not independent loci. Untestable markers and failed scans do not reduce
the multiple-testing denominator.

**Interpretation:** this is exploratory mapping of genotype-derived scores.
Kinship, PCs and adjusted p-values do not remove the circularity or propagate
prediction/imputation uncertainty. Associations are not independent evidence
for stomatal-density loci, and more hits do not imply a more accurate predictor.

A synthetic check replaces both the null fitter and association calculations
with stubs; no real scan or model fitting occurs:

```r
source("tests/check_stomatal_density_gwas.R")
```

## Completed gene annotation and literature review

The completed scans tested 82,189 SNPs per model. Across-nine-model Bonferroni
correction retained 111 distinct SNPs (120 model–SNP associations); 37 SNPs
overlap 37 genes, and ±10 kb windows contain 573 candidate genes.

The [annotation report and CSV tables](results/stomatal_density_score_annotation/README.md)
use the same TAIR10 GFF3 as the δ¹³C analysis. The
[literature note](results/stomatal_density_score_annotation/LITERATURE.md)
separates development/density evidence for nearby MYB16, HDA6 and CMT3 from
guard-cell physiology evidence for CAX3, CPK13 and other candidates. These are
exploratory positional candidates, not independently validated density loci.

To regenerate positional tables from the saved scans, without refitting models
or rerunning GWAS:

```bash
python scripts/annotate_stomatal_density_gwas.py
```

Literature evidence is saved separately as a dated, manually curated CSV and
Markdown note; it must be reviewed again if the input scan or gene window changes.
