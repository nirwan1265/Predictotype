# Predictotype — Genomic phenotype prediction

**predictotype** is an installable R package with functions and reproducible comparisons for predicting plant phenotypes from
genetic markers. Completed benchmarks cover maize flowering time, wheat grain
yield, rice plant height, and Arabidopsis flowering time and cauline leaf number,
including prediction from 1001 Genomes into AtPolyDB.

**Transfer learning across datasets:** train nine prediction models on **1001
Genomes** genotypes and measured flowering time, then apply those trained models
to **AtPolyDB** genotypes to predict flowering time in a different accession panel.
Reference-based imputation bridges the different SNP panels. The best observed
target-panel correlation is **0.819** (LD-selected rrBLUP; 868 training accessions,
194 prediction targets). [See the transfer-learning workflow and results](#transfer-learning-train-on-1001-genomes-predict-atpolydb).
The [cauline leaf number experiment](#transfer-learning-cauline-leaf-number-from-1001-genomes-to-atpolydb)
also predicts 194 targets: 86 with measured values for evaluation and 108 without
measured values in the phenotype file.

Each experiment below has its own figure, ordered **best to worst by test
Pearson correlation**. Blue denotes **ML** (including statistical baselines such
as rrBLUP); orange denotes **DL**. For within-panel benchmarks, points are
five-split means and lines are **±1 descriptive SD**, not confidence intervals.
These methods share five outer 80/20 splits (seeds 123–127). The separate external
prediction experiments use one fixed source/target cohort and show individual
scores without SD bars. RMSE, MAE and external prediction bias are preserved in
the linked CSV tables; their rankings can differ from correlation.

## Algorithms benchmarked

| Method | R backend | Settings/design used |
|---|---|---|
| rrBLUP | `rrBLUP` | Centered marker ridge regression |
| LASSO | `glmnet` | alpha=1; lambda.min from five-fold CV inside training; maize five-split benchmark |
| Elastic net | `glmnet` | alpha=0.5; training-only five-fold lambda CV |
| Random forest | `ranger` | 500 trees; remaining regression defaults; one thread |
| XGBoost | `xgboost` | Squared-error objective; 500 rounds; depth 3; learning rate 0.01; one thread |
| SVR | `e1071` | Radial epsilon-regression; default kernel controls; training-derived input scaling |
| DNN | `keras3` | Dense 256/128/64/32, ReLU, dropout 0.1; L2=0.001 on first two layers |
| CNN | `keras3` | Conv1D filters 32/16/8; kernels 14/10/8; pooled features, dense 64/32 |
| LSTM / RNN | `keras3` | One timestep containing all marker features; LSTM 64, dense 32, linear output |

Neural models use Adamax (learning rate 0.001), batch size 32, at most 100 epochs,
and early stopping with patience 15 and best-weight restoration. They reserve
20% of outer training for validation: **176 fitting + 44 validation** for maize,
**384 fitting + 95 validation** for wheat, and **121 fitting + 30 validation** for rice. Classical models fit all outer-training
samples; no full-training neural refit follows epoch selection.

**Architecture limits:** the maize, rice and Arabidopsis CNNs use separate chromosome branches. Wheat
has no supplied genomic map, so its CNN explicitly convolves over the supplied
column order; it does not establish physical genomic neighborhoods. The RNN is
a single-step gated-vector model, not recurrence over SNP positions. Neither
architecture uses attention heads.

Also implemented, but **not included in these completed five-split benchmarks**:
gradient boosting via `gbm`, Bayesian ridge/LASSO via `BGLR`, and a DNN+RNN hybrid.
These Bayesian methods are not BayesR. Historical `src/BayesR.R` is unfinished
and is not evidence of a completed BayesR benchmark.

## Install predictotype from GitHub

**Start here:** [installation, Conda, a one-fit trial, and your own data](docs/GETTING_STARTED.md).
Includes exact CSV layouts, ID checks, genotype encodings and prediction examples.


```r
install.packages("remotes")
remotes::install_github("nirwan1265/Phentype-Prediction-using-ML-DL")
library(predictotype)

# Install the backends needed for this example:
install.packages(c("BGLR", "rrBLUP", "glmnet"))
result <- gp_wheat(models = c("rrblup", "elastic_net"), tune = TRUE)
result$summary
```

Use `gp_maize()`, `gp_wheat()` or `gp_rice()` for the three datasets, or
`gp_benchmark(X, y)` for your own data. Each supports fixed `controls`, optional
training-only `tune = TRUE`, custom `grids`, and output CSVs. `gp_fit()` retains
individual fitted models; `gp_predict()` predicts new genotypes using their
saved preprocessing. See the [package guide](docs/PACKAGE_GUIDE.md) for all three
examples, neural settings, tuning grids, installation and limitations.

These package tuning workflows are new; the figures below retain the original
fixed-setting experiments. Version 0.1.0 is distributed through GitHub.

For neural models, see the [Conda/reticulate setup guide](docs/PYTHON_SETUP.md).
It provides an environment recipe and fresh-session backend selection.

## Maize: flowering time

The TASSEL maize panel contains 281 genotyped lines; 276 have aligned, observed
**days to pollination (`dpoll`)**. Each split uses 220 training and 56 test lines.
From 3,093 starting SNPs, 48 markers with inconsistent calls are excluded;
training-only QC retains 2,515–2,532 SNPs. rrBLUP leads on mean correlation and
RMSE in this experiment. [Dataset source](https://tassel.maizegenetics.net/user_manual/appendix/tasseltutorialdatasets/).

![Maize flowering-time models ranked by mean test correlation](docs/figures/maize_benchmark.png)

*Maize flowering time: all QC-passing SNPs, mean ± SD across five repeated holdouts.*
[PDF](docs/figures/maize_benchmark.pdf) · [Summary CSV](docs/results/maize_summary.csv) · [Split scores CSV](docs/results/maize_splits.csv)

## Wheat: grain yield

The BGLR wheat dataset contains 599 lines with **standardized grain yield in
environment 1** and 1,279 pre-imputed DArT markers. Each split uses 479 training
and 120 test lines, retaining usable training-variable markers. DArT values are
0/1 presence/absence, not diploid SNP dosages. Radial SVR leads on mean
correlation, RMSE and MAE. [Dataset documentation](https://cloud.r-project.org/web/packages/BGLR/refman/BGLR.html).

![Wheat grain-yield models ranked by mean test correlation](docs/figures/wheat_benchmark.png)

*Wheat grain yield: all usable DArT markers, mean ± SD across five repeated holdouts.
CNN uses supplied column order because no genomic map is available. LASSO was
not run across five wheat splits and is omitted.*
[PDF](docs/figures/wheat_benchmark.pdf) · [Summary CSV](docs/results/wheat_summary.csv) · [Split scores CSV](docs/results/wheat_splits.csv)

## Rice: plant height

The C7AIR S4 workbook contains 7,098 SNPs across 544 accessions, with **plant height
in centimetres for 189 accessions**. Heights were measured in Beaumont, Texas,
in 2017 and averaged across two replications. Each split uses 151 training and
38 test accessions; training-only QC retains 5,471–5,546 SNPs. Missing `--` calls
become `NA`, and complementary allele encodings are reconciled with an audit
trail before training-only mean imputation. [Morales et al. (2020), S4 Table](https://doi.org/10.1371/journal.pone.0232479).

Elastic net leads on mean correlation and RMSE; XGBoost has the lowest mean MAE.
RNN leads the three neural models, but does not outperform the strongest ML
models under these settings.

![Rice plant-height models ranked by mean test correlation](docs/figures/rice_benchmark.png)

*Rice plant height: all QC-passing SNPs, mean ± SD across five repeated holdouts.
RMSE and MAE in the linked tables are in centimetres.*
[PDF](docs/figures/rice_benchmark.pdf) · [Summary CSV](docs/results/rice_summary.csv) · [Split scores CSV](docs/results/rice_splits.csv)

## Arabidopsis: flowering time (FT10)

AtPolyDB (call method 75, Horton et al.) provides 214,051 SNPs for 1,307
accessions, but only 194 have observed FT10 values in this archive. We selected
10,000 markers by even spacing along chromosome/position-sorted marker indices,
independently of phenotype values, then applied training-only missingness and
MAF filtering. Each split has 155 training and 39 test accessions; neural models
reserve 31 of the 155 training samples for early stopping. This is a fixed-setting
comparison, not a full-training neural refit or a tuning experiment.
[Dataset and publication details](https://easygwas.biochem.mpg.de/data/public/dataset/view/1/)
· [Archived PLINK download](https://zenodo.org/records/5596117).

The one-step RNN leads on mean correlation (0.730), RMSE (10.820) and MAE
(8.569), compared with rrBLUP (0.712, 11.210 and 8.740). These modest differences
are descriptive; the overlapping holdouts do not establish statistical superiority.
This cross-dataset result does not show that more SNPs improve neural prediction:
species, trait, sample size and genetic architecture also changed. A marker-density
experiment must vary marker count within this same dataset and sample splits.

![Arabidopsis FT10 models ranked by mean test correlation](docs/figures/arabidopsis_benchmark.png)

*FT10: nine models on five matching splits, mean ± descriptive SD. CNN uses the
real chromosome map; RNN is a single-timestep LSTM.*
[PDF](docs/figures/arabidopsis_benchmark.pdf) · [Summary CSV](docs/results/arabidopsis_summary.csv) · [Split scores CSV](docs/results/arabidopsis_splits.csv)

To reproduce from the downloaded archive, run the preparation command in Terminal,
then the R commands from the repository root. Input tables stay in Downloads:

```sh
python3 scripts/prepare_atpoly_ft10.py
```

```r
source("scripts/use_conda_backend.R")
source("examples/arabidopsis_ft10_five_splits.R")
# Set this to the output directory printed above:
Sys.setenv(ATPOLY_BASELINE_DIR = arabidopsis_ft10$output_dir)
source("examples/arabidopsis_ft10_ml_five_splits.R")
arabidopsis_ft10_ml$combined_summary
```

## Transfer learning: train on 1001 Genomes, predict AtPolyDB

**1001 Genomes genotypes + measured flowering time → trained prediction model →
AtPolyDB genotypes → predicted AtPolyDB flowering time.**

The task is to predict flowering time in a different Arabidopsis dataset using
what the model learned from 1001 Genomes. Here, **transfer learning means direct
application of source-trained predictors across datasets**, with no target-data
fine-tuning. The same workflow is evaluated with six statistical/ML models and
three neural networks.

| Stage | Dataset | What happens |
|---|---|---|
| Train | **1001 Genomes: 868 accessions** | Learn the relationship between source genotypes and measured flowering time. SNP selection and model fitting use source data. |
| Predict | **AtPolyDB: 194 accessions** | Apply the trained model to imputed target genotypes to predict flowering time. |
| Evaluate | **The same 194 AtPolyDB accessions** | Compare predictions with measured target flowering time, withheld from model fitting. |

Reference-based imputation supplies target dosages at additional source-panel
SNP positions, allowing the trained models to use features beyond the original
shared SNPs. All exact target IDs were excluded from phenotype training and the
imputation reference. No offset correction uses target phenotypes. Each experiment
uses this same fixed source/target cohort, not five random splits.

Both datasets label the trait **FT10**, but the source endpoint is days to the
first open flower and the target endpoint is days to the first buds. Their
measurement difference and growing conditions limit absolute agreement. Positive
**bias = mean(predicted − observed)** means predictions are later than observed.
The source-mean baseline has RMSE **26.947 days**, MAE **24.555 days**, and bias
**+20.253 days**. Its correlation is undefined, so it appears in the CSVs but not
the correlation plots. See the [genome-wide selection methods](docs/ARABIDOPSIS_LD_GWAS_COMPARISON.md).

### Genome-wide transfer: LD-selected SNPs

The imputation-quality pool contains **2,993,500 SNPs**, of which **2,971,232**
pass source-training QC. Source-only LD pruning (50 kb window, step 1,
r² = 0.2) retains **141,491 SNPs**, with no subsequent marker cap. rrBLUP leads
this arm on correlation (**0.819**), RMSE (**19.984 days**) and MAE
(**17.980 days**), with bias **+17.150 days**.

![LD-selected flowering-time transfer ranked by external test correlation](docs/figures/ft10_transfer_ld.png)

*Train on 868 1001 Genomes accessions; predict 194 AtPolyDB accessions.
Genome-wide LD arm: 141,491 SNPs.
Individual external correlations. SNP selection uses source genotypes; the
initial imputation-quality pool also uses target genotype information.*
[PDF](docs/figures/ft10_transfer_ld.pdf) · [Results CSV](docs/results/ft10_transfer/ld_summary.csv)

### Genome-wide transfer: training-only GWAS-selected SNPs

A mixed-model GWAS using the **868 source outcomes**, source kinship and three
source PCs retains **165,144 SNPs** at nominal **p < 0.05** from the full source-QC
pool. This is a predictive filter, not genome-wide significance. LD and GWAS are
separate selection arms; the GWAS set is not the intersection with LD pruning.

XGBoost has the highest correlation (**0.818**), closely followed by rrBLUP
(**0.813**) and the one-step RNN (**0.811**). rrBLUP has the lowest RMSE
(**19.595 days**) and MAE (**17.584 days**), with bias **+16.633 days**.

![GWAS-selected flowering-time transfer ranked by external test correlation](docs/figures/ft10_transfer_gwas.png)

*Train on 868 1001 Genomes accessions; predict 194 AtPolyDB accessions.
Genome-wide GWAS arm: 165,144 SNPs and
individual external correlations. Target phenotypes are used for scoring only.
Different marker counts are part of the two selection strategies, not a controlled
marker-density comparison.*
[PDF](docs/figures/ft10_transfer_gwas.pdf) · [Results CSV](docs/results/ft10_transfer/gwas_summary.csv)

Substantial positive bias remains in both genome-wide experiments. These
descriptive rankings do not establish statistical superiority. Exact-ID exclusion does not resolve
aliases or near-duplicates, and imputation DR2 is estimated quality rather than
measured target accuracy. Reusing these target results to choose the next model
or setting makes this panel development data; final claims need new evaluation.

[All transfer scores](docs/results/ft10_transfer/summary.csv) ·
[All target predictions](docs/results/ft10_transfer/target_predictions.csv) ·
[Original outputs and provenance](docs/results/ft10_transfer/README.md).

## Transfer learning: cauline leaf number from 1001 Genomes to AtPolyDB

**Train on 818 1001 Genomes accessions → predict cauline leaf number for 194
AtPolyDB accessions → evaluate against the 86 available measured values.**

Cauline leaf number (**CL**, [AraPheno phenotype 705](https://arapheno.1001genomes.org/phenotype/705/))
is the number of leaves on the flowering stem. Nine source-trained models use
**141,292 LD-selected SNPs** to predict the imputed AtPoly genotypes. The other
**108 targets have no measured CL in this phenotype file**: their predictions
are saved, but they do not contribute to the accuracy scores. All exact target
IDs are excluded from source training; target outcomes are withheld from fitting.

This experiment transfers prediction across genotype panels using held-out
accessions. Source and measured-target outcomes come from the **same phenotype
study**, so it is not independent replication in another growing experiment.
It uses one fixed cohort, not five random splits. Source-only QC and LD pruning
(50 kb window, step 1, r² = 0.2) define the prediction markers; no GWAS-selected
results are included in this comparison. Neural models reserve 20% of source
samples for early stopping; the RNN is a one-step LSTM.

rrBLUP leads this LD comparison on correlation (**0.736**), RMSE (**4.113 leaves**)
and MAE (**2.928 leaves**), with mean bias **+0.206 leaves**. The source-mean baseline
has RMSE **5.817 leaves** and MAE **4.343 leaves**. These are descriptive results
on 86 evaluated accessions, not evidence of universal model superiority.

![Cauline leaf number LD models ranked by held-out target correlation](docs/figures/cl_transfer_ld.png)

*Cauline leaf number: 818 source-training accessions, 194 AtPoly predictions,
86 measured targets used for scoring, and 141,292 LD-selected SNPs. Ranked by
Pearson correlation, with blue for ML/statistical methods and orange for DL.
One fixed evaluation; no between-split SD bars. The constant source-mean baseline
has undefined correlation and is retained in the CSVs.*
[PDF](docs/figures/cl_transfer_ld.pdf) · [Results CSV](docs/results/cl_ld/summary.csv) ·
[All target predictions](docs/results/cl_ld/target_predictions.csv) ·
[Original outputs and provenance](docs/results/cl_ld/README.md)

### Exploratory mapping of transferred prediction scores

Completed δ¹³C and stomatal-density experiments trained models on measured
1001 Genomes accessions and predicted 194 AtPoly targets. Accuracy was evaluated
on 40 and 44 separately measured targets, respectively. Subsequent mixed-model
scans mapped each model's predicted scores, not independently measured phenotypes.

- [δ¹³C gene annotations and literature evidence](docs/results/d13c_score_annotation/README.md)
- [Stomatal-density gene annotations and literature evidence](docs/results/stomatal_density_score_annotation/README.md)
- [Prediction metrics, observed pattern and interpretation](docs/results/transfer_candidate_review/README.md)

Some neural-network score hits overlap or lie near biologically relevant genes,
despite modest held-out prediction accuracy. This motivates follow-up; it does
not establish superior neural-network gene discovery or validate the unmeasured
phenotypes. All-model results and the limitations of genotype-derived score
mapping are retained in the linked reports.

The next prepared experiment is [stomatal size](docs/ARABIDOPSIS_STOMATAL_SIZE.md):
286 source accessions, 44 measured targets for evaluation and 150 unmeasured
targets, using source-only QC/LD and nine models. Scripts are ready; training
has not been run.

## Saved results and figure code

- [Combined summary CSV](docs/results/benchmark_summary.csv): 36 dataset/selection/model combinations, including all three rice neural networks.
- [Combined split scores CSV](docs/results/benchmark_splits.csv): 180 unique scores; repeated rrBLUP baselines count only once.
- [Original run CSV archives](docs/results/runs/): all 15 completed five-split runs, including test predictions, original summaries and paired comparisons.
- [Export script](scripts/export_benchmark_results.py): rebuilds tables and archives from the named local runs; checks duplicated baseline scores for agreement.
- [Figure script](scripts/plot_benchmarks.R): uses ggplot2 and the supplied 24-point theme; creates one PNG/PDF per experiment with captions in this README and no embedded titles.
- [FT10 transfer archive](docs/results/ft10_transfer/README.md): 30 scores (nine models plus a source-mean baseline for each of three experiments) and 5,820 target predictions, kept separate from the five-split results.
- [Transfer export script](scripts/export_ft10_transfer_results.py) verifies all saved metrics against individual predictions; [transfer figure script](scripts/plot_ft10_transfer.R) uses the same supplied theme for three separate PNG/PDF figures.
- [Cauline leaf number LD archive](docs/results/cl_ld/README.md): 10 scores including the source-mean baseline and 1,940 predictions, with missing outcomes preserved. [Export script](scripts/export_cl_ld_results.py) and [figure script](scripts/plot_cl_ld.R).

To regenerate figures from committed CSVs (no model fitting):

```r
# If needed: install.packages("ggplot2")
source("scripts/plot_benchmarks.R")
source("scripts/plot_ft10_transfer.R")
source("scripts/plot_cl_ld.R")
```

To re-export from the original local run folders:

```sh
python3 scripts/export_benchmark_results.py
python3 scripts/export_ft10_transfer_results.py
python3 scripts/export_cl_ld_results.py
```

The CSV archives preserve numerical outputs, not fitted models or raw genotype
matrices; those remain in the local run folders. RMSE/MAE across different trait
scales should not be compared directly.

## Within-panel preprocessing and evaluation

1. Read marker calls with an explicit encoding and align samples by ID.
2. Treat documented missing calls as `NA`, never automatically as reference.
   In maize, exclude and report 48 markers whose calls conflict with their
   declared alleles; do not guess a strand correction or alternate genotype.
3. Split samples 80/20 with seeds **123–127**. Within training, remove constant,
   insufficiently observed, or excessively missing markers. Maize, rice and Arabidopsis additionally
   uses MAF ≥0.05; wheat DArT does not use this diploid SNP filter.
4. Learn marker means and scaling from training samples and apply those same
   values to test data. Full-marker comparisons do not use phenotype-based
   feature selection. The archived GWAS-selection comparison uses only training outcomes.
5. Evaluate each method on matching test samples. Save predictions, marker order,
   QC, settings, sample IDs, and software versions; failures remain visible.

The five splits are repeated random holdouts, **not independent replicates**.
Means/SDs describe these runs; no formal significance or universal superiority
is claimed. The test splits were reused while exploring model families, so a
new final test set or nested validation is needed for model-selection claims.
Neural stopping and glmnet tuning happen after outer-training preprocessing;
their internal validation scores are tuning aids, not independently preprocessed
accuracy estimates. Random splitting can share relatives/population structure
between sets; group-based holdouts address a different, harder transfer task.

The user executed the preprocessing checks, rrBLUP adapter check and benchmark
scripts. The published numbers were collected from saved summaries and per-split
outputs; duplicated rrBLUP baselines were checked for agreement. The assistant
rendered the figures from saved CSVs without rerunning training or GWAS.

## Running the experiments

See [example commands](docs/EXAMPLE_COMMANDS.md) for package installation, all
maize/wheat/rice scripts and baseline-path settings. The [detailed run guide](docs/RUN_GUIDE.md)
provides additional implementation details for the earlier maize/wheat examples.
Scripts in `examples/` fit models only when you run them; source-only functions
live in `R/`. Preprocessing checks are in `tests/`.

## What these experiments establish

These fixed-setting exploratory benchmarks favour different models in different
datasets. The one-step RNN leads the Arabidopsis FT10 comparison on mean correlation, RMSE and MAE; classical methods lead the other datasets.
A larger marker panel or a mapping population would be a new experiment, not a
guarantee that DL wins. Future comparisons should predefine tuning and reserve
independent evaluation data, with population/family holdouts where relevant.

The external flowering-time experiments show useful ranking across studies,
alongside large systematic prediction offsets. The LD arm favors rrBLUP; in the
GWAS arm XGBoost leads correlation and rrBLUP leads RMSE/MAE. These external
results assess a different task from the within-panel five-split benchmarks.

Future large-panel prediction experiments will use genotype QC and LD pruning
as the default marker-selection workflow, without an additional GWAS-selection
arm. Completed GWAS comparisons remain available in the results archives.

## References

- [TASSEL tutorial panel](https://tassel.maizegenetics.net/user_manual/appendix/tasseltutorialdatasets/)
- [BGLR package and wheat data](https://cloud.r-project.org/web/packages/BGLR/refman/BGLR.html)
- [rrBLUP](https://cran.r-project.org/package=rrBLUP)
- [glmnet](https://cran.r-project.org/package=glmnet), [ranger](https://cran.r-project.org/package=ranger), [XGBoost](https://cran.r-project.org/package=xgboost), [e1071](https://cran.r-project.org/package=e1071)
- [Keras 3 for R](https://keras3.posit.co/)
- [GWAS-based feature selection and independent evaluation](https://pmc.ncbi.nlm.nih.gov/articles/PMC4476450/)
