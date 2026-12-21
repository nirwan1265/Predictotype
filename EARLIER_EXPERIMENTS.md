> **Earlier experiments** · [Current model, benchmarks and methods](README.md)

# Predictotype — Genomic phenotype prediction

**Contents:** [A. Overview](#section-a) · [B. Algorithms and benchmarks](#section-b) · [C. Transfer across populations](#section-c) · [D. Landraces](#section-d) · [E. Data and methods](#section-e) · [F. References](#references)

<a id="section-a"></a>
## A. Overview

_Predictotype_ is an R package containing tools for genotype preprocessing,
phenotype prediction, model tuning and benchmarking. Statistical and machine-learning predictors include rrBLUP,
LASSO, elastic net, random forest, XGBoost and support vector regression, alongside
our implementations of three neural-network architectures: **DNN, CNN and RNN**.

We compared predictions with measured phenotypes in **maize, wheat, rice and
Arabidopsis**, covering flowering time, grain yield and plant height. Different
models perform best in different datasets and traits. We also apply models
trained in one population to predict phenotypes in another, and run GWAS to
map associated variants and nominate nearby candidate genes. Associations with
predicted scores describe model-derived genetic signals; they are not
independent confirmation of measured-trait associations.

**Cross-population prediction experiments:**

- **Arabidopsis 1001 Genomes → AtPolyDB**
  - Phenotypes: flowering time, cauline leaf number, carbon isotope composition,
    stomatal density, stomatal size and raffinose at 32°C.
  - Measured target values are available for all or a subset of accessions,
    allowing prediction–measurement correlations and errors to be evaluated.
  - [Arabidopsis transfer experiments](#transfer-learning-across-populations).
- **Maize Ames → Goodman**
  - Phenotypes: flowering time and plant height; the height example uses a
    regional genotype panel, as described in its section.
  - Measured target values are available for evaluation.
  - [Maize transfer results](#maize-transfer-learning-flowering-time-from-ames-to-goodman).
- **Maize Ames → Romero Navarro landraces**
  - Phenotypes: flowering time, yield, saccharification and grain minerals.
  - Individual target values are unavailable for these evaluations, so target
    prediction accuracy cannot be calculated. Predicted-score GWAS supplies
    candidate hypotheses. [Selected landrace findings](#transfer-learning-to-landraces).
- **Sorghum SAP → Lasky landraces**
  - Phenotypes: 17 lipid class sums under CTL-like and LIN-like trials, with
    derived lipid ratios.
  - Target lipids are unmeasured; correlations with real lipid values cannot
    be calculated. [Selected lipid candidates](#sorghum-sap--lasky-landraces).

<a id="install-predictotype-from-github"></a>
<a id="installation"></a>
### Install predictotype from GitHub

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

<a id="algorithms-benchmarked"></a>
<a id="section-b"></a>
## B. Algorithms and benchmarks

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

<details>
<summary><strong>Neural-network architectures and training settings</strong></summary>

- **DNN — dense neural network.** All retained markers enter a vector input.
  Four fully connected layers contain 256, 128, 64 and 32 units with ReLU
  activation. Dropout of 0.1 follows the first hidden layer, and L2
  regularization of 0.001 applies to the first two layers. A single linear
  output predicts the quantitative phenotype. This learns weighted nonlinear
  combinations of markers without assuming neighboring markers form a sequence.
- **CNN — chromosome-aware convolutional neural network.** Where a genomic
  map is available, markers are ordered by chromosome and position and each
  chromosome has its own branch. Three one-dimensional convolutions use
  32/16/8 filters, kernel widths 14/10/8 and strides 4/3/2, with ReLU and
  same padding. Dropout of 0.2 follows the first convolution. Global average
  pooling summarizes each chromosome, branch outputs are concatenated, and
  dense layers of 64 and 32 units, with batch normalization between them,
  feed a linear prediction. Kernels operate on marker order, not fixed physical
  distances. Wheat lacks a genomic map, so its CNN uses supplied column order
  rather than established chromosome neighborhoods.
- **RNN — single-step LSTM network.** The full marker vector is reshaped into
  one timestep, passed through an LSTM with 64 units, and followed by a
  32-unit ReLU dense layer and a linear output. Its gates provide a nonlinear
  transformation of the genotype vector. This implementation does not recur
  across SNP positions or learn a multi-step genomic sequence. These three
  architectures do not use attention heads.

Shared fixed benchmark settings are Adamax with learning rate 0.001, batch
size 32, mean squared error loss, at most 100 epochs, and early stopping with
patience 15 and restoration of the best validation weights. Neural models
reserve 20% of each outer training set for validation: **176 fitting + 44
validation** maize samples, **384 + 95** wheat samples and **121 + 30** rice
samples. Classical models fit the full outer training set. These plotted
benchmarks do not perform a full-training neural refit after epoch selection.
Package controls permit tuning; the figures retain the documented run settings.

</details>

<a id="benchmarking-prediction-algorithms"></a>
<a id="benchmark-design"></a>
### Benchmark design

We compared the algorithms on matching train/test splits within each dataset,
using measured phenotypes to calculate correlation, RMSE and MAE. The figures
rank models by mean test correlation; **black points and lines** show the mean
and descriptive ±1 SD across five repeated holdouts. These overlapping splits
do not establish statistical superiority of one method.

- **Maize:** days to pollination; rrBLUP leads this benchmark.
- **Wheat:** grain yield; radial SVR leads.
- **Rice:** plant height; elastic net leads on correlation and RMSE.
- **Arabidopsis:** FT10 flowering time; the one-step RNN leads descriptively.

The different rankings motivate comparing multiple models for each trait and
population. All numerical results remain in the linked CSV tables.

<a id="maize-flowering-time"></a>
<a id="benchmark-maize"></a>
### B.1 Maize: flowering time

The TASSEL maize panel contains 281 genotyped lines; 276 have aligned, observed
**days to pollination (`dpoll`)**. Each split uses 220 training and 56 test lines.
From 3,093 starting SNPs, 48 markers with inconsistent calls are excluded;
training-only QC retains 2,515–2,532 SNPs. rrBLUP leads on mean correlation and
RMSE in this experiment. [Dataset source](https://tassel.maizegenetics.net/user_manual/appendix/tasseltutorialdatasets/).

![Maize flowering-time models ranked by mean test correlation](manuscript/results/figures/maize_benchmark.png)

*Maize flowering time: all QC-passing SNPs, mean ± SD across five repeated holdouts.*
[PDF](manuscript/results/figures/maize_benchmark.pdf) · [Summary CSV](docs/results/maize_summary.csv) · [Split scores CSV](docs/results/maize_splits.csv)

<a id="rice-plant-height"></a>
<a id="benchmark-rice"></a>
### B.2 Rice: plant height

The C7AIR S4 workbook contains 7,098 SNPs across 544 accessions, with **plant height
in centimetres for 189 accessions**. Heights were measured in Beaumont, Texas,
in 2017 and averaged across two replications. Each split uses 151 training and
38 test accessions; training-only QC retains 5,471–5,546 SNPs. Missing `--` calls
become `NA`, and complementary allele encodings are reconciled with an audit
trail before training-only mean imputation. [Morales et al. (2020), S4 Table](https://doi.org/10.1371/journal.pone.0232479).

Elastic net leads on mean correlation and RMSE; XGBoost has the lowest mean MAE.
RNN leads the three neural models, but does not outperform the strongest other
models under these settings.

![Rice plant-height models ranked by mean test correlation](manuscript/results/figures/rice_benchmark.png)

*Rice plant height: all QC-passing SNPs, mean ± SD across five repeated holdouts.
RMSE and MAE in the linked tables are in centimetres.*
[PDF](manuscript/results/figures/rice_benchmark.pdf) · [Summary CSV](docs/results/rice_summary.csv) · [Split scores CSV](docs/results/rice_splits.csv)

<a id="wheat-grain-yield"></a>
<a id="benchmark-wheat"></a>
### B.3 Wheat: grain yield

The BGLR wheat dataset contains 599 lines with **standardized grain yield in
environment 1** and 1,279 pre-imputed DArT markers. Each split uses 479 training
and 120 test lines, retaining usable training-variable markers. DArT values are
0/1 presence/absence, not diploid SNP dosages. Radial SVR leads on mean
correlation, RMSE and MAE. [Dataset documentation](https://cloud.r-project.org/web/packages/BGLR/refman/BGLR.html).

![Wheat grain-yield models ranked by mean test correlation](manuscript/results/figures/wheat_benchmark.png)

*Wheat grain yield: all usable DArT markers, mean ± SD across five repeated holdouts.
CNN uses supplied column order because no genomic map is available. LASSO was
not run across five wheat splits and is omitted.*
[PDF](manuscript/results/figures/wheat_benchmark.pdf) · [Summary CSV](docs/results/wheat_summary.csv) · [Split scores CSV](docs/results/wheat_splits.csv)

<a id="arabidopsis-flowering-time-ft10"></a>
<a id="benchmark-arabidopsis"></a>
### B.4 Arabidopsis: flowering time (FT10)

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

![Arabidopsis FT10 models ranked by mean test correlation](manuscript/results/figures/arabidopsis_benchmark.png)

*FT10: nine models on five matching splits, mean ± descriptive SD. CNN uses the
real chromosome map; RNN is a single-timestep LSTM.*
[PDF](manuscript/results/figures/arabidopsis_benchmark.pdf) · [Summary CSV](docs/results/arabidopsis_summary.csv) · [Split scores CSV](docs/results/arabidopsis_splits.csv)

<a id="transfer-learning-across-populations"></a>
<a id="section-c"></a>
## C. Transfer learning across populations

Source-trained models are applied to a target genotype panel after marker
harmonization and reference-based imputation. Target phenotypes are withheld
from fitting. When measurements are available, we assess correlation and
prediction error; for unphenotyped targets, we report predictions and
exploratory predicted-score GWAS without claiming measured accuracy.

- **1001 Genomes → AtPolyDB:** flowering, leaf number, isotope composition,
  stomatal traits and raffinose; measured target subsets support evaluation.
- **Ames → Goodman:** measured flowering time and height support evaluation.
- **Ames → maize landraces, and SAP → sorghum landraces:** target measurements
  are unavailable for these evaluations. [Candidate case studies](#transfer-learning-to-landraces)
  connect predicted-score associations to published biology.

GWAS plots combine model predictions on a shared genomic axis. Points below
Bonferroni significance are grey; larger points above the line are colored by
algorithm. Corrections retain the original tested marker/model family. Measured
phenotype scans are labeled separately, since predicted-score GWAS cannot
independently validate the predictions that generated the scores.

<a id="transfer-learning-train-on-1001-genomes-predict-atpolydb"></a>
<a id="transfer-ft10"></a>
### C.1 Arabidopsis: flowering time — 1001 Genomes → AtPolyDB

**1001 Genomes genotypes + measured flowering time → trained prediction model →
AtPolyDB genotypes → predicted AtPolyDB flowering time.**

The task is to predict flowering time in a different Arabidopsis dataset using
what the model learned from 1001 Genomes. Here, **transfer learning means direct
application of source-trained predictors across datasets**, with no target-data
fine-tuning. The same workflow is evaluated with six statistical and machine-learning models and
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

#### Genome-wide transfer: LD-selected SNPs

The imputation-quality pool contains **2,993,500 SNPs**, of which **2,971,232**
pass source-training QC. Source-only LD pruning (50 kb window, step 1,
r² = 0.2) retains **141,491 SNPs**, with no subsequent marker cap. rrBLUP leads
this arm on correlation (**0.819**), RMSE (**19.984 days**) and MAE
(**17.980 days**), with bias **+17.150 days**.

![LD-selected flowering-time transfer ranked by external test correlation](manuscript/results/figures/ft10_transfer_ld.png)

*Train on 868 1001 Genomes accessions; predict 194 AtPolyDB accessions.
Genome-wide LD arm: 141,491 SNPs.
Individual external correlations. SNP selection uses source genotypes; the
initial imputation-quality pool also uses target genotype information.*
[PDF](manuscript/results/figures/ft10_transfer_ld.pdf) · [Results CSV](docs/results/ft10_transfer/ld_summary.csv)

#### Genome-wide transfer: training-only GWAS-selected SNPs

A mixed-model GWAS using the **868 source outcomes**, source kinship and three
source PCs retains **165,144 SNPs** at nominal **p < 0.05** from the full source-QC
pool. This is a predictive filter, not genome-wide significance. LD and GWAS are
separate selection arms; the GWAS set is not the intersection with LD pruning.

XGBoost has the highest correlation (**0.818**), closely followed by rrBLUP
(**0.813**) and the one-step RNN (**0.811**). rrBLUP has the lowest RMSE
(**19.595 days**) and MAE (**17.584 days**), with bias **+16.633 days**.

![GWAS-selected flowering-time transfer ranked by external test correlation](manuscript/results/figures/ft10_transfer_gwas.png)

*Train on 868 1001 Genomes accessions; predict 194 AtPolyDB accessions.
Genome-wide GWAS arm: 165,144 SNPs and
individual external correlations. Target phenotypes are used for scoring only.
Different marker counts are part of the two selection strategies, not a controlled
marker-density comparison.*
[PDF](manuscript/results/figures/ft10_transfer_gwas.pdf) · [Results CSV](docs/results/ft10_transfer/gwas_summary.csv)

Substantial positive bias remains in both genome-wide experiments. These
descriptive rankings do not establish statistical superiority. Exact-ID exclusion does not resolve
aliases or near-duplicates, and imputation DR2 is estimated quality rather than
measured target accuracy. Reusing these target results to choose the next model
or setting makes this panel development data; final claims need new evaluation.

[All transfer scores](docs/results/ft10_transfer/summary.csv) ·
[All target predictions](docs/results/ft10_transfer/target_predictions.csv) ·
[Original outputs and provenance](docs/results/ft10_transfer/README.md).

<a id="transfer-learning-cauline-leaf-number-from-1001-genomes-to-atpolydb"></a>
<a id="transfer-leaf-number"></a>
### C.2 Arabidopsis: cauline leaf number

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

![Cauline leaf number LD models ranked by held-out target correlation](manuscript/results/figures/cl_transfer_ld.png)

*Cauline leaf number: 818 source-training accessions, 194 AtPoly predictions,
86 measured targets used for scoring, and 141,292 LD-selected SNPs. Ranked by
Pearson correlation, with all algorithms shown in black.
One fixed evaluation; no between-split SD bars. The constant source-mean baseline
has undefined correlation and is retained in the CSVs.*
[PDF](manuscript/results/figures/cl_transfer_ld.pdf) · [Results CSV](docs/results/cl_ld/summary.csv) ·
[All target predictions](docs/results/cl_ld/target_predictions.csv) ·
[Original outputs and provenance](docs/results/cl_ld/README.md)

#### Cauline leaf number GWAS and candidate genes

We mapped each model's predicted CL scores across **194 AtPoly targets**, using
the retained source-LD panel after target MAF/variance QC (**131,873 SNPs**).
All nine scans use target kinship and three genotype PCs, with an outcome-specific
P3D null fit and GLS SNP tests. These are associations with genotype-derived
scores; they do not independently validate measured-trait loci.

All nine scans completed. Bonferroni correction across nine models × tested SNPs
retained **49 distinct SNPs**, overlapping 26 genes and placing 341 genes within
±10 kb. Counts are significant SNPs and positional candidates, not independent
loci. DNN and RNN had no hits at this strict threshold; CNN had one.

![Cauline leaf number predicted-score Manhattan plots for nine models](manuscript/results/figures/cl_score_manhattan.png)

*All nine models are overlaid on one shared genomic axis for 194 targets.
All SNPs are plotted: grey below the across-nine-model Bonferroni line and
larger, algorithm-colored points above it. Significant SNPs are not independent loci. Multiple-testing correction does not
remove dependence between genotype-derived scores and the genotypes scanned.*
[PDF](manuscript/results/figures/cl_score_manhattan.pdf) ·
[Scan summary](docs/results/cl_score_review/scores_summary.csv) ·
[Full plotted associations, CSV.gz](docs/results/cl_score_review/score_associations.csv.gz)

We also compared **measured CL and rrBLUP-predicted CL on exactly the same 86
targets**, using shared kinship, PCs and 125,997 target-QC markers. Measured CL
had **eight** within-scan Bonferroni-significant SNPs; predicted CL had **zero**.
No significant-marker replication was demonstrated. The smaller target subset
and different correction family distinguish this comparison from the nine-model
194-target scans above.

<details>
<summary>Measured versus rrBLUP-predicted CL: paired Manhattan figure, 86 targets</summary>

![Measured and rrBLUP-predicted cauline leaf number on the same 86 targets](manuscript/results/figures/cl_paired_manhattan.png)

*Both score sets are overlaid using the same accessions and marker panel. The dashed
line is the within-scan Bonferroni threshold, 0.05 / 125,997. Measured outcomes and model predictions have distinct legend labels.*
[PDF](manuscript/results/figures/cl_paired_manhattan.pdf) ·
[Paired summary](docs/results/cl_score_review/paired_comparison_summary.csv) ·
[Full plotted associations, CSV.gz](docs/results/cl_score_review/paired_associations.csv.gz)

</details>

The following candidates have relevant published functions. This is an
illustrative literature shortlist, not an exhaustive gene list or enrichment
test. RF denotes random forest; distances are to the annotated gene body.

| Candidate | Evidence in this experiment | Published relevance |
|---|---|---|
| **HUA2** · AT5G23150 | SNP overlaps CDS/exon; rrBLUP, LASSO, elastic net, RF and XGBoost scores | Natural variation affects flowering and shoot morphology. [Paper](https://pubmed.ncbi.nlm.nih.gov/17764945/) |
| **SPL5** · AT3G15270 | 4,447 bp from a hit; RF, XGBoost and SVM scores | The spl3 spl4 spl5 triple mutant forms extra cauline leaves; redundant gene-function evidence. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC4991793/) |
| **SPL15** · AT3G57920 | 6,754 bp from a hit; XGBoost scores | Cauline leaf identity and floral-transition regulation. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12177290/) |
| **AGL19** · AT4G22950 | 1,156 bp from a hit; RF, XGBoost and SVM scores | Floral activator in an FLC-independent vernalization pathway. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC1482485/) |
| **FLK** · AT3G04610 | 6,512 bp from a **measured-CL** hit in 86 targets | Promotes flowering through repression of FLC. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC515126/) |

HUA2's direct overlap and established biology make it an interesting follow-up
candidate, but no variant consequence or causal effect has been established.
The other genes are nearby candidates with alternative neighbors. The four
highlighted score loci are not significant in the 86-target measured scan.
Their support comes from statistical and machine-learning models; this experiment does not show
superior neural-network gene discovery. Models share data and markers, so
agreement across them is not independent replication.

[Exact candidate support](docs/results/cl_score_review/literature_candidate_support.csv) ·
[Measured-target annotations](docs/results/cl_score_review/measured_target_snp_genes.csv) ·
[Literature review](docs/results/cl_score_review/LITERATURE.md) ·
[Checks, complete tables and reproduction](docs/results/cl_score_review/README.md) ·
[Plotting script](manuscript/scripts/plot_results.R)

<a id="transfer-learning-stomatal-traits-from-1001-genomes-to-atpolydb"></a>
<a id="transfer-stomatal-traits"></a>
### C.3 Arabidopsis: stomatal traits and carbon isotopes

We trained source models to predict **leaf carbon isotope composition (δ¹³C,
‰ relative to VPDB), stomatal density (stomata/mm²), and stomatal size (µm²)**
from genotypes, then transferred those models to 194 imputed AtPolyDB accessions.
The microscopy and isotope measurements come from the same controlled-growth
[Dittberner et al. study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7611081/)
([AraPheno 752](https://arapheno.1001genomes.org/phenotype/752/),
[748](https://arapheno.1001genomes.org/phenotype/748/) and
[750](https://arapheno.1001genomes.org/phenotype/750/)). These traits are absent
from the downloaded AtPoly phenotype file, but separate AraPheno observations
exist for some targets. Those measurements are held out for evaluation; the
remaining target phenotypes are predicted only. This is transfer across genotype
panels with disjoint accession IDs, without target fine-tuning, rather than
replication in an independent growing environment.

| Phenotype | Source accessions | Measured / unmeasured targets | Source-QC/LD prediction SNPs |
|---|---:|---:|---:|
| δ¹³C | 270 | 40 / 154 | 83,032 |
| Stomatal density | 286 | 44 / 150 | 85,815 |
| Stomatal size | 286 | 44 / 150 | 85,815 |

All nine models use source-only QC and LD selection, with no GWAS-based marker
selection. Neural models reserve source samples for early stopping; the RNN is
a one-step LSTM. Target measurements do not enter model fitting. These are
fixed external evaluations, not five repeated splits.

#### 1. Relationships among the measured phenotypes

The three comparisons are **stomatal size versus density (panel A), stomatal
size versus δ¹³C (panel B), and stomatal density versus δ¹³C (panel C)**.
Each correlation compares two measured phenotypes across the same accessions.
All three pairs use the same 270 source accessions and, separately, the same 40 targets
with complete measurements. Size and density are moderately negatively
correlated; size–δ¹³C is weaker, and density–δ¹³C is weak. These are descriptive
phenotypic correlations, not estimates of genetic correlation or evidence of
causal relationships.

![Measured phenotype relationships, separated into source and target cohorts](manuscript/results/figures/stomatal_measured_correlations.png)

*Columns A–C show size–density, size–δ¹³C and density–δ¹³C, respectively.
Each point is an accession with all three measured traits. Top: 270 source
accessions; bottom: 40 held-out targets. Pearson r is printed in each panel.
No missing phenotype is imputed for this figure. The additional 16 source and
four target accessions with size/density but without δ¹³C are excluded from
all three plotted comparisons. Correlations are descriptive and unadjusted for
population structure.*
[PDF](manuscript/results/figures/stomatal_measured_correlations.pdf) ·
[Measurements](docs/results/stomatal_transfer/measured_phenotypes.csv) ·
[Pearson and Spearman correlations](docs/results/stomatal_transfer/measured_correlations.csv)

| Measured pair | Source Pearson r (n = 270) | Target Pearson r (n = 40) |
|---|---:|---:|
| Size–density | −0.486 | −0.521 |
| Size–δ¹³C | −0.205 | −0.219 |
| Density–δ¹³C | 0.026 | 0.147 |

#### 2. Prediction performance on measured AtPoly targets

Each figure ranks models by held-out target correlation, best at the top, with
black points for every algorithm. Correlation does not replace
error metrics: all RMSE, MAE, bias and source-mean baselines are retained in the
[30-row results table](docs/results/stomatal_transfer/prediction_summary.csv).
The constant baseline has undefined correlation and is omitted from the figures.
No between-split SD or confidence intervals are invented for these fixed cohorts.

**δ¹³C — 40 measured targets.** SVM leads correlation (0.477), RMSE (1.130‰)
and MAE (0.885‰); the source-mean RMSE is 1.263‰.

![Carbon isotope prediction models ranked by held-out correlation](manuscript/results/figures/d13c_transfer_prediction.png)

[PDF](manuscript/results/figures/d13c_transfer_prediction.pdf)

**Stomatal density — 44 measured targets.** XGBoost leads correlation (0.399)
and RMSE (18.357 stomata/mm²), compared with source-mean RMSE 20.050.
LASSO has the lowest MAE (12.985 stomata/mm²).

![Stomatal density prediction models ranked by held-out correlation](manuscript/results/figures/stomatal_density_transfer_prediction.png)

[PDF](manuscript/results/figures/stomatal_density_transfer_prediction.pdf)

**Stomatal size — 44 measured targets.** XGBoost leads correlation (0.298),
RMSE (6.502 µm²) and MAE (5.374 µm²); source-mean RMSE is 6.706 µm².

![Stomatal size prediction models ranked by held-out correlation](manuscript/results/figures/stomatal_size_transfer_prediction.png)

[PDF](manuscript/results/figures/stomatal_size_transfer_prediction.pdf) ·
[All target predictions, including unmeasured targets](docs/results/stomatal_transfer/target_predictions.csv)

#### 3. Mapping each model's predicted scores

The following are **mixed-model scans of predictions for all 194 targets**,
including those without measured traits. They use target kinship and three
PCs, with a P3D-style null fit per outcome and GLS SNP tests. The response is a
model output calculated from genotypes, so these associations are not independent
confirmation of measured-trait loci. Smaller p-values and more hits do not mean
better prediction or more accurate gene discovery.

One combined Manhattan plot per trait overlays all nine models on a shared
physical genomic axis. Every saved SNP is shown. Points below the original
across-model Bonferroni line are grey; larger significant points use a consistent
color for each algorithm. These are significant markers, not independent loci.

<details>
<summary>δ¹³C: nine-model Manhattan figure — 79,646 SNPs per model</summary>

![Carbon isotope predicted-score Manhattan plots by model](manuscript/results/figures/d13c_score_manhattan.png)

[PDF](manuscript/results/figures/d13c_score_manhattan.pdf) ·
[Full plotted associations, CSV.gz](docs/results/stomatal_transfer/d13c_associations.csv.gz) ·
[Gene annotations](docs/results/d13c_score_annotation/README.md)

</details>

<details>
<summary>Stomatal density: nine-model Manhattan figure — 82,189 SNPs per model</summary>

![Stomatal density predicted-score Manhattan plots by model](manuscript/results/figures/stomatal_density_score_manhattan.png)

[PDF](manuscript/results/figures/stomatal_density_score_manhattan.pdf) ·
[Full plotted associations, CSV.gz](docs/results/stomatal_transfer/stomatal_density_associations.csv.gz) ·
[Gene annotations](docs/results/stomatal_density_score_annotation/README.md)

</details>

<details>
<summary>Stomatal size: nine-model Manhattan figure — 82,189 SNPs per model</summary>

![Stomatal size predicted-score Manhattan plots by model](manuscript/results/figures/stomatal_size_score_manhattan.png)

[PDF](manuscript/results/figures/stomatal_size_score_manhattan.pdf) ·
[Full plotted associations, CSV.gz](docs/results/stomatal_transfer/stomatal_size_associations.csv.gz) ·
[Gene annotations and checked results](docs/results/stomatal_size_score_annotation/REVIEW.md)

</details>

[All scan counts](docs/results/stomatal_transfer/gwas_summary.csv).
The lower tested counts reflect target MAF/nonzero-variance QC after prediction.

#### 4. Candidate genes and biological interpretation

The table highlights previously reviewed candidates in the strict across-model
set. It is **illustrative, not an exhaustive or enriched gene set**. A dash means
no strict hit within the ±10 kb gene-body window for that trait. RF denotes
random forest. The literature describes gene-level function, not effects of our
specific SNPs on these traits.

| Candidate | δ¹³C score | Density score | Size score | SNP–gene relationship | Published evidence |
|---|---|---|---|---|---|
| **NOGC1** · AT1G62580 | RNN | — | — | Overlaps gene | [Guard-cell closure](https://pmc.ncbi.nlm.nih.gov/articles/PMC3608778/) |
| **MIR824** · AT4G24415 | RNN | — | DNN | 1,076 bp away | [Stomatal development](https://pmc.ncbi.nlm.nih.gov/articles/PMC2002609/) |
| **MYB16** · AT5G15310 | — | DNN / RNN | DNN | 5,404 bp away | [Stomatal development/density](https://pmc.ncbi.nlm.nih.gov/articles/PMC8774054/) |
| **HDA6** · AT5G63110 | — | DNN / RNN | DNN | 9,552 bp away | [Stomatal development/density](https://pmc.ncbi.nlm.nih.gov/articles/PMC13594222/) |
| **CMT3** · AT1G69770 | — | DNN | DNN | 7,529 bp away | [Stomatal and epidermal cell density](https://pmc.ncbi.nlm.nih.gov/articles/PMC3733579/) |
| **CAX3** · AT3G51860 | — | RF / rrBLUP / SVM | RF / rrBLUP / SVM | 19 bp away | [Guard-cell physiology](https://pmc.ncbi.nlm.nih.gov/articles/PMC3490596/) |
| **CPK13** · AT3G51850 | — | RF / rrBLUP / SVM | RF / rrBLUP / SVM | 7,041 bp away | [Guard-cell opening](https://pmc.ncbi.nlm.nih.gov/articles/PMC4149717/) |

MYB16, HDA6 and CMT3 provide developmental/density connections; NOGC1, CAX3
and CPK13 concern mature guard-cell function. CMT3 affects both epidermal and
stomatal cell density without a corresponding increase in stomatal index in
the cited study. MIR824 is a nearby regulatory candidate, not a directly hit gene.
CAX3 and CPK13 are alternative candidates around the **same SNP**, not independent
signals. The full [candidate-support CSV](docs/results/stomatal_transfer/candidate_gene_support.csv)
records exact SNPs, models, distances and adjusted p-values.

Recurrence between size and density is consistent with their phenotypic
relationship, but does not demonstrate pleiotropy: shared accessions, marker
panels, LD, population structure and modeling choices can also produce recurrence.
The weaker correlations with δ¹³C further argue against treating all three traits
as interchangeable. There are 133, 573 and 912 window candidates for δ¹³C,
density and size, respectively; no matched-background enrichment test was done.
DNN's many score hits despite weak prediction illustrate why candidate biology
and prediction accuracy must be reported separately.

[Literature: δ¹³C](docs/results/d13c_score_annotation/LITERATURE.md) ·
[Literature: density](docs/results/stomatal_density_score_annotation/LITERATURE.md) ·
[Evidence limits and follow-up](docs/results/transfer_candidate_review/README.md) ·
[Figure/data methods and reproduction](docs/results/stomatal_transfer/README.md)

<a id="transfer-learning-raffinose-at-32c-from-1001-genomes-to-atpolydb"></a>
<a id="transfer-raffinose"></a>
### C.4 Arabidopsis: raffinose at 32°C

**Train on 207 measured 1001 Genomes accessions → predict 194 AtPoly accessions**
using 82,882 source-QC/LD-selected SNPs. The phenotype is raffinose concentration
in nmol/g fresh weight after four hours at 32°C
([AraPheno 1910](https://arapheno.1001genomes.org/phenotype/1910/)), not direct heat
survival. It is absent from the downloaded AtPoly phenotype file, but AraPheno
provides measurements for **43 targets**, held out for evaluation; the other
**151 targets are prediction-only**. Source and target measurements belong to
the same study, so this tests transfer across genotype panels rather than
independent phenotyping environments. No target outcomes enter fitting or early stopping.

![Raffinose prediction models ranked by measured-target correlation](manuscript/results/figures/raffinose_32c_transfer_prediction.png)

*Models ranked by correlation on the same 43 measured targets, using black points. Constant LASSO and elastic-net
predictions have undefined correlation and appear below the ranked models.
RNN leads on correlation (0.467) and RMSE (72.443), versus rrBLUP correlation
0.442 and RMSE 74.433. rrBLUP has lower MAE (58.053 versus RNN 59.429).
The source-mean RMSE is 78.627; SVM, DNN and XGBoost exceed this baseline RMSE.
One external cohort is shown, with no between-split error bars.*

[Prediction PDF](manuscript/results/figures/raffinose_32c_transfer_prediction.pdf) ·
[All prediction metrics](docs/results/raffinose_32c/prediction_summary.csv) ·
[All target predictions](docs/results/raffinose_32c/target_predictions.csv)

#### Raffinose predicted-score GWAS and candidate genes

We mapped six models' predicted scores on all **194 targets**, using target
kinship, three genotype PCs and rrBLUP P3D-style GLS tests. CNN, LASSO and elastic
net were excluded after inspection of prediction performance. Target MAF/variance
QC retained **79,919 SNPs** from the LD prediction panel; this is not a scan of
all imputed variants. Measured phenotypes were not substituted into score scans.

![Six-model raffinose predicted-score Manhattan plots](manuscript/results/figures/raffinose_32c_score_manhattan.png)

*Every tested SNP is overlaid on one genomic axis: grey below the threshold and algorithm-colored above it. The dashed line
is Bonferroni 0.05/(6 × 79,919). Strict SNP counts: rrBLUP 36, random forest 1,
XGBoost 28, SVM 9, DNN 31 and RNN 0. Across models there are 101 distinct SNPs,
30 directly overlapped genes and 538 genes within ±10 kb. RNN has two hits under
within-model correction only; prediction quality and hit counts are different outcomes.*

| Candidate | Model; nearest significant SNP distance | Biological context |
|---|---|---|
| **HSFB1 / HSF4 — AT4G36990** | rrBLUP; 1,422 bp | Galactinol-related regulation of translation provides a plausible link to raffinose-family sugar metabolism. [Study](https://www.sciencedirect.com/science/article/abs/pii/S0098847218306944) |
| **HSP1 — AT4G14830** | rrBLUP; 132 bp | Small heat-shock protein; broad stress biology, not specific raffinose evidence. [NCBI](https://www.ncbi.nlm.nih.gov/gene/827140) |
| **ERD2 — AT1G56410** | XGBoost; 470 bp | HSP70-family annotation in the GFF3; a general stress-response hypothesis. |

All three highlighted genes are **nearby candidates, not direct overlaps**.
HSFB1 is a plausible follow-up lead, not a validated raffinose locus. These are
associations with genotype-derived predictions, so they are not independent
trait-discovery evidence. Neither correction nor recognizable gene names removes
that circularity. The gene review is targeted, not an enrichment analysis.

[Manhattan PDF](manuscript/results/figures/raffinose_32c_score_manhattan.pdf) ·
[GWAS summary](docs/results/raffinose_32c/gwas_summary.csv) ·
[All plotted associations](docs/results/raffinose_32c/score_associations.csv.gz) ·
[Complete candidate genes](docs/results/raffinose_32c/gene_annotation/all_models_candidate_genes.csv) ·
[Directly overlapped genes](docs/results/raffinose_32c/gene_annotation/all_models_overlapping_genes.csv) ·
[Literature note](docs/results/raffinose_32c/LITERATURE.md) ·
[Archive and reproduction](docs/results/raffinose_32c/README.md) ·
[Workflow](docs/ARABIDOPSIS_RAFFINOSE_32C.md) ·
[Plotting code](manuscript/scripts/plot_results.R)

<a id="maize-transfer-learning-flowering-time-from-ames-to-goodman"></a>
<a id="transfer-maize-flowering"></a>
### C.5 Maize: flowering time — Ames → Goodman

**Can a model trained on Ames lines predict when Goodman lines flower?** We trained nine models on 1,942 Ames lines using 85,891 LD-pruned SNPs across all ten chromosomes. We predicted days to anthesis (DTA) for 207 Goodman lines and evaluated the 206 with recorded DTA. Goodman genotypes served as the reference for imputing Ames genotypes, so this was a transductive comparison. Goodman flowering times were withheld during training.

**rrBLUP ranked first** by correlation (*r* = 0.898), RMSE (4.70 days) and MAE (4.10 days). The Ames-mean baseline had an RMSE of 9.79 days. All nine models predicted earlier flowering on average than recorded in Goodman. The RNN had the smallest mean bias (−1.28 days).

![Nine models ranked by Goodman flowering-time correlation, from rrBLUP at 0.898 to support vector regression at 0.815](manuscript/results/figures/maize_dta_prediction.png)

*Figure 1. Pearson correlations on one fixed Goodman cohort. All model correlations are shown in black.*

#### Three models share a lead SNP near *ZCN8*

We tested 85,798 SNPs that passed Goodman quality filters in the same 206 lines. Each mixed model included genomic kinship and three principal components. The recorded DTA scan identified one genome-wide significant SNP, inside **Zm00001d004931** on chromosome 2 (*P* = 1.15 × 10⁻⁷). LASSO, elastic net and XGBoost each ranked **8:126885347:A:C** first, 3,104 bp upstream of *ZCN8* (Zm00001d010752, B73 v5 **Zm00001eb353250**).

![Combined Manhattan plot for nine predicted flowering-time scores](manuscript/results/figures/maize_dta_manhattan.png)

*Figure 2. All nine predicted-score scans share one genomic axis. Grey points lie below the across-nine-model Bonferroni line (P = 6.48 × 10⁻⁸); larger significant points are colored by algorithm. Positions use B73 AGPv4. The recorded-DTA scan uses its own within-scan threshold and is available separately.*

[Recorded-DTA Manhattan plot](manuscript/results/figures/maize_dta_observed_manhattan.png) · [PDF](manuscript/results/figures/maize_dta_observed_manhattan.pdf)

| Outcome at the focal SNP | Days per additional C allele | Raw *P* | Bonferroni-adjusted *P* |
|---|---:|---:|---:|
| Recorded DTA | −1.154 | 0.00226 | 1.000 |
| XGBoost | −1.428 | 1.35 × 10⁻¹² | 1.04 × 10⁻⁶ |
| LASSO | −2.010 | 2.68 × 10⁻¹¹ | 2.07 × 10⁻⁵ |
| Elastic net | −1.981 | 4.09 × 10⁻¹¹ | 3.16 × 10⁻⁵ |
| rrBLUP | −1.502 | 1.48 × 10⁻⁷ | 0.114 |

The C allele was associated with earlier flowering in recorded DTA and all nine predictions. [Meng et al. (2011)](https://doi.org/10.1105/tpc.110.081406) established *ZCN8* as a maize floral activator. [Li et al. (2016)](https://doi.org/10.1111/tpj.13174) reported an Ames flowering-time association 3.2 kb **downstream** of *ZCN8*. Our marker is **upstream**. The studies implicate the same region, but marker equivalence has not been established.

**Interpretation.** The most accurate predictor and the strongest signal near *ZCN8* came from different models. The predicted-score scans reuse genotypes that generated the predictions, so they describe the models' genetic signals and cannot independently validate the locus. The recorded DTA association at this SNP did not survive genome-wide correction.

[Manuscript and methods](docs/MAIZE_DTA_ZCN8.md) · [Prediction metrics](docs/results/maize_dta_gwas/metrics.csv) · [All ten SNP estimates](docs/results/maize_dta_gwas/zcn8_associations.csv) · [GWAS summary](docs/results/maize_dta_gwas/summary.csv) · [Observed genes](docs/results/maize_dta_gwas/v5/observed_primary_candidate_genes_with_v5.csv) · [Predicted-score genes](docs/results/maize_dta_gwas/v5/predicted_primary_candidate_genes_with_v5.csv) · [Plotting code](manuscript/scripts/plot_results.R) · [Plot data](docs/results/maize_dta_gwas/scan_pvalues.csv.gz)

<a id="maize-transfer-learning-train-on-ames-predict-goodman-plant-height"></a>
<a id="transfer-maize-height"></a>
### C.6 Maize: plant height — Ames → Goodman

**Train on 1,942 Ames accessions → predict plant height for 207 Goodman/282 accessions.**
This regional experiment uses **2,187 SNPs on chromosome 1, positions 1–5 Mb (AGPv4)**.
Sparse Ames GBS genotypes were imputed using the dense Goodman panel; variants passed
estimated Beagle DR2 ≥0.8 and source-only missingness/MAF/variance filters. No GWAS
selection or LD pruning was used for this prediction panel. Goodman phenotype labels
were withheld from model fitting, but Goodman genotypes supplied the imputation reference:
**this is transductive transfer, not independent external validation**. The regional
imputation pilot had limited accuracy and does not validate previously untyped Ames sites.

![Regional Ames to Goodman plant-height prediction ranked by correlation](manuscript/results/figures/maize_transfer_regional.png)

*Models ranked best to worst by Pearson correlation on the same 207 Goodman targets;
All algorithms are shown in black. LASSO has the highest
correlation (0.476), while random forest has the lowest RMSE (20.707) and MAE (17.010).
The source-mean baseline has RMSE 23.851. This is one fixed cohort, with no between-split
error bars. The RNN uses the existing one-step LSTM implementation.*

[Prediction metrics](docs/results/maize_transfer/prediction_summary.csv) ·
[Target predictions](docs/results/maize_transfer/target_predictions.csv) ·
[Figure PDF](manuscript/results/figures/maize_transfer_regional.pdf) ·
[Plotting code](manuscript/scripts/plot_results.R) ·
[Prediction workflow](docs/MAIZE_REGIONAL_TRANSFER.md)

#### Regional maize candidate genes and published evidence

Observed height and all nine predicted scores were scanned on **207 targets / 2,187 SNPs**,
using rrBLUP P3D-style GLS tests, with kinship and three PCs from fingerprint markers on
chromosomes 2–10. Annotation includes gene-body overlaps and genes within **25 kb**.
The observed-height scan had **no Bonferroni-significant hits**. Predicted-score hits,
corrected over nine models × markers, nominate **39 genes**. These are exploratory
associations with genotype-derived predictions, not independent trait discoveries.

| Candidate (v4 → v5) | Models; closest SNP distance | Published evidence |
|---|---|---|
| **Bestrophin**: Zm00001d027298 → Zm00001eb000510 | XGBoost; 7,062 bp | Candidate near a measured 21-day shoot-height signal in [Wang & Du (2026), Table 1](https://doi.org/10.3390/genes17050570). |
| **polm1 / MED12a**: Zm00001d027299 → Zm00001eb000520 | XGBoost; overlap | Nominated at the same published shoot-height signal as bestrophin. Regional overlap, not proof of the same causal variant. |
| **DCL1 / fuzzy tassel**: Zm00001d027412 → Zm00001eb001570 | rrBLUP, SVM; overlap | Maize mutant evidence for reduced height and altered vegetative/inflorescence development: [Thompson et al. (2014)](https://doi.org/10.1105/tpc.114.132670). |
| **NAC78**: Zm00001d027395 → Zm00001eb001460 | CNN, elastic net, LASSO, RNN, rrBLUP, SVM, XGBoost; overlap | Flowering-time candidate in [Wang et al. (2026)](https://doi.org/10.1002/tpg2.70185); a related trait, not a demonstrated height effect. |
| **Histone annotation**: Zm00001d027394 → no counterpart listed | Same seven models as NAC78; 5 bp | Also nominated by Wang et al.; retained under its v4 identifier. |
| **Remorin**: Zm00001d027403 → Zm00001eb001510 | SVM; 561 bp | Exact gene appears in the flowering-time candidate table of Wang et al.; not established as a causal regulator. |
| **Callose synthase 9**: Zm00001d027392 → Zm00001eb001430 | rrBLUP, SVM; overlap | Plausible functional annotation. The callose gene discussed by [Guo et al. (2022)](https://doi.org/10.3390/plants11101339) has a different identifier, so that paper is not exact-gene confirmation. |

Distances and SNP coordinates remain **v4**; gene-ID conversion is not coordinate liftover.
The shoot-height study measured seedlings, whereas this benchmark uses PH. Neighboring
candidates and agreement across models are not independent replications; LD/conditional
analysis is needed to distinguish regional signals. No Manhattan figure is included here.

[Full strict gene table with v5 IDs](docs/results/maize_transfer/gene_annotation/predicted_primary_candidate_genes_with_v5.csv) ·
[Within-scan Bonferroni genes (55)](docs/results/maize_transfer/gene_annotation/within_scan_bonferroni_candidate_genes_with_v5.csv) ·
[Within-scan FDR genes (123)](docs/results/maize_transfer/gene_annotation/within_scan_fdr_candidate_genes_with_v5.csv) ·
[GWAS summary](docs/results/maize_transfer/gwas_summary.csv) ·
[Literature review and references](docs/results/maize_transfer/LITERATURE.md) ·
[Archive](docs/results/maize_transfer/README.md) ·
[GWAS workflow](docs/MAIZE_REGIONAL_GWAS.md)

<a id="transfer-learning-to-landraces"></a>
<a id="section-d"></a>
## D. Transfer learning to landraces

Predictotype applies models trained in phenotyped panels to **different,
genotyped landrace populations**. Genotype harmonization and reference-based
imputation connect the marker panels; the transferred predictions then serve
as inputs to exploratory association scans. Here, transfer learning means
applying source-trained models across populations, without using target
phenotype labels for fitting.

| Species | Training panel → landrace target | Predicted traits |
|---|---|---|
| Maize | Ames → **3,539 Romero Navarro landraces** | Flowering time, yield, saccharification and grain minerals |
| Sorghum | SAP → **1,435 Lasky landraces** | 17 lipid class sums under separately modeled CTL-like and LIN-like trials; 136 derived log-ratios |

The highlighted landrace traits lack measured target values for evaluation, so
**prediction accuracy is unknown**. The examples below show associations near
biologically interpretable candidates. They do not establish causal genes or
independently validate the predicted phenotypes.

<a id="maize-ames--romero-navarro-landraces"></a>
<a id="landraces-maize"></a>
### D.1 Maize: Ames → Romero Navarro landraces

Nine source-trained models were applied to the landraces. Flowering-time GWAS
used 30,774 QC SNPs with kinship and three genotype PCs. Five distinct published
Romero Navarro candidate IDs matched primary corrected candidates, including
**ZCN8**; these are descriptive overlaps, not enrichment-test results. Yield,
saccharification and mineral analyses have separate trait-specific cohorts and
retain their original batch-wide correction. All candidates below are from
primary corrected associations, with gene overlap or distance ≤25 kb.

| Predicted trait | Selected landrace candidate | Supporting models; closest marker | Biological context |
|---|---|---|---|
| Flowering time | **ZCN8 — Zm00001eb353250** (v4 Zm00001d010752) | LASSO, elastic net, XGBoost; **3,104 bp** | Established maize floral activator; our nearby marker is also linked to a published Romero Navarro candidate. This is regional correspondence, not proof of a causal transferred allele. [Meng et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3082274/) |
| Stover yield | **BIG GRAIN1 homolog 1 — Zm00001d027877** | LASSO, elastic net, XGBoost; **15,476 bp** | Maize overexpression increased grain yield and modestly increased height, supporting a productivity/architecture connection. A stover-yield effect is unverified. [Simmons et al.](https://doi.org/10.1111/pbi.13392) |
| Saccharification | **Predicted XXT2a — Zm00001d026023** | XGBoost; **4,358 bp** | Exact v4 gene is listed in a maize xyloglucan-synthesis study. Cell-wall biology supports follow-up; maize saccharification effects and its two alternative v5 mappings remain unresolved. [Kozlova et al.](https://www.nature.com/articles/s41598-020-67782-0) |

SNP coordinates remain AGPv4; v5 gene IDs are cross-references, not coordinate
liftover. The BIG GRAIN1 v5 suggestion and XXT2a mapping ambiguity are retained
in the detailed tables. The separate NAM mapping population provides a
comparison for several traits; it is not included in the landrace sample count.

![Combined maize landrace flowering-time GWAS](manuscript/results/figures/maize_landrace_ft_manhattan.png)

*Maize landrace flowering-time predictions: all nine models overlaid across
30,774 SNPs. Grey points fall below the original nine-model Bonferroni line;
significant points use algorithm colors. The nearby ZCN8 signal is a model-score
association, not validation against measured landrace flowering times.*
[PDF](manuscript/results/figures/maize_landrace_ft_manhattan.pdf)

[Flowering-time results and published comparison](docs/results/landrace_dta_gwas/README.md) ·
[Published flowering candidate matches](docs/results/landrace_dta_gwas/published_comparison/primary_matched_genes.csv) ·
[All maize trait/population candidate tables](manuscript/tables/maize_candidates/README.md) ·
[Full biological review](docs/results/maize_new_target_traits/shared_candidate_review/README.md)

<a id="sorghum-sap--lasky-landraces"></a>
<a id="landraces-sorghum"></a>
### D.2 Sorghum: SAP → Lasky landraces

Nine models trained on SAP lipid measurements generate separate **CTL-like
(2019)** and **LIN-like (2022)** scores. GWAS used 217,316 QC SNPs, kinship and
three genotype PCs. The complete archive covers 2,754 planned scans across
all sums and ratios. The examples below retain the original primary
correction across all planned tests and the same **25-kb annotation window**.

| Predicted lipid phenotype | Selected sorghum candidate | Supporting models; closest marker | Biological context |
|---|---|---|---|
| LIN FA and TG sums; FA/PC ratio | **SORBI_3006G214500 — projected LCAT-like 4 / phospholipase A** | FA and TG: LASSO, elastic net; **14,133 / 9,460 bp**, respectively. FA/PC: LASSO; **14,133 bp** | The projected Arabidopsis gene AT4G19860 encodes a characterized phospholipase A with **sn-2 preference**, providing a lipid-remodeling connection. This is not a PLA1 assignment. [Functional study](https://doi.org/10.1016/j.febslet.2011.12.034) |
| LIN PC sum and PC/DG ratio | **SORBI_3007G194800 — projected TGL2/LIP2** | LASSO, elastic net; **594 / 4,085 bp**, respectively | Projected triacylglycerol-lipase annotation supports a lipid-turnover hypothesis. Both component predictions vary in the displayed ratio models. [Annotation](https://pubchem.ncbi.nlm.nih.gov/protein/Q67ZU1) |
| LIN FA sum | **SORBI_3003G113300 — projected TGD4** | LASSO; **20,618 bp** | The projected Arabidopsis TGD4 function links this candidate to phosphatidic-acid binding and ER-to-chloroplast lipid trafficking. [Wang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3576081/) |
| LIN TG sum | **SORBI_3008G077600 — projected DGK2** | CNN; **20,714 bp** | The projected Arabidopsis enzyme phosphorylates DG to PA, connecting the candidate to glycerolipid metabolism. [Curated reaction](https://www.uniprot.org/uniprotkb/Q9FFN7/entry) |
| CTL PC and LPC/PC | **SORBI_3009G014600 — phospholipase A1** | XGBoost; **5,202 / 7,496 bp**, respectively | PLA enzymes release a fatty acid and a lysophospholipid from membrane phospholipids, consistent with PC–LPC remodeling. Sorghum substrate specificity remains untested. [Phospholipase reactions](https://pmc.ncbi.nlm.nih.gov/articles/PMC3121997/) |
| LIN PC and DG/PC | **SORBI_3001G008600 — NPC4-related phospholipase C family** | LASSO, elastic net; **gene overlap** for both phenotypes | Plant nonspecific PLC enzymes hydrolyze phospholipids to DG and a phosphorylated headgroup. This supports a PC–DG remodeling hypothesis; the family assignment does not establish equivalent activity in sorghum. [NPC4 functional study](https://www.nature.com/articles/s41467-023-35915-4) |
| LIN PC, PE and PC/PE | **SORBI_3003G269800 — CRAL-TRIO domain-containing protein** | PC and PE: LASSO, elastic net; PC/PE: elastic net. **1,997 bp / gene overlap / 7,706 bp**, respectively | Candidate for lipid binding or trafficking associated with both phospholipid pools and their balance. The domain does not establish PC/PE specificity or direct conversion. [Plant Sec14-domain study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7183190/) |

For **PC/PE**, SORBI_3003G269800 is a lipid-balance candidate, **not evidence of
an enzyme converting PC directly to PE**. Relative pool sizes can change through
synthesis, degradation or transport of either lipid. All ratios in this table
have variable numerator and denominator predictions; the ratios measure relative
predicted class intensities, not biochemical flux. These results concern class
sums and ratios, rather than individual molecular lipid species such as PC(34:2).

[Trait-specific candidate table and literature note](result/sorghum_lipid_gwas/trait_specific_review/README.md) ·
[Gene, phenotype and model support as CSV](result/sorghum_lipid_gwas/trait_specific_review/candidate_trait_model_support.csv) ·
[Recreate the candidate exports](scripts/review_sorghum_phospholipid_candidates.py)

![Combined sorghum landrace PC-score GWAS under LIN](manuscript/results/figures/sorghum_landrace_pc_manhattan.png)

*Sorghum example: all nine LIN PC-score scans across 217,316 SNPs. The dashed
line retains the correction over all 2,754 planned scans, not only this selected
phenotype. Grey points are below threshold; colored points are above it.
Triangles mark −log10(p) values greater than 50, shown at 50 for readability;
the saved plotting data retain the original values, including numerical
underflow zeros. Overlapping points can obscure one another.*
[PDF](manuscript/results/figures/sorghum_landrace_pc_manhattan.pdf)

Class sums cover the shared measured lipid species in the assay; the FA sum
contains one such species, rather than the entire fatty-acid pool.

These are **promising candidates for follow-up**, with functional support at
different levels. Functions are based on supplied family/domain annotations or
projections from Arabidopsis and require validation in sorghum; repeated prediction models are not independent biological
replication. Ratio support
is flagged when one component is constant; such cases can simply inherit the
other component's association. CTL/LIN differences also combine year,
management and sampling effects and do not isolate a nutrient treatment.

[Full phenotype-specific gene tables](result/sorghum_lipid_gwas/phenotypes/README.md) ·
[Selected lipid candidates and references](result/sorghum_lipid_gwas/annotated_lipid_shortlist.csv) ·
[All GWAS summaries, significant SNPs and score inputs](result/sorghum_lipid_gwas/gwas/README.md) ·
[Selected maize and sorghum examples as CSV](result/landrace_transfer_highlights.csv) ·
[Detailed maize and sorghum records](docs/LANDRACE_TRANSFER_DETAILS.md)

### D.3 Sorghum association panel lipids and geographic differentiation

We estimated additive SNP effects from sorghum association panel (SAP) lipid
phenotypes and applied them to genotypes from the landrace collection described
by [Lasky et al. (2015), *Genome-environment associations in sorghum landraces
predict adaptive traits*](https://doi.org/10.1126/sciadv.1400218).
The analyzed subset contains 1,435 scored landraces; geographic tests use
1,271 accessions in 18 country groups, with equal weighting of collection sites.
These counts describe our retained subset, not the entire published collection.

**What is a genetic score?** It is the sum of the estimated contributions of
selected SNPs to a particular lipid phenotype. In SAP, we estimate whether an
allele is associated with a higher or lower lipid value and by how much.
For a landrace, we multiply each SNP effect by its allele dosage and add the
contributions. For a geographic group, we use twice the group's allele
frequency in place of individual dosage. In symbols, a group score is
`sum(2 × allele frequency × estimated SNP effect)`.

For an illustrative example, two alleles with effects +0.2 and −0.1 and dosages
2 and 1 contribute `2 × 0.2 + 1 × (−0.1) = 0.3` to an individual's score.
This example is not an observed result. Scores describe an estimated genetic
component on the source phenotype's scale; they are not measured lipid
concentrations in Lasky plants. For a ratio, a higher score means an estimated
shift toward the numerator relative to the denominator, rather than a known
increase in either component alone.

The SAP source sums used here are **log10(sum of shared measured lipid-species
SpATS-fitted intensities + 1)**. Ratios use log10 intensity balances with the
pseudocount removed before division. CTL and LIN identify the two separately
modeled SAP source trials; they are not treatments imposed on Lasky landraces.
We tested 17 sums and five selected ratios per source trial: 44 planned
outcomes. CTL DGDG/MGDG had only three qualifying source loci and was skipped
under the fixed five-locus minimum. The ordinary Qx and climate analyses use
9,999 MAF-matched SNP resamples. Adding the 44 declared soil-N tests expands
the correction family from 264 to **308 planned tests** (301 evaluated).
The combined tables below consistently use this expanded correction:
**25 Qx differentiation tests and 39 environmental associations pass FDR**;
another 23 tests are nominal-only. Original 264-test results remain archived.

Soil N is SoilGrids modeled **total nitrogen at 0–5 cm depth, 1 km resolution**,
converted from cg/kg to g/kg. After excluding missing soil values and applying
the existing country sample/site thresholds, this test uses **1,121 accessions
in 16 groups**, rather than the 1,271 accessions in 18 groups used for climate.
Group weights and genetic covariance were rebuilt for that complete-case subset.
The environmental tables show each row's cohort explicitly.
[SoilGrids property and units documentation](https://docs.isric.org/globaldata/soilgrids/SoilGrids_faqs_01.html).

#### D.3.1 Qx: geographic differentiation

**Question: do lipid genetic scores differ among geographic groups more than
expected from genetic drift and shared ancestry?** Qx measures how large the
between-group score differences are after accounting for the drift covariance
estimated from background markers. We compare the observed Qx with Qx values
from matched random SNP sets carrying the same estimated effects.

**Qx ranges from zero upward, with no fixed upper limit.** It is a squared,
standardized differentiation statistic: it has no positive/negative direction
and is not a correlation. A larger Qx means more differentiation relative to
its fitted drift expectation. Its empirical P and FDR q tell us whether it is
unusual for that outcome; there is no universal Qx threshold, and a larger Qx
alone does not make one lipid more biologically important than another.

For a class sum, significant Qx means the estimated genetic contribution to
that class differs unusually among the geographic groups. For LPC/PC,
significant Qx means an unusually differentiated **relative LPC-to-PC balance**.
It does not tell us which group has the higher balance, whether LPC rose or
PC fell, or which SNP/gene caused the pattern. Those require the group scores,
component measurements and separate locus analyses. The comparison concerns
geographic differentiation of genetic scores, not experimentally measured
lipid differences in these landraces.

##### Lipid-sum Qx differentiation: FDR < 0.05

Twenty source-trial/class combinations pass FDR. Cer, LPC, LPE, MG, PC, PG
and PS appear in both trials. FA, PA, SQDG and TG pass in CTL only; AEG and
DGDG pass in LIN only. These are overlapping class-level signals rather than
20 different lipid classes. A class sum combines the measured species assigned
to that class; it does not show that every molecular species in the class
is differentiated. The FA sum here contains the shared FA(22:1) species,
not the whole fatty-acid pool.

DG in CTL and PE in LIN have nominal Qx results only. PC/PE in CTL and
DGDG/MGDG in LIN are also nominal-only Qx outcomes. For example, PC/PE's
nominal result concerns geographic differences in the relative contributions
to PC and PE; it does not demonstrate direct conversion of PC to PE, and it
does not meet the FDR threshold. The table below keeps these outcomes separate
from the FDR-significant findings.

| Source trial | Lipid outcome | Qx | Empirical P | Expanded FDR q (308 tests) |
|---|---|---:|---:|---:|
| CTL | Cer | 37.31 | 0.0053 | 0.02814 |
| CTL | FA | 96.32 | 0.0001 | 0.00077 |
| CTL | LPC | 52.30 | 0.0002 | 0.00137 |
| CTL | LPE | 42.60 | 0.0014 | 0.00829 |
| CTL | MG | 64.51 | 0.0001 | 0.00077 |
| CTL | PA | 64.08 | 0.0001 | 0.00077 |
| CTL | PC | 49.20 | 0.0001 | 0.00077 |
| CTL | PG | 35.97 | 0.0081 | 0.04024 |
| CTL | PS | 76.38 | 0.0001 | 0.00077 |
| CTL | SQDG | 52.50 | 0.0001 | 0.00077 |
| CTL | TG | 97.06 | 0.0001 | 0.00077 |
| LIN | AEG | 460.30 | 0.0001 | 0.00077 |
| LIN | Cer | 127.45 | 0.0001 | 0.00077 |
| LIN | DGDG | 105.35 | 0.0001 | 0.00077 |
| LIN | LPC | 480.17 | 0.0001 | 0.00077 |
| LIN | LPE | 34.31 | 0.0099 | 0.04764 |
| LIN | MG | 47.47 | 0.0003 | 0.00197 |
| LIN | PC | 182.42 | 0.0001 | 0.00077 |
| LIN | PG | 152.32 | 0.0001 | 0.00077 |
| LIN | PS | 67.83 | 0.0001 | 0.00077 |

##### Lipid-ratio Qx differentiation: FDR < 0.05

| Source trial | Lipid outcome | Qx | Empirical P | Expanded FDR q (308 tests) |
|---|---|---:|---:|---:|
| CTL | LPC/PC | 65.91 | 0.0001 | 0.00077 |
| CTL | PA/PC | 45.88 | 0.0007 | 0.00440 |
| CTL | DG/PC | 42.69 | 0.0008 | 0.00493 |
| LIN | LPC/PC | 36.99 | 0.0046 | 0.02576 |
| LIN | PA/PC | 40.76 | 0.0019 | 0.01104 |

LPC/PC and PA/PC show Qx differentiation with effects estimated from both
source trials; DG/PC does so with CTL effects. The overlapping trial findings
make these balances reasonable follow-up traits, but CTL and LIN share many
SAP accessions, so this is not independent biological replication.
LPC/PC describes lysophospholipid relative to parent phospholipid; PA/PC and
DG/PC describe relative phosphatidic-acid or diacylglycerol abundance versus PC.
These ratios can change through several synthesis and turnover routes. Qx
cannot choose among those routes or identify an enzyme.

We tested each ratio in one direction. For example, high LPC/PC means low
PC/LPC. Their log values have opposite signs. Reversing all score effects also
reverses group-score differences, but **squaring those differences gives the
same Qx**. The environmental correlation would reverse sign; its two-sided
association statistic and P value would remain the same. Thus the directions
are biologically opposite descriptions of the same balance, not two independent
tests. This statement concerns reversing the same modeled log-ratio, not
rebuilding a ratio from separately fitted component predictions.

##### Nominal-only Qx differentiation: empirical P < 0.05, FDR q ≥ 0.05

| Source trial | Lipid outcome | Qx | Empirical P | Expanded FDR q (308 tests) |
|---|---|---:|---:|---:|
| CTL | DG | 32.66 | 0.0169 | 0.07544 |
| LIN | PE | 33.70 | 0.0173 | 0.07612 |
| CTL | PC/PE | 34.50 | 0.0200 | 0.08324 |
| LIN | DGDG/MGDG | 30.42 | 0.0309 | 0.11606 |

#### D.3.2 Environmental associations: do lipid scores track climate and soil N?

**Question: are geographic lipid-score differences associated with a particular
climate variable more strongly than expected under the matched-SNP null?**
This is a separate environmental association test accompanying Qx, rather
than a new version of Qx with climate added. Qx asks whether groups differ
unusually; the climate test asks whether the score differences track annual
temperature, cold-month temperature, moisture or topsoil total N.

**GLS means generalized least squares.** It uses the fitted covariance of
the geographic groups so genetically related groups are not treated as fully
independent observations. **GLS r is the signed, covariance-adjusted correlation
between the lipid-score contrasts and environmental contrasts. It ranges from
−1 to +1**, not from minus infinity to plus infinity.

- **r > 0:** higher environmental values tend to align with higher lipid genetic scores.
- **r < 0:** higher environmental values tend to align with lower scores.
- **r near 0:** little linear alignment in this adjusted comparison.
- **r near −1 or +1:** strong negative or positive linear alignment. This does
  not establish cause or imply accurate prediction of an individual's lipids.

An r of +0.509 does **not** mean 50.9% more lipid, a 50.9% increase per degree,
or 50.9% prediction accuracy. To estimate a concentration change per degree
we would need an appropriate slope on a validated phenotype scale. The sign
says which direction the genetic-score association goes, not whether an allele
is beneficial. The P value tests extremeness relative to the matched null;
r's size alone does not determine significance.

##### Climate and soil-N associations: FDR < 0.05

| Source trial | Lipid outcome | Test / environmental variable | Accessions / groups | GLS r | Empirical P | Expanded FDR q (308 tests) |
|---|---|---|---|---:|---:|---:|
| CTL | FA | Annual mean temperature | 1,271 / 18 | -0.360 | 0.0007 | 0.00440 |
| CTL | FA | Aridity index (P/ET0) | 1,271 / 18 | +0.426 | 0.0001 | 0.00077 |
| CTL | FA | Driest-quarter precipitation | 1,271 / 18 | +0.489 | 0.0001 | 0.00077 |
| CTL | FA | Annual precipitation | 1,271 / 18 | +0.408 | 0.0001 | 0.00077 |
| CTL | FA | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.508 | 0.0001 | 0.00077 |
| CTL | LPC | Driest-quarter precipitation | 1,271 / 18 | -0.383 | 0.0052 | 0.02810 |
| CTL | LPC/PC | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | -0.368 | 0.0055 | 0.02871 |
| CTL | TG | Annual mean temperature | 1,271 / 18 | +0.509 | 0.0001 | 0.00077 |
| CTL | TG | Driest-quarter precipitation | 1,271 / 18 | -0.452 | 0.0001 | 0.00077 |
| CTL | TG | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | -0.326 | 0.0048 | 0.02640 |
| LIN | AEG | Annual mean temperature | 1,271 / 18 | -0.293 | 0.0001 | 0.00077 |
| LIN | AEG | Aridity index (P/ET0) | 1,271 / 18 | +0.322 | 0.0001 | 0.00077 |
| LIN | AEG | Driest-quarter precipitation | 1,271 / 18 | +0.406 | 0.0001 | 0.00077 |
| LIN | AEG | Annual precipitation | 1,271 / 18 | +0.299 | 0.0001 | 0.00077 |
| LIN | AEG | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.508 | 0.0001 | 0.00077 |
| LIN | Cer | Aridity index (P/ET0) | 1,271 / 18 | +0.246 | 0.0081 | 0.04024 |
| LIN | Cer | Driest-quarter precipitation | 1,271 / 18 | +0.369 | 0.0001 | 0.00077 |
| LIN | Cer | Annual precipitation | 1,271 / 18 | +0.279 | 0.0028 | 0.01597 |
| LIN | DGDG | Annual mean temperature | 1,271 / 18 | -0.362 | 0.0002 | 0.00137 |
| LIN | DGDG | Aridity index (P/ET0) | 1,271 / 18 | +0.387 | 0.0001 | 0.00077 |
| LIN | DGDG | Driest-quarter precipitation | 1,271 / 18 | +0.366 | 0.0003 | 0.00197 |
| LIN | DGDG | Annual precipitation | 1,271 / 18 | +0.372 | 0.0001 | 0.00077 |
| LIN | DGDG | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.509 | 0.0001 | 0.00077 |
| LIN | LPC | Annual mean temperature | 1,271 / 18 | -0.285 | 0.0001 | 0.00077 |
| LIN | LPC | Aridity index (P/ET0) | 1,271 / 18 | +0.329 | 0.0001 | 0.00077 |
| LIN | LPC | Driest-quarter precipitation | 1,271 / 18 | +0.356 | 0.0001 | 0.00077 |
| LIN | LPC | Annual precipitation | 1,271 / 18 | +0.301 | 0.0001 | 0.00077 |
| LIN | LPC | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.492 | 0.0001 | 0.00077 |
| LIN | MG | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.388 | 0.0097 | 0.04742 |
| LIN | PC | Annual mean temperature | 1,271 / 18 | -0.319 | 0.0002 | 0.00137 |
| LIN | PC | Aridity index (P/ET0) | 1,271 / 18 | +0.254 | 0.0009 | 0.00544 |
| LIN | PC | Driest-quarter precipitation | 1,271 / 18 | +0.427 | 0.0001 | 0.00077 |
| LIN | PC | Annual precipitation | 1,271 / 18 | +0.206 | 0.0064 | 0.03285 |
| LIN | PC | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.507 | 0.0001 | 0.00077 |
| LIN | PG | Annual mean temperature | 1,271 / 18 | -0.348 | 0.0002 | 0.00137 |
| LIN | PG | Aridity index (P/ET0) | 1,271 / 18 | +0.342 | 0.0001 | 0.00077 |
| LIN | PG | Driest-quarter precipitation | 1,271 / 18 | +0.395 | 0.0001 | 0.00077 |
| LIN | PG | Annual precipitation | 1,271 / 18 | +0.318 | 0.0002 | 0.00137 |
| LIN | PG | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.515 | 0.0001 | 0.00077 |

**What the TG examples actually mean.** CTL TG has annual-temperature
r = +0.509 (P = 0.0001, q = 0.00077). Across the ancestry-adjusted geographic
comparison, landraces from warmer origins tend to carry more of the alleles
estimated in CTL SAP to increase TG, relative to alleles estimated to reduce
it. TG also has driest-quarter-rainfall r = −0.452 (P = 0.0001, q = 0.00077):
origins with less rain during their driest quarter tend to have higher CTL-derived
TG scores; wetter dry quarters tend to have lower scores. These are distinct
univariate associations. They do not show that warming or withholding water
caused TG to increase in a plant, or that heat and rainfall have independent
effects. Aridity and annual rainfall also covary strongly in this collection.

The direction makes TG a useful physiological follow-up: plant heat-stress
experiments link TG formation to redistribution of fatty acids during membrane
remodeling and thermotolerance. That external evidence motivates a hypothesis;
it does not validate our sorghum scores or show that this mechanism caused
the observed geographic association.
[Mueller et al. (2017)](https://pubmed.ncbi.nlm.nih.gov/28733391/).

**Membrane-lipid sums.** LIN PC, PG, DGDG and LPC show positive moisture
associations and negative annual-temperature associations in the FDR table.
For example, LIN PC's annual-temperature r = −0.319 means higher PC genetic
scores tend to occur toward cooler origins in the adjusted comparison; its
annual-rainfall r = +0.206 means scores tend to be higher toward wetter origins.
These patterns nominate membrane-lipid composition for follow-up, but are
not measurements of membrane fluidity, desaturation or drought tolerance.
Class totals also do not reveal which acyl chains or molecular species changed.
Direct sorghum experiments show that drought-related lipid remodeling depends
on cultivar, which argues against assuming one universal response.
[Sorghum water-deficit study](https://doi.org/10.1016/j.plaphy.2022.02.015).

**Topsoil nitrogen: nine associations pass both corrections.** Eight are class
sums and one is **CTL LPC/PC**. The table uses the expanded 308-test q values;
the separate soil-N report also retains the 44-test soil-only correction,
which identifies the same nine associations.

CTL LPC/PC has r = −0.368, P = 0.0055 and expanded q = 0.02871. This means
lower-total-N origins tend to carry higher CTL-derived genetic scores for
LPC relative to PC. It does not establish whether LPC rose, PC fell or a
particular enzyme changed. CTL TG also tends toward higher scores at
lower-N origins (r = −0.326, q = 0.02640). Conversely, LIN PC, LPC, PG and
DGDG scores associate positively with soil N (r approximately +0.49 to +0.52).
LIN labels the source trial used to estimate effects; this does not mean
LIN plants were experimentally grown in these collection-site soils.

LIN LPC/PC points in the opposite direction from CTL (r = +0.406), but is
nominal-only (P = 0.0211, expanded q = 0.08551). CTL LPC and PS and LIN Cer
are also nominal-only for soil N. These four rows are included in the same
nominal-only environmental table as the weaker climate results.

Soil N closely covaries with aridity index (r = 0.838), dry-quarter rainfall
(r = 0.839) and annual rainfall (r = 0.763) across the 16 retained groups.
Thus the associations may overlap the existing moisture gradient: the test
does not isolate an independent nitrogen effect. Total soil N also differs
from plant-available N or fertilizer supply. These results nominate lipid
balances for nutrient-environment follow-up, not a demonstrated response to
withholding nitrogen, phospholipid replacement or nitrogen-mediated adaptation.
The smaller soil cohort also means its correlations cannot be ranked against
the climate correlations as if they came from identical observations.

##### Nominal-only environmental associations: empirical P < 0.05, FDR q ≥ 0.05

**No ratio–temperature/moisture association passes FDR; CTL LPC/PC–soil N
does.** Four ratio–climate
associations are nominally significant (empirical P < 0.05): CTL LPC/PC versus
dry-quarter rainfall, LIN DGDG/MGDG versus annual temperature, and LIN LPC/PC
versus aridity index and annual rainfall. They are candidates to discuss,
not corrected discoveries. Their exact P and q values appear below.

**LIN DGDG/MGDG versus annual temperature:** r = +0.419, P = 0.0204 and
q = 0.08378. The LIN-derived genetic score for DGDG relative to MGDG tends
to be higher in landraces from warmer origins. DGDG favors bilayers whereas
MGDG favors non-bilayer phases, making their balance relevant to membrane
organization. This supports a membrane-organization hypothesis, not a claim
that the LIN plants replaced phospholipids because of nutrient deficiency.
[Galactolipid membrane study](https://doi.org/10.1093/pcp/pcz041).

Phosphate-starved plants can replace some phospholipids with phosphorus-free
lipids such as DGDG. But **both DGDG and MGDG lack phosphorus**, so their ratio
alone does not quantify phospholipid replacement; a contrast such as DGDG/PC,
plus physiological evidence, would address that hypothesis more directly.
We do not have a significant DGDG/PC climate result in this five-ratio Qx pilot.
Furthermore, LIN combines year, management and developmental differences,
and source fertilizer treatment is not the collection-site climate variable.
[Phosphate-remodeling review](https://pmc.ncbi.nlm.nih.gov/articles/PMC9460063/).

**LPC/PC and moisture:** CTL LPC/PC has a nominal negative association with
rainfall in the driest quarter (r = −0.304, P = 0.0131, q = 0.06113), pointing
toward higher relative LPC scores at drier origins. LIN LPC/PC instead has
nominal positive associations with aridity index (r = +0.415) and annual
rainfall (r = +0.370), pointing toward higher relative LPC scores at wetter
origins. These opposite nominal directions do not support a single consistent
moisture response across the source trials. Different source effects and
trial confounding require investigation before a mechanistic interpretation.

| Source trial | Lipid outcome | Test / environmental variable | Accessions / groups | GLS r | Empirical P | Expanded FDR q (308 tests) |
|---|---|---|---|---:|---:|---:|
| CTL | DG | Coldest-month minimum temperature | 1,271 / 18 | -0.350 | 0.0472 | 0.16710 |
| CTL | LPC | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | -0.368 | 0.0123 | 0.05828 |
| CTL | LPC/PC | Driest-quarter precipitation | 1,271 / 18 | -0.304 | 0.0131 | 0.06113 |
| CTL | LPE | Annual mean temperature | 1,271 / 18 | +0.337 | 0.0230 | 0.08967 |
| CTL | MG | Aridity index (P/ET0) | 1,271 / 18 | +0.264 | 0.0320 | 0.11733 |
| CTL | MG | Annual precipitation | 1,271 / 18 | +0.257 | 0.0374 | 0.13394 |
| CTL | PE | Driest-quarter precipitation | 1,271 / 18 | +0.447 | 0.0305 | 0.11598 |
| CTL | PS | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | -0.262 | 0.0224 | 0.08960 |
| CTL | TG | Coldest-month minimum temperature | 1,271 / 18 | +0.268 | 0.0179 | 0.07765 |
| CTL | TG | Aridity index (P/ET0) | 1,271 / 18 | -0.270 | 0.0229 | 0.08967 |
| LIN | Cer | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.200 | 0.0316 | 0.11726 |
| LIN | DGDG/MGDG | Annual mean temperature | 1,271 / 18 | +0.419 | 0.0204 | 0.08378 |
| LIN | LPC | Coldest-month minimum temperature | 1,271 / 18 | +0.115 | 0.0333 | 0.12066 |
| LIN | LPC/PC | Aridity index (P/ET0) | 1,271 / 18 | +0.415 | 0.0142 | 0.06528 |
| LIN | LPC/PC | Annual precipitation | 1,271 / 18 | +0.370 | 0.0302 | 0.11598 |
| LIN | LPC/PC | Topsoil total nitrogen (0–5 cm) | 1,121 / 16 | +0.406 | 0.0211 | 0.08551 |
| LIN | LPE | Driest-quarter precipitation | 1,271 / 18 | +0.384 | 0.0200 | 0.08324 |
| LIN | PE | Aridity index (P/ET0) | 1,271 / 18 | -0.406 | 0.0194 | 0.08299 |
| LIN | PE | Annual precipitation | 1,271 / 18 | -0.426 | 0.0149 | 0.06749 |

**Separate evidence from the existing predicted-score GWAS.** The archived
candidate table includes **SORBI_3009G014600, annotated phospholipase A1**, for
CTL LPC/PC with XGBoost (closest marker 7,496 bp away), and
**SORBI_3001G008600, NPC4-related phospholipase C family**, for LIN DG/PC with
LASSO and elastic net (overlapping markers). Both component predictions varied
in these entries. These are positional/family-annotation candidates from the
earlier predicted-score GWAS, not genes identified by Qx or demonstrated
causal regulators. The flagged LIN LPC/PC NPC4-related entries involved a
constant component and are not used as ratio-specific support here.
The records are retained as a separate follow-up link; they do not validate
the climate associations or local adaptation.

**Empirical P** asks how unusual a statistic is against the matched random
SNP sets. **FDR q** additionally accounts for the 308 planned tests. The
smallest possible empirical P is 0.0001 with these 9,999 resamples; that value
is a finite resolution floor, not P = 0. Nominal-only means P < 0.05 but
q ≥ 0.05. A nominal result can motivate follow-up without being called a
corrected discovery. Berg and Coop reported unadjusted empirical P values
in their exploratory application and explicitly noted that larger screens
may require correction; we present both.
[Original Qx paper](https://doi.org/10.1371/journal.pgen.1004412).

The null matches source MAF but lacks verified imputation-status and
background-selection matching. Source score loci were selected at exploratory
p < 0.005. Country groups are provisional geographic units. Source structure,
imputation and effect-estimation error remain limitations. The earlier
source-conditioned pipeline analysis found no corrected signal; both its
conditioning and null comparison differ from this ordinary analysis. These
results are therefore sensitive to method assumptions.

**The final output is a set of candidate lipid traits and balances for
validation.** There are 25 FDR-significant geographic-differentiation tests
(20 sums and five ratios), 39 FDR-significant environmental associations, and 23
additional nominal-only tests. They prioritize which lipid phenotypes to
measure in landraces or controlled experiments and which group-score patterns
to inspect. They do not establish selected genes, causal nutrient responses,
fitness benefits or confirmed local adaptation.

The separate measured-SAP Qpc pilot found no nominal or FDR-significant sums
or ratios, including its log10 sensitivity. It is a different population and
test, so it neither validates nor automatically disproves the Lasky score
patterns. The disagreement and sensitivity to null assumptions must remain
visible when these results are discussed in a manuscript.

[Full results and interpretation](docs/results/sorghum_lipid_original_qx/review/README.md) · [Combined climate and soil-N CSV](docs/results/sorghum_lipid_soil_n/review/expanded_all_tests.csv) · [Combined nominal-only CSV](docs/results/sorghum_lipid_soil_n/review/combined_nominal_only.csv) · [Separate ratio-GWAS records](docs/results/sorghum_lipid_original_qx/review/separate_ratio_gwas_context.csv) · [Qx methods](docs/SORGHUM_LIPID_ORIGINAL_QX.md) · [Soil-N methods](docs/SORGHUM_LIPID_SOIL_N.md)

<a id="section-e"></a>
## E. Data, methods and manuscript

<a id="saved-results-and-figure-code"></a>
<a id="saved-results"></a>
### E.1 Saved results and figure code

- [Combined summary CSV](docs/results/benchmark_summary.csv): 36 dataset/selection/model combinations, including all three rice neural networks.
- [Combined split scores CSV](docs/results/benchmark_splits.csv): 180 unique scores; repeated rrBLUP baselines count only once.
- [Original run CSV archives](docs/results/runs/): all 15 completed five-split runs, including test predictions, original summaries and paired comparisons.
- [Export script](scripts/export_benchmark_results.py): rebuilds tables and archives from the named local runs; checks duplicated baseline scores for agreement.
- [Figure script](manuscript/scripts/plot_results.R): uses ggplot2 and the supplied 24-point theme; creates one PNG/PDF per experiment with captions in this README and no embedded titles.
- [FT10 transfer archive](docs/results/ft10_transfer/README.md): 30 scores (nine models plus a source-mean baseline for each of three experiments) and 5,820 target predictions, kept separate from the five-split results.
- [Transfer export script](scripts/export_ft10_transfer_results.py) verifies all saved metrics against individual predictions; [transfer figure script](manuscript/scripts/plot_results.R) uses the same supplied theme for three separate PNG/PDF figures.
- [Cauline leaf number LD archive](docs/results/cl_ld/README.md): 10 scores including the source-mean baseline and 1,940 predictions, with missing outcomes preserved. [Export script](scripts/export_cl_ld_results.py) and [figure script](manuscript/scripts/plot_results.R).

To regenerate the displayed figures from saved results, without training or GWAS:

```bash
python3 manuscript/scripts/prepare_figure_data.py
Rscript manuscript/scripts/plot_results.R
Rscript manuscript/scripts/plot_measured_traits.R
```

[Figure sources, formatting and output layout](manuscript/FIGURES.md).

To re-export from the original local run folders:

```sh
python3 scripts/export_benchmark_results.py
python3 scripts/export_ft10_transfer_results.py
python3 scripts/export_cl_ld_results.py
```

The CSV archives preserve numerical outputs, not fitted models or raw genotype
matrices; those remain in the local run folders. RMSE/MAE across different trait
scales should not be compared directly.

<a id="within-panel-preprocessing-and-evaluation"></a>
<a id="preprocessing"></a>
### E.2 Within-panel preprocessing and evaluation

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

<a id="running-the-experiments"></a>
<a id="running-experiments"></a>
### E.3 Running the experiments

See [example commands](docs/EXAMPLE_COMMANDS.md) for package installation, all
maize/wheat/rice scripts and baseline-path settings. The [detailed run guide](docs/RUN_GUIDE.md)
provides additional implementation details for the earlier maize/wheat examples.
Scripts in `examples/` fit models only when you run them; source-only functions
live in `R/`. Preprocessing checks are in `tests/`.

<a id="what-these-experiments-establish"></a>
<a id="interpretation"></a>
### E.4 Interpretation and limitations

These fixed-setting exploratory benchmarks favour different models in different
datasets. The one-step RNN leads the Arabidopsis FT10 comparison on mean correlation, RMSE and MAE; classical methods lead the other datasets.
A larger marker panel or a mapping population would be a new experiment, not a
guarantee that a neural network wins. Future comparisons should predefine tuning and reserve
independent evaluation data, with population/family holdouts where relevant.

The external flowering-time experiments show useful ranking across studies,
alongside large systematic prediction offsets. The LD arm favors rrBLUP; in the
GWAS arm XGBoost leads correlation and rrBLUP leads RMSE/MAE. These external
results assess a different task from the within-panel five-split benchmarks.

Future large-panel prediction experiments will use genotype QC and LD pruning
as the default marker-selection workflow, without an additional GWAS-selection
arm. Completed GWAS comparisons remain available in the results archives.

<a id="manuscript-and-additional-genome-wide-maize-experiments"></a>
<a id="manuscript"></a>
### E.5 Manuscript and additional experiments

The Methods and Results draft uses the supplied Springer Nature LaTeX template.
See [the manuscript source](manuscript/predictotype.tex),
[compiled PDF](manuscript/predictotype.pdf) and
[drafting notes](manuscript/README.md). Introduction and Discussion are not drafted.

All nine models completed Ames-to-Goodman prediction for Zn, Fe, Mg, Mn and
genome-wide plant height. Each trait also has nine predicted-score scans and an
observed-phenotype scan, with positional annotation and v5 gene cross-references.
The [archived results](docs/results/maize_extension/README.md) include predictions,
metrics, gene tables, fit time, process peak memory and Slurm accounting.
[Input preparation](scripts/prepare_maize_extension.R),
[model fitting](scripts/maize_extension_models.R),
[association scans](scripts/maize_extension_gwas.R) and
[Slurm submission](scripts/slurm/submit_maize_extension.sh) are retained.
The [validation note](docs/VALIDATION_AND_RESOURCES.md) distinguishes existing MLM
controls from proposed prediction and candidate-recovery validation.

<a id="references"></a>
## F. References

- [TASSEL tutorial panel](https://tassel.maizegenetics.net/user_manual/appendix/tasseltutorialdatasets/)
- [BGLR package and wheat data](https://cloud.r-project.org/web/packages/BGLR/refman/BGLR.html)
- [rrBLUP](https://cran.r-project.org/package=rrBLUP)
- [glmnet](https://cran.r-project.org/package=glmnet), [ranger](https://cran.r-project.org/package=ranger), [XGBoost](https://cran.r-project.org/package=xgboost), [e1071](https://cran.r-project.org/package=e1071)
- [Keras 3 for R](https://keras3.posit.co/)
- [GWAS-based feature selection and independent evaluation](https://pmc.ncbi.nlm.nih.gov/articles/PMC4476450/)
