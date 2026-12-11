# Stomatal size: 1001 Genomes to AtPoly

The next prepared phenotype is **stomatal size**,
[AraPheno 750](https://arapheno.1001genomes.org/phenotype/750/), from the
Dittberner et al. study. Values are accession means from microscopy of
seven-week-old plants. The paper reports area in **µm²**, with a range of about
95–135 µm². AraPheno's millimeter ontology is inconsistent with the paper;
we retain the supplied numerical values without rescaling or log transformation.
[Original study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7611081/).

## Audited availability

The downloaded AtPoly `phenotypes.pheno` header contains no stomatal-size trait.
This does **not** mean no measurements exist for any AtPoly accession:
AraPheno supplies separate observations for 44 of our targets.

| Role | Accessions |
|---|---:|
| Measured 1001 source accessions, excluding every target | 286 |
| Measured AtPoly targets reserved for evaluation | 44 |
| AtPoly targets without measurements in AraPheno 750 | 150 |
| All prediction targets | 194 |

The [saved metadata audit](results/stomatal_size_cohort_audit.json) includes the
checked AtPoly header, phenotype checksum, ranges and cohort counts. Source and
target IDs do not overlap. Aliases/close relatives remain a limitation. This
trait uses the same growth study as density and is not independent environmental
replication. No performance or hit count has yet been measured for size.

## Fixed workflow

Use source-only MAF ≥0.01, missingness ≤0.05 and LD pruning (50 kb, step 1,
r² = 0.2). There is **no GWAS selection or marker cap**. Imputed target markers
must pass the existing quality eligibility rule (observed anchors or estimated
DR2 ≥0.8). Marker means and additional usability checks use source training
genotypes. QC/LD is recomputed for this frozen cohort; no density GWAS hits are
used. The retained marker count will be reported after selection/export.

Compare rrBLUP, LASSO, elastic net, random forest, XGBoost, SVM, DNN, CNN and
one-step LSTM/RNN against a source-mean baseline. Seed 123; neural controls remain
100 maximum epochs, patience 15, batch size 32 and learning rate 0.001. Other
controls match density: source-only five-fold lambda CV, elastic-net alpha 0.5,
500-tree forest, and XGBoost 500 trees/depth 3/learning rate 0.01.

Every target phenotype is withheld from model fitting and neural early stopping.
Only the 44 observed targets contribute to metrics; the remaining values stay
`NA`. This is a fixed external comparison, not five outer splits or a fully
nested tuning benchmark. Genotype preprocessing precedes internal CV.

## Run locally

Metadata preparation has completed. It can be repeated with unchanged inputs.
From the repository root:

```bash
conda activate predictotype
python scripts/arabidopsis_stomatal_size.py prepare
python scripts/arabidopsis_stomatal_size.py check-tools
python scripts/arabidopsis_stomatal_size.py select
python scripts/arabidopsis_stomatal_size.py export
```

Then in a fresh R session:

```r
source("scripts/use_conda_backend.R")
source("examples/arabidopsis_stomatal_size_models.R")
stomatal_size_models$summary
stomatal_size_models$output_dir
```

No new installation is needed beyond the working density environment: Python
with NumPy, PLINK 1.9, and R's data.table, jsonlite, rrBLUP, glmnet, ranger,
xgboost, e1071, keras3 and reticulate with the configured TensorFlow backend.
GEMMA is not required. If PLINK discovery fails, supply
`--plink "$HOME/Documents/software/plink_mac_20231211/plink"` to `check-tools`
and `select`.

Large files stay outside Git under
`~/Documents/Research/data/Arabidopsis/1001_Genomes_Data/` in
`stomatal-size-phenotype-audit/` and `atpoly-stomatal-size-ld/`.
The model run saves summary metrics, all target predictions, and separate
measured/unmeasured prediction files. No GWAS starts automatically.

## Checks completed

Synthetic metadata tests check invalid observations, frozen cohort protection,
source/target separation and LD-only command dispatch. The R example test uses
a stub instead of fitting models:

```bash
python tests/check_stomatal_size_workflow.py
Rscript --vanilla tests/check_stomatal_size_example.R
```

Metadata preparation and these checks passed. QC/LD, genotype export, model
training and GWAS were **not run** while preparing this experiment. Interpret
future candidate genes using the
[prediction-versus-candidate evidence note](results/transfer_candidate_review/README.md).
