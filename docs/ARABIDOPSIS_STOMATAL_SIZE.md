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
replication. Prediction fitting has now completed; score GWAS remains to be run.

## Completed prediction results

All nine models completed using 85,815 SNPs. XGBoost had the highest correlation
(0.298) and lowest RMSE (6.502 µm²) on the 44 measured targets, compared with
source-mean RMSE 6.706 µm². RNN RMSE was 7.198 and DNN RMSE 8.383 µm², both
worse than the source-mean baseline. These are modest transfer predictions;
candidate genes from their scores will not establish independent trait discovery.

[Full ten-row summary CSV](results/stomatal_size_transfer/prediction_summary.csv)
and [source/checksum](results/stomatal_size_transfer/provenance.json) preserve
the completed results without rounding.

## Fixed workflow

Use source-only MAF ≥0.01, missingness ≤0.05 and LD pruning (50 kb, step 1,
r² = 0.2). There is **no GWAS selection or marker cap**. Imputed target markers
must pass the existing quality eligibility rule (observed anchors or estimated
DR2 ≥0.8). Marker means and additional usability checks use source training
genotypes. QC/LD is recomputed for this frozen cohort; no density GWAS hits are
used. The completed prediction panel retained 85,815 markers.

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

## Next: all-model score GWAS and gene annotation

Use the completed prediction run; do not rerun model training. In R from the
repository root:

```r
source("scripts/arabidopsis_stomatal_size_gwas.R")
stomatal_size_gwas <- run_stomatal_size_gwas(stomatal_size_models$output_dir)
stomatal_size_gwas$summary

stomatal_size_annotation <- annotate_stomatal_size_hits(
  stomatal_size_gwas$output_dir
)
stomatal_size_annotation
```

If the prediction object is no longer in memory, pass the saved path:

```r
stomatal_size_gwas <- run_stomatal_size_gwas(
  "~/Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-stomatal-size-ld/atpoly-stomatal-size-genomewide-ld-external-models-1549821438320"
)
```

The scan uses every model's predictions for all **194 targets**. The 44 measured
outcomes are not substituted into these scans. The constant source-mean baseline
is excluded. Target MAF ≥0.01 and nonzero-variance QC may reduce the 85,815-marker
prediction panel; the actual tested count is saved in the scan summary.

The association model is the same as for density and δ¹³C: target kinship,
three genotype PCs, a separate rrBLUP null fit per predicted outcome, and
P3D-style blockwise GLS F tests. Outputs include every model's associations,
within-model Bonferroni/BH and Bonferroni over all requested models × markers,
settings, score vectors and provenance. Failed scans stay visible.

Annotation uses the same local `Arabidopsis_thaliana.TAIR10.62.gff3`, ±10 kb
gene-body windows, all direct overlaps and separately labelled nearest genes.
The strict across-model threshold is primary; broader per-model results are
also saved. Empty hit sets produce empty tables. Entirely failed scans are
rejected by annotation. CSVs and a method note go into `gene_annotation/` inside
the specific GWAS output directory. Gene-function literature review is a later
manual step using the actual resulting candidates.

The annotation can alternatively be run in Terminal:

```bash
python3 scripts/annotate_stomatal_size_gwas.py --gwas-dir "/path/printed/by/stomatal_size_gwas"
```

Only R packages `rrBLUP`, `data.table`, `jsonlite` and Python 3's standard library
are needed for these steps; no additional installation is expected. If R cannot
find Python, pass `python="/opt/anaconda3/envs/predictotype/bin/python"` to
`annotate_stomatal_size_hits()`.

The new scan wrapper passed synthetic tests with mocked association statistics;
annotation passed tiny GFF/association checks for strict, broader-only and empty
hit sets. No real size GWAS was run while preparing these scripts.
