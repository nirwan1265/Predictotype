# Cauline leaf number: held-out prediction and exploratory association mapping

CL is cauline leaf number from [AraPheno phenotype 705](https://arapheno.1001genomes.org/phenotype/705/),
part of the 1001 Genomes & easyGWAS study. It is not rosette leaf number (RL).
Preparation matched 904 unique measured accessions to the local 1001 genotypes.
Excluding all 194 currently imputed AtPoly targets leaves **818 training accessions**.
Of those targets, **86 have measured CL** and **108 have no measured CL in this
phenotype file**. Training and target exact IDs do not overlap.

The prediction and target-GWAS runs are now complete. See the
[checked results, Manhattan figure data and annotations](results/cl_score_review/README.md)
and [candidate-gene literature review](results/cl_score_review/LITERATURE.md).
The commands below reproduce the workflow; they need not be rerun to view results.

Measurements for source and measured targets come from the same phenotype study.
This is held-out accession and genotype-platform evaluation, not independent
replication in another growing experiment. The original BED provides source
calls; the existing genome-wide imputation provides target dosages. No new
imputation is required. Alias/near-duplicate and original imputation limitations
remain; this experiment excludes exact target IDs from training and the reference.

## Frozen design

- Trait-specific source-only MAF >=0.01, missingness <=0.05, then two selection arms.
- LD: PLINK 50 kb window, step 1, r2=0.2.
- GWAS: rrBLUP-backed P3D mixed model, source kinship and three source PCs,
  nominal p <0.05 on the full source-QC pool. This is a prediction filter, not a
  genome-wide significance threshold. No SNP cap and no reuse of FT10/P31 lists.
- Candidate genotype pool: existing observed anchors plus imputed sites with
  estimated DR2 >=0.8. DR2 comes from the existing 194-target imputation.
- Nine models for each arm, same controls/seed as the previous external experiment.
  Neural networks use maximum 100 epochs, patience 15, batch size 32, lr 0.001;
  their early stopping reserves 20% of source samples. This is not five splits.
- No target outcomes passed into the model fitting adapter. All targets receive
  predictions; absent outcomes remain NA. Metrics use only the 86 observed targets.
  `n_predicted` is 194 and `n` is 86. A source-mean baseline is included.
- The exploratory association comparison is pre-specified as **LD rrBLUP**,
  regardless of target model rankings. It does not select the best-looking model.

## Run from the repository root

Existing installations suffice: Python/NumPy in `predictotype`, PLINK 1.9,
R rrBLUP/data.table/jsonlite, and the nine-model dependencies already used for
phosphorus and flowering time. No new environment is required.

The metadata-only preparation has already been performed. It can be repeated:

```bash
conda activate predictotype
python scripts/arabidopsis_cl.py prepare
python scripts/arabidopsis_cl.py check-tools
```

Run fresh CL selection, then export after it succeeds:

```bash
python scripts/arabidopsis_cl.py select
python scripts/arabidopsis_cl.py export
```

Selection output: external
`~/Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-cl-ld-gwas-comparison/`.
`selection_summary.json` gives actual retained counts and a single-matrix memory
lower bound. Repeating an identical selection command reuses completed stages;
an interrupted R scan restarts that stage. Changed code/settings require a new
output directory. The progress log is `gwas.console.log` in the selection folder.

Then in a fresh R session:

```r
source("scripts/use_conda_backend.R")
source("examples/arabidopsis_cl_models.R")
cl_models$summary
cl_models$output_dir
```

This runs rrBLUP, LASSO, elastic net, random forest, XGBoost, SVM, DNN, CNN and RNN
on each available selection arm. Outputs include metrics, all 194 target predictions
with measured values or NA, training details and combined results. No marker cutoff,
model settings, target calibration or prediction rounding are chosen from the 86
observed outcomes. The continuous predictions are retained even though CL is a count.
LASSO/elastic-net internal lambda CV follows outer source-wide feature selection;
its scores are not reported as unbiased nested validation.

## Separate exploratory GWAS stage

### One-command run from the completed predictions

The saved CL predictions are now available. From the repository root in R:

```r
source("examples/arabidopsis_cl_gwas.R")
```

This does not retrain models. It runs two distinct analyses:

1. `cl_gwas`: the original pre-specified measured-versus-rrBLUP comparison on
   the same 86 measured targets, with shared kinship and three genotype PCs.
2. `cl_scores_gwas`: separate predicted-score scans for all nine models on all
   194 targets. This is an exploratory extension after prediction results were
   inspected, not part of the original pre-specified rrBLUP comparison. It uses
   the actual LD-selected prediction markers, additional target MAF/variance QC,
   shared kinship/three PCs and an outcome-specific P3D null fit. It reports
   within-model Bonferroni/BH and Bonferroni across nine models × tested SNPs.

`cl_scores_annotation` then annotates the all-model score hits using the same
TAIR10.62 GFF3 and ±10 kb gene-body windows. Strict across-model and broader
within-model tables are separate; nearest genes outside the window are labelled.
This is positional annotation only; gene-function literature review follows
inspection of the resulting candidates. The paired 86-target scan outputs are
retained separately and are not mixed into the all-model annotation tables.

The example pins the completed LD prediction and comparison directory names.
`ATPOLY_CL_SELECTION_DIR` can change their parent directory. Existing R packages
`rrBLUP`, `data.table`, `jsonlite` and Python 3 suffice; TensorFlow and GEMMA are
not needed. All outputs are saved in new directories outside Git, under the
original run folders. If automatic annotation fails after scans finish, reuse
`annotate_cl_scores_hits(cl_scores_gwas$output_dir)` rather than rerunning GWAS.

The new wrapper passed synthetic checks with mocked association statistics;
annotation passed tiny-GFF tests for strict, broader-only and empty hit sets.
No real CL GWAS or model fitting was run while preparing this extension.

### Original paired-scan interface

After prediction finishes, explicitly run:

```r
source("scripts/arabidopsis_cl_gwas.R")
cl_gwas <- run_cl_gwas(cl_models$output_dir)
cl_gwas$summary
cl_gwas$output_dir
```

In a new R session, supply the saved `model-comparison-*` directory instead of
`cl_models$output_dir`. TensorFlow is not needed for this stage.

The default compares GWAS of measured CL and predicted CL on **the same 86
accessions**. It scans the retained **source LD-pruned prediction panel**, after
additional genotype-only target MAF/variance QC. It does not scan all three million
candidate SNPs or only the source GWAS p<0.05 list. A shared target relationship
matrix and three target PCs are used for both scans. Each outcome gets its own
null-model variance-component fit. Dosages count the same allele in both scans.

Outputs include:

- `paired_measured_targets/observed_associations.csv`
- `paired_measured_targets/predicted_associations.csv`
- `paired_measured_targets/paired_associations.csv`
- `paired_measured_targets/comparison_summary.csv`
- Shared IDs, SNPs, kinship/covariates, target QC and null-model details.

The association tables report raw p-values, Bonferroni-adjusted p-values and BH
q-values. Summary hit counts use Bonferroni-adjusted p<0.05. Overlap counts refer
to **markers**, not independent loci. No genes are automatically called causal;
biological annotation needs verified genome coordinates and separate evidence.

To additionally map the predicted score across all 194 targets:

```r
cl_gwas <- run_cl_gwas(cl_models$output_dir, include_all_targets=TRUE)
```

This also writes `predicted_only_all_targets/`, with its own genotype QC and
relationship matrix. Its p-values are not directly comparable with the 86-sample
scan as though sample size and design were identical.

**Interpretation:** SNPs generated the predicted score. Associations with that
score can reflect the predictor's construction and LD, even without useful
phenotype prediction. Shared hits do not independently validate the model,
prove biological effects, or establish replication. The 86 measured-target
prediction metrics are the direct prediction check; measured-target GWAS has
limited power. Predicted-only results remain exploratory even with tiny adjusted
p-values. Overlap with catalog hits derived from the source study is not independent
confirmation either.

## Files and reproducibility

`cl-phenotype-audit/` outside Git stores the raw 705 observations, source outcomes,
measured-target outcomes, fixed `CL_cohort.json`, hashes and cohort counts. The
selection stage reads the source outcomes and manifest IDs, not target outcome
values. All 194 target outcomes are withheld from `gp_fit(..., score=FALSE)`;
measured values are attached only for reporting/evaluation.

Override Python locations with `--audit-dir`, `--genomewide`, `--selection-dir`;
set `ATPOLY_CL_SELECTION_DIR` in R to the chosen selection output. PLINK and Rscript
paths can be supplied with `--plink` and `--rscript`.

## Checks performed

Metadata preparation and tool-path discovery were run. Synthetic checks cover
source/test separation, target subsetting, missing outcomes remaining NA, unchanged
predictions after withholding target outcomes, measured-only scoring, original
source BED genotypes and paired association alignment. Synthetic association
p-values match rrBLUP GWAS; the user-facing GWAS runner was exercised on tiny
synthetic saved predictions. Existing phosphorus and FT10 guards pass.
No project-data QC/LD/GWAS, dosage export or model training was run by the assistant.

```bash
python tests/check_cl_workflow.py
Rscript --vanilla tests/check_unlabelled_prediction.R
Rscript --vanilla tests/check_cl_gwas.R
```
