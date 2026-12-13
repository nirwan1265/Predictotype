# Phosphorus phenotype availability audit

Audited on 2026-12-10. No project GWAS, imputation or prediction training was run.
The preparation script is `scripts/audit_arabidopsis_nutrients.py`; it downloads
and caches the public AraPheno catalog and observations, matches exact accession
IDs, checks local AtPoly P31 values against AraPheno, and saves candidate cohorts.

The catalog search found no nitrogen/nitrate/ammonium matches in phenotype name,
trait ontology name, scoring or study name. This does not establish that no
nitrogen dataset exists outside this catalog.

| Phenotype | Measurements | Unique accessions | Matching local 1001 FAM |
| --- | ---: | ---: | ---: |
| Ion Concentration P31, AraPheno 273 | 2,702 | 352 | 150 |
| Atwell P31, AraPheno 65 | 93 | 93 | 62 |
| Leaf P Mine, AraPheno 1392 | 200 | 200 | 81 |

P31 is leaf phosphorus concentration. The 2,702 source rows include biological
replicates and repeated control accessions; they are not independent genotypes.
The preparation takes an arithmetic mean per accession and retains observation
counts and all raw values. The export has no batch labels for batch adjustment.

## Candidate cross-cohort design

Train on AraPheno 273 accessions with original 1001 BED genotypes, excluding all
93 Atwell P31 target IDs. This leaves **112 source accessions** (150 minus 38
shared IDs) and **93 target accessions**, with zero exact-ID overlap. The local
AtPoly phenotype values and accession IDs agree exactly with AraPheno 65.

All 93 target accessions are in the existing 194-accession genome-wide imputation,
and none are in its reference. The existing dosage files can therefore be subset
without repeating imputation. Keep original BED genotypes for the source samples.
Of the 112 possible training samples, 47 were targets in the older FT10 experiment
and were excluded from its imputation reference. They are not P31 test accessions;
they can be P31 training samples using their original 1001 genotypes. Consequently,
the P31 entry point uses an explicit source/test manifest, original BED calls for
all source samples, and a 93-sample subset of the imputed target panel.

The phosphorus workflow is now implemented. It computes fresh source-training
QC/LD/GWAS; it never uses the FT10-selected marker lists. The selection stage reads
source P31 values and frozen target IDs, but never opens the target phenotype file.
Target P31 values are read only by the prediction preparation/evaluation stage.

This is a small exploratory cohort. Study 16 combines ionomics work across
publications; independence of its measurements from the Atwell study is not
established by catalog metadata alone. Shared exact accession IDs are excluded,
but aliases/near-duplicates and phenotype provenance still require review before
claiming independent-study validation. AraPheno 273 and 65 provide a generic
concentration unit; do not label errors as mg/g or microgram/g without verifying
original units. The Pb Mine phenotype is a different growth environment and is
not pooled with P31.

## Prepared files

Outside Git, in
`~/Documents/Research/data/Arabidopsis/1001_Genomes_Data/phosphorus-phenotype-audit/`:

- `source_P31_training.csv`: 112 training accessions, columns `IID,P31,n_observations`.
- `source_P31_means_all.csv`: accession means for all 352 source accessions.
- `target_P31.csv`: 93 target accessions, columns `sample,P31`.
- `excluded_source_target_overlap.csv`: 38 shared genotyped source IDs excluded.
- `audit.json`: counts, cohort membership diagnostics and limitations.
- `arapheno_*_values.json`: raw observations, cached without overwriting.
- `candidate_metadata.json` and `provenance.json`: metadata, URLs and checksums.

To repeat the availability audit only (no fitting):

```bash
python scripts/audit_arabidopsis_nutrients.py
```

Sources: [AraPheno catalog](https://arapheno.1001genomes.org/rest/phenotype/list.json),
[Ion Concentration study](https://arapheno.1001genomes.org/study/16/),
[Atwell P31](https://arapheno.1001genomes.org/phenotype/65/),
[Leaf P Mine](https://arapheno.1001genomes.org/phenotype/1392/).

## Continue the completed run: target GWAS and annotation

P31 is **present in the AtPoly phenotype data for all 93 targets**. This is a
cross-cohort prediction comparison, not an experiment predicting an unmeasured
AtPoly trait. The saved LD run has 112 source accessions and 64,611 prediction
markers. Its transfer accuracy was weak; score associations cannot rescue or
independently validate those predictions.

From the repository root in R:

```r
source("examples/arabidopsis_phosphorus_gwas.R")
phosphorus_gwas$summary
phosphorus_gwas$paired_summary
phosphorus_annotation
```

The example pins the completed LD run
`atpoly-p31-genomewide-ld-external-models-154981da86d19`; it never retrains models
or uses the GWAS-selected prediction arm. Set `ATPOLY_P31_SELECTION_DIR` to
relocate the parent selection directory.

It performs separate predicted-score scans for the nine requested models,
then a measured-P31 versus rrBLUP-score comparison on the same 93 targets.
Target MAF ≥0.01 and nonzero-variance QC can reduce the 64,611-marker input panel.
The scans use shared target kinship and three genotype PCs, outcome-specific
rrBLUP P3D null fits and blockwise GLS tests. Score outputs retain per-model
Bonferroni/BH and Bonferroni across nine models × retained markers. The paired
measured/predicted comparison uses within-scan Bonferroni/BH.

LASSO and elastic net have exactly constant saved predictions. Their score scans
are reported as `not_testable`, with missing hit counts and an explanatory
message; no associations are invented. They remain in the nine-model correction
denominator. The source-mean baseline is not requested. Other scan failures
remain explicit. Saved rrBLUP scores vary only slightly (SD approximately 0.0129
in original concentration units); significance of that score is not evidence
of useful prediction magnitudes.

The Python annotation step uses the same TAIR10.62 GFF3, ±10 kb gene-body window
and positional rules as the leaf-trait analyses. Predicted-score strict and
broader annotations remain separate. `measured_target_significant_snps.csv`
and `measured_target_snp_genes.csv` contain the observed-P31 results. Empty hit
sets are retained as empty tables. Known biological roles require a later
literature review of the actual candidates.

Only existing R packages `rrBLUP`, `data.table`, `jsonlite` and Python 3 are
needed. No TensorFlow, PLINK or GEMMA execution is required for this stage.
If packages are missing:

```r
install.packages(c("rrBLUP", "data.table", "jsonlite"))
```

Outputs go to a new `phosphorus-predicted-score-gwas-*` directory inside the
saved LD model run, with `paired_measured_targets/` and `gene_annotation/`
subdirectories. If annotation alone fails, rerun
`annotate_phosphorus_hits(phosphorus_gwas$output_dir)` without repeating GWAS.
The wrapper records prediction variation, design, input checksums and session
information. Original physical concentration units remain unverified.

Preparation checks verified source/target IDs, all nine saved prediction vectors,
measured-label alignment and constant scores. Synthetic mocked-statistic checks
cover constant-model reporting, the unchanged correction denominator, measured
versus predicted separation, wrong-panel rejection and outcome mismatch rejection.
Tiny-GFF annotation checks cover strict, broader-only and empty hit sets.
No real project GWAS or model fitting was run during preparation.

### Recover the interrupted rrBLUP scan

The first target run saved six successful model-score scans and the measured-P31
scan, but rrBLUP failed with `Degenerate phenotype residual variance`; LASSO and
elastic net were constant. rrBLUP's predicted P31 SD was approximately 0.0129.
The numerical cause has not been resolved, so its association results remain
failed rather than being reported as no associations.

Recover those saved outputs and annotate completed scans without rerunning GWAS:

```r
source("examples/arabidopsis_phosphorus_gwas_recover.R")
phosphorus_gwas$summary
phosphorus_gwas$paired_summary
phosphorus_annotation
```

This recovery example pins the interrupted run `phosphorus-predicted-score-gwas-1549867b6bfec`.
It writes explicit paired-scan statuses, an incomplete comparison summary and the
results object. The failed predicted-scan hit count and overlap are **NA**, not
zero. All nine requested models remain in the score correction denominator.
The main runner now preserves partial paired results if an outcome fails, allowing
annotation of completed score scans and measured-target hits to continue.

## Reproduce the phosphorus prediction comparison

Run from the repository root. The existing `predictotype` Python/NumPy, PLINK 1.9,
and R rrBLUP/data.table installations are sufficient for selection. The nine-model
stage uses the same glmnet, ranger, xgboost, e1071, keras3, reticulate and jsonlite
packages as your completed FT10 comparison. No new environment is needed.

First prepare or verify the frozen cohort (small metadata only):

```bash
conda activate predictotype
python scripts/arabidopsis_phosphorus.py prepare
python scripts/arabidopsis_phosphorus.py check-tools
```

Then run fresh phosphorus selection:

```bash
python scripts/arabidopsis_phosphorus.py select
```

This creates `1001_Genomes_Data/atpoly-p31-ld-gwas-comparison/`. It re-reads the
existing imputed VCFs to define the genotype-quality pool (anchors plus DR2 >=0.8),
then performs source-only MAF >=0.01/missingness <=0.05 QC. Estimated DR2 remains
from the original 194-target imputation; it is not recomputed on the 93-target subset.

The two arms are PLINK LD pruning (`50kb`, step 1, r2=0.2) and rrBLUP-backed
P3D mixed-model GWAS with source kinship and three source PCs (`p < 0.05`).
GWAS scans the entire source-QC pool, not just LD-pruned sites. There is no SNP cap.
Counts are unknown until this run finishes; see `selection_summary.json` for the
retained counts and a single-matrix memory lower bound. If no GWAS SNP passes,
that arm is marked unavailable rather than changing its threshold.

Completed selection stages can be reused by repeating the exact command with
unchanged inputs, code and settings. The R scan restarts if interrupted within
that stage. Monitor its log in another Terminal:

```bash
tail -f "$HOME/Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-p31-ld-gwas-comparison/gwas.console.log"
```

After selection succeeds, export both complete SNP sets for the 93 targets:

```bash
python scripts/arabidopsis_phosphorus.py export
```

In a fresh R session, fit and evaluate all nine models:

```r
source("scripts/use_conda_backend.R")
source("examples/arabidopsis_phosphorus_models.R")
phosphorus_models$summary
phosphorus_models$output_dir
```

Runs rrBLUP, LASSO, elastic net, random forest, XGBoost, SVM, DNN, CNN and RNN
on each available selection arm, plus a source-mean baseline. The 112/93 split is
fixed across all models and both arms. This is a single external comparison,
not five resampled splits. Model controls remain those of the previous external
comparison, including neural maximum 100 epochs, patience 15, batch size 32 and
learning rate 0.001. Early stopping reserves 20% of the source cohort (the reported
112 is the outer source size, not the number used for neural gradient updates).
Source-only mean imputation/scaling is fitted. No target outcomes are used for
training, tuning, selection or calibration. LASSO/elastic-net internal CV follows
source-wide GWAS selection and is not reported as unbiased nested validation.

Each model writes metrics and per-target predictions. Combined CSVs and RDS
results are saved under `model-comparison-*`; full run directories are recorded in
`comparison.rds`. No phosphorus results are written into the old FT10 directories.

For custom locations, use `--audit-dir`, `--genomewide`, and `--selection-dir` on
the Python entry point. Set `ATPOLY_P31_SELECTION_DIR` in R to the same selection
output. Executable overrides are `--plink` and `--rscript`. `--block-size` changes
GWAS memory use, not marker selection. Start a new output directory for changed
controls or cohort definitions.

## Validation

Synthetic tests check target subsetting, frozen source/target outcome checksums,
source/test disjointness, original BED calls for former FT10 test samples, sample
and marker order, and the P31 outcome column. Existing FT10 selection/export and
input checks pass. A tiny synthetic P31 scan agrees with rrBLUP GWAS p-values.
R entry points were loaded in definition-only mode without training. Only the
small real-data cohort preparation and executable-discovery steps were run;
no project-data GWAS, PLINK analysis, dosage export or prediction model was run.

```bash
python tests/check_phosphorus_workflow.py
python tests/check_ld_gwas_selection.py
python tests/check_atpoly_external_inputs.py
Rscript --vanilla tests/check_rrblup_gwas_blocks.R
```
