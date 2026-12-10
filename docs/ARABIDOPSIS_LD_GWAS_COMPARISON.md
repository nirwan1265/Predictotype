# LD pruning versus training-only GWAS selection

This is a fixed, two-arm external prediction comparison. It uses the complete
quality-eligible genome-wide pool, with **no automatic SNP cap**. Selection uses
868 source phenotype-training accessions; 194 AtPoly accessions are the external
phenotype test set. Existing regional/genome-wide imputation outputs are reused.
No analysis is run by sourcing documentation or installing packages.

## Install R dependencies

The GWAS backend is now R **rrBLUP**, replacing the GEMMA executable that crashed
with SIGILL on this Mac. PLINK 1.9 remains responsible for source QC, LD pruning
and PCs. Python orchestrates the stages; R estimates the mixed model and tests
markers. No GEMMA installation or separate `predictotype-gwas` environment is needed.

From Terminal, in the repository root:

```bash
conda activate predictotype
Rscript --vanilla -e 'install.packages(c("rrBLUP", "data.table"), repos="https://cloud.r-project.org")'
python scripts/arabidopsis_ld_gwas_selection.py --check-tools
```

Skip installation if these R packages are already available. `--check-tools`
only discovers PLINK/Rscript paths; it does not execute programs or check R packages.
The normal selection command checks R package availability **before** reading large
inputs or starting PLINK. Rscript must belong to the R installation where the
packages are installed. Override discovery with `--rscript /absolute/path/to/Rscript`
or `RSCRIPT_BIN`; override PLINK with `--plink` or `PLINK_BIN`.

On this Mac, PLINK is at
`/Users/nirwantandukar/Documents/software/plink_mac_20231211/plink` and the existing
Rscript is `/usr/local/bin/Rscript`. The R code uses only rrBLUP and data.table;
TensorFlow/reticulate are not involved in SNP selection.

## 1. Run source QC and selection only

From the repository root in Terminal:

```bash
conda activate predictotype
python scripts/arabidopsis_ld_gwas_selection.py
```

Default output: external `1001_Genomes_Data/atpoly-ld-gwas-rrblup-comparison`.
The script checkpoints completed stages. Repeat the same command after interruption;
completed stages are reused if inputs/settings match. The mixed-model GWAS on
millions of SNPs may take substantially longer than the previous imputation runs.
Console logs, exact argument lists, PLINK logs, R session/package versions and the
null-model variance estimates are saved. This new default directory avoids conflicts
with the earlier GEMMA attempt; it does not overwrite that attempt or rerun imputation.
The R scan reads 2,048 SNPs at a time by default (`--block-size` changes memory use,
not the SNP set). Its genotype memory is bounded by block size; marker metadata and
the source relationship/projection matrices also occupy RAM. It scans every source-QC
marker. Millions of tests may still take considerable time; no runtime is promised.
An interrupted R GWAS stage restarts that stage; completed QC/LD/PCA stages are reused.
Progress is written to `gwas.console.log`, which can be watched in another terminal:

```bash
tail -f "$HOME/Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-ld-gwas-rrblup-comparison/gwas.console.log"
```

Selection pipeline:

1. Stream the existing chromosome VCFs and retain observed anchors plus untyped
   variants with estimated DR2 >=0.8. The original complete VCFs are unchanged.
   This pool uses target genotype information, but not target phenotypes.
2. Keep only source-reference IDs with source FT10 phenotypes (868). No target
   phenotype file is read by the selection script. Supply source FT10 to PLINK FAM;
   preserve source sample order and check phenotype alignment explicitly.
3. Apply source-training MAF >=0.01 and missingness <=0.05. No HWE filtering in this
   inbred panel. PLINK 1.9 uses `--chr-set 5`, `--autosome`, `--allow-no-sex`.
4. **LD arm:** PLINK `--indep-pairwise 50kb 1 0.2`. Its retained markers form the
   full LD-only prediction set. This is stronger redundancy reduction than the
   earlier r2=0.8 report; r2=0.2 is pre-specified here, not chosen from AtPoly results.
5. Compute three PCs on the LD markers with PLINK, using only source training
   accessions. In R, build a centered, VanRaden relationship matrix from the same
   LD markers, using source-mean imputation. This agrees with rrBLUP `A.mat` using
   mean imputation, without constructing the entire genotype matrix in R.
6. **GWAS arm:** `rrBLUP::mixed.solve()` fits the null mixed model once, with that
   kinship and an intercept plus three source PCs. A custom blockwise GLS scan
   computes one-degree-of-freedom F tests with fixed null variance components
   (P3D). This is tested against `rrBLUP::GWAS(P3D=TRUE)` on the same imputed
   synthetic data. Missing calls are imputed from source means before testing;
   this differs from the package GWAS's handling of unfilled missing genotypes.
   Retain strict `p_value < 0.05` across the **entire** source-QC pool. There is
   no extra GWAS-arm LD clumping, SNP cap or count matching. This backend uses
   F-test p-values, not GEMMA's Wald output, so identical selections across
   backends should not be assumed.

This is a nominal predictive filter, not a claim of genome-wide significant
associations. Kinship is genome-wide rather than leave-one-chromosome-out; local
signal absorption can affect p-values. Collinear/unusable markers receive NA p-values;
association-row and valid-p-value counts are reported. A zero-SNP GWAS arm is
reported as unavailable, without falling back to another threshold.

Inspect `selection_summary.json`, `ld.snps`, `gwas.snps`, `gwas.assoc.txt` and logs.
The summary reports a **single-matrix memory lower bound**. Model preprocessing,
R copies and neural weights can require several times more RAM. Review retained
counts before exporting/fitting; neither script silently downsamples large sets.

## 2. Export both selected target panels

```bash
python scripts/export_arabidopsis_ld_gwas_panels.py
```

This exports exactly the selected markers, ordered by chromosome and position,
with matching target dosages and explicit allele labels. It verifies genotype
quality, sample order, complete variant coverage and source file provenance.
Each arm gets its own `ld_panel` or `gwas_panel` directory. Existing completed
exports are reused only when the selection fingerprints match. No GWAS/model is
run at this step. An empty GWAS arm is recorded as unavailable.

## 3. Fit the nine-model comparison

From the repository root, in a fresh R session:

```r
# Only if missing:
# install.packages(c("data.table", "rrBLUP", "glmnet", "ranger", "xgboost",
#                    "e1071", "keras3", "reticulate", "jsonlite"))
source("scripts/use_conda_backend.R")
source("examples/arabidopsis_atpoly_ld_gwas_models.R")
atpoly_ld_gwas$summary
atpoly_ld_gwas$output_dir
```

Runs rrBLUP, LASSO, elastic net, random forest, XGBoost, SVM, DNN, CNN and RNN for
each available selection arm (18 fits if both nonempty), plus a source-mean baseline.
The same 868/194 source/test membership and source labels are verified against
selection metadata before fitting. Existing model settings and seed 123 are reused.
Source-only mean imputation/scaling is fitted; target phenotypes are used only for
scoring. Outputs include correlation, RMSE, MAE, mean bias, failures and per-target
predictions, checkpointed after each fit. Combined results are in a new
`model-comparison-*` directory under the selection directory. Each arm's full
run directory is recorded in `comparison.rds`.

No five random outer splits are used: the external target study is fixed. No
fine-tuning or bias correction uses AtPoly outcomes. Source internal early stopping
still reserves 20% of source samples for neural validation. LASSO/elastic net select
lambda by source-only CV; because the fixed GWAS set was selected on the full source
training data, these internal scores are not unbiased feature-selection validation
and are not reported as such. The external test remains separate.

If LD/p thresholds or selection methods are tuned later, rerun selection inside
source validation folds. Do not select them from AtPoly performance. This current
comparison tests two fixed strategies; different marker counts are part of those
strategies, not a controlled marker-count comparison. Population/phenotype shifts,
previously flagged target accessions and upstream imputation uncertainty remain.

## Checks performed by the assistant

Synthetic checks cover source/target exclusion, strict p-value thresholding,
invalid/duplicate association rows, complete panel export, allele/sample ordering,
empty GWAS selection and stale-export rejection. Tiny synthetic R checks also cover
BED decoding (including heterozygotes, missing calls and padding), kinship agreement
with `rrBLUP::A.mat`, p-value agreement with `rrBLUP::GWAS`, block-size invariance,
unusable markers and an end-to-end 53-marker scan. R/Python syntax was checked.
No project-data GWAS, PLINK analysis, imputation or prediction model was run.

```bash
python tests/check_ld_gwas_selection.py
python tests/check_atpoly_external_inputs.py
Rscript --vanilla tests/check_rrblup_gwas_blocks.R
```

Methods references:
[PLINK LD pruning](https://www.cog-genomics.org/plink/1.9/ld),
[rrBLUP reference manual](https://cran.r-project.org/web/packages/rrBLUP/rrBLUP.pdf).
