# Sorghum predicted lipid sums and ratios: GWAS screen

The user requested association scans of all predicted class sums and pairwise
ratios, explicitly excluding reverse duplicates. The submitted design includes
**17 sums + 136 unique ratios = 153 outcomes**, separately for CTL/LIN and nine
prediction models: **2,754 planned scans** on the same 1,435 Lasky landraces.
Completion must be established from output checkpoints, not job submission.

The completed run was verified from all 162 batch checkpoints and the final
report: 2,560 successful scans and 194 constant-score skips, with no missing
batches. The [class-sum and biological-ratio review](../result/sorghum_lipid_gwas/README.md)
includes all 17 sums, 12 pathway-related ratios, original significance thresholds,
constant-component diagnostics and positional candidate gene tables.

## Outcomes and ratio direction

Class sums use the previously completed predictions for the 17 matched class
sums. Their original scale is `z = log10(I + 1)`, where I sums the intensities
of measured lipid species shared between the source trials. These are not
complete chemical-class concentrations; some class sums contain one measured
species. See [the source class membership](SORGHUM_LIPID_TRANSFER.md).

Each unordered pair of class names is represented once, in a fixed lexical
ordering. For example, PC/PE is included and PE/PC is omitted. The GWAS ratio
outcome is the log-ratio of the back-transformed predicted intensities:

```
log10(I_A / I_B) = log10(10^zA - 1) - log10(10^zB - 1)
```

The inverse-pseudocount calculation uses the stable identity
`log10(10^z - 1) = z + log(-expm1(-z*log(10))) / log(10)`.
It is not simply `zA - zB`, which would instead compare `(I_A+1)/(I_B+1)`.
Reverse log-ratios negate the phenotype and marker effects but give identical
MLM association p-values, so they add no scan. All current predicted sums
back-transform positively; the preparation refuses nonfinite/nonpositive ratio
inputs rather than silently clipping them or inventing a pseudocount.

These ratios are derived from back-transformed **point predictions of sums**.
They are not new models trained on observed ratios, unbiased expected ratios,
or measured target lipids. CTL-like versus LIN-like predictions do not establish
causal fertilizer or temperature responses.

## Shared marker design

Use the **union of the two existing source-LD marker panels**, 219,000 candidate
SNPs before target QC. This screen does not scan every one of the 2,462,964
DR2-filtered imputed variants. The union preserves markers used by either source
condition while holding the GWAS design fixed across all sums, ratios and models.
Matching markers must have identical alleles and landrace dosages in both
exports; disagreement is an error, not a silent allele choice.

Recalculate target MAF >=0.01, missingness <=0.05 and nonconstant-marker QC once,
without phenotype values. Use expected ALT dosages, mean-impute missing calls
from the target panel, and retain exact sample IDs/order. Genotypes already
passed the completed imputation's estimated DR2 >=0.8 filter. The final marker
count is written to `design.json` after preparation.

The relationship matrix is a VanRaden matrix from the retained shared dosages.
Fixed effects are an intercept plus the top three kinship PCs. This includes
population-structure and relatedness controls, but it cannot eliminate the
circular dependence of predicted scores on the genotypes used to create them.

## Mixed-model calculation

Use a Gaussian MLM with a kinship random effect. Estimate variance components
by REML once per outcome, then use P3D/GLS marker F tests with
`df = n - rank(fixed covariates) - 1`. The
[rrBLUP documentation](https://search.r-project.org/CRAN/refmans/rrBLUP/help/mixed.solve.html)
describes the corresponding single-component mixed-model spectral method.
The new cached implementation is validated against rrBLUP's REML likelihood
and independent dense GLS on synthetic inputs.

To amortize 2,754 scans, project the genotype matrix once into the eigensystem
of kinship restricted to the orthogonal complement of the fixed covariates.
An outcome-specific scalar REML variance ratio then supplies diagonal weights
for blockwise marker tests. This is computational reuse of the same MLM, not
replacement by uncorrected marker-wise correlation. Batch matrix products scan
17 outcomes together. Each outcome retains its own REML null fit.

Constant or numerically degenerate outcomes, including ratios of constant
predictions, are recorded as skipped. Scores wholly explained by fixed PCs are
also skipped. Remaining scores are standardized for numerical computation;
effects and standard errors are restored to the original outcome scale.
Fixed-covariate-explained markers are untestable and retain missing p-values.
No scans are dropped merely because a model's unmeasured target accuracy is
unknown. There are no measured landrace lipid outcomes in this batch.

## Multiplicity and interpretation

The primary correction is Bonferroni across **all retained markers times all
2,754 requested scans**, retaining skipped scans in the family denominator.
The final denominator is stored in `design.json`. Each scan also saves its own
Bonferroni correction and BH FDR, clearly labelled within-scan exploratory
results. Within-scan FDR is not experiment-wide FDR control across the many
traits, ratios, conditions and models.

These remain exploratory associations of genotype-derived scores. Nominal
mixed-model significance and proximity to a lipid-related gene do not establish
an association with measured lipids, independent validation of transfer, or
superior biological recovery by an algorithm. Prediction and imputation
uncertainty are not propagated into marker standard errors. Independent
measurements/established loci would be needed for stronger biological claims.

## Submitted jobs and outputs

Private run root:
`/share/maize/ntanduk/imputation/Predictotype-sorghum-lipids-v1/lipid-gwas-v1`.

| Stage | Slurm job |
|---|---:|
| Verify predictions and freeze score catalog | 2800061 |
| Ten-chromosome genotype/QC/kinship preparation | 2800062 |
| Shared PCs and residual eigensystem | 2800063 |
| Ten-chromosome projected genotype cache | 2800064 |
| Cache integrity gate | 2800065 |
| 162 batches, at most 50 concurrent | 2800066 |
| Combined status/report | 2800067 |

Each batch contains 17 outcomes. Within `batches/<task>/<outcome>/`, outputs are
`associations.tsv.gz`, `batch_primary_hits.tsv.gz` and
`within_scan_fdr_hits.tsv.gz`. A batch writes `scan_summary.csv`, `details.json`,
an output checksum inventory and `complete.json`. The final report verifies
these inventories and writes `gwas_summary.csv`, `gwas_status.json` and, if
needed, `missing_batches.csv`. Constant scores are distinguished from failed
jobs. Marker QC, the outcome catalog and all score provenance are frozen.
Resource logs use `/usr/bin/time -v`. No gene annotation or figures are included
in this submission.

Code is in `scripts/sorghum_lipid_gwas.py`, `scripts/sorghum_lipid_gwas.R` and
the corresponding Slurm scripts. No new Conda environment is needed. Tests
passed exact inverse-pseudocount ratios, reciprocal uniqueness and p-value
symmetry, target QC, REML/dense-GLS parity, binary genotype rotations, numerical
and PC-explained phenotype skips, compressed table writing and output integrity
inventories. All local fitting used small synthetic data only; real scans run
on HPC. The separate joint flowering experiment is unchanged.
