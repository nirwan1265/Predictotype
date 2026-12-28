# Ordinary Qx and climate tests using a matched-SNP reference

This separate reanalysis follows the ordinary Berg–Coop Qx statistic and its
matched-SNP empirical-testing framework. It removes source conditioning; it
does not overwrite or retrospectively replace the previous extension results.
It remains an exploratory sorghum adaptation, **not an exact reproduction of
the original human-data SNP ascertainment scheme**.

## Phenotype values used

The source preparation script in SAP-Lipidomics-Database is
`scripts/new_new_script/103_prediction_pheno/P0_make_prediction_pheno.py`.
It exports `log10(SpATS fitted intensity + 1)` for individual species.
Predictotype's `scripts/prepare_sorghum_lipid_sums.py` reconstructs intensities,
restricts each class to species measured in both trials, sums those intensities,
and applies `log10(sum + 1)`. It checks reconstruction against supplied sums.
These are adjusted fitted-intensity phenotypes on a log scale, **not a separate
genotype-BLUP table and not raw unadjusted instrument measurements**. SpATS fitting
and a log transformation are different processing steps, not alternative scales.
CTL and LIN are modeled separately. The five ratio traits use
`log10((10^sum_numerator - 1)/(10^sum_denominator - 1))`.

Qx does not directly take a vector of measured target lipids. It uses the SAP
SNP effect estimates learned from those phenotypes, together with allele
frequencies in the Lasky geographic groups. Previously estimated source
coefficients and exploratory source p<0.005 score-locus selection are reused;
no nine-model prediction or GWAS fitting is repeated.

## Calculations

1. Reuse all 44 declared outcomes and the existing source-LD-pruned genotype
   cache. Retain the same 18 geographic groups and equal-site weights.
2. Estimate source MAF separately in the phenotype-matched CTL/LIN cohorts.
   Harmonize observed effects and all candidate controls to source minor-allele
   dosage. Use 25 MAF bins of width 0.02, as in the paper's MAF matching.
3. Exclude each outcome's score loci from its control pool. Sample the same
   number of controls per bin without replacement within a replicate; assign
   the corresponding observed effects. Use 9,999 independent control sets.
   Report insufficient matching explicitly; do not broaden bins after seeing
   results. The minimum of five observed score loci is retained.
4. Mean-center allele frequencies across the target geographic groups, without
   using the source-panel mean or conditioning on source genotypes. Estimate
   the drift covariance from controls matched to the score's MAF profile,
   integrating over all eligible controls in each occupied bin. This replaces
   an arbitrary finite covariance subsample with its matched-pool average.
5. Compute ordinary Qx as the drift-standardized squared score differentiation.
   Separately compute ordinary covariance-adjusted climate associations for
   BIO01, BIO06, aridity index, BIO17 and BIO12. Their r is **ordinary GLS r**,
   not the previous source-conditioned r; the two must not be mixed in tables.
6. Compare observed statistics with their matched-SNP distributions, using
   `(1 + number of null statistics >= observed)/(9999 + 1)`.
   Export both unadjusted empirical P and BH q over 44 x 6 = 264 planned tests,
   retaining skipped tests in the denominator. P resolution is 0.0001.

The original paper also matched on direct/imputed status and background-selection
B value. Neither annotation is verified for this cache. They are therefore
explicitly absent, not silently treated as equivalent across markers. Country
strata, source-panel structure, imputation ascertainment, use of exploratory
source associations and the missing matching factors limit inference. Strong
results would need sensitivity checks and external validation. The earlier
source-conditioned analysis remains a sensitivity comparison, not discarded
because it failed to give corrected signals.

Berg and Coop reported unadjusted empirical P values in their exploratory
application without a multiple-testing penalty, while explicitly noting that
larger screens may need multiplicity correction. We present both P and FDR q.
[Original paper, Methods and Application to Human Data](https://doi.org/10.1371/journal.pgen.1004412).

## Code and submission

- `scripts/sorghum_lipid_original_qx.py`: freeze, ordinary Qx/GLS, matched null,
  full aggregate results and completion verification.
- `tests/check_sorghum_lipid_original_qx.py`: synthetic algebra, effect-scale
  invariance, matched-null pipeline and allele-complement invariance.
- `scripts/slurm/sorghum_lipid_original_qx.sbatch` and
  `scripts/slurm/submit_sorghum_lipid_original_qx.py`: test, freeze, 44 tasks
  (maximum 10 simultaneous), then report, using successful-job dependencies.

Private HPC output: `lipid-original-qx-v1` under the existing sorghum project.
Two CPUs and 8 GB are requested per task. CPU time and peak RAM are recorded
with `/usr/bin/time -v`. No GPU or new imputation is required.

## Submitted jobs

| Stage | Job |
|---|---:|
| Synthetic tests | 2815237 |
| Freeze immutable run | 2815238 |
| 44-outcome array, maximum 10 concurrent | 2815239 |
| Verified combined report | 2815240 |

All 44 outcome checkpoints and the final report are complete. Independent review
verified saved statistics and both empirical P and FDR values: 25 ordinary Qx
and 30 climate tests pass 5% FDR under this matched-SNP null. These signals are
sensitive to the method and do not constitute confirmed adaptation.
[Full reviewed results and caveats](results/sorghum_lipid_original_qx/review/README.md).
[Job record](results/sorghum_lipid_original_qx/jobs.json).
