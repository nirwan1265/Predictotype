# Completed sorghum lipid Qx/temperature pilot

All **34 outcomes** (17 matched lipid sums in CTL and LIN) are complete after
three targeted diagnostic recoveries. Independent verification covered 340
output files and recomputed the score variance factors, Qx quadratic forms,
temperature GLS slopes/correlations, empirical P values, validation-null
rejection rates and planned multiple-testing correction.

**There are no primary findings at BH FDR 0.05.** The minimum adjusted q-value
is 0.306. This is an absence of supported evidence in this pilot, not proof
that sorghum lipids have never been involved in adaptation.

## Data and analysis

- Source cohorts: CTL 389 and LIN 357 SAP accessions.
- Scores: all 1,435 retained Lasky targets. Geographic tests include **1,271**
  targets in **18 country strata**, using equal collection-site weights.
- New near-identical source/target screen: zero additional exclusions.
- Source-LD-pruned panel: 17,758 sites, split into disjoint discovery and
  drift-reference sets. CTL uses 8,927 discovery / 8,831 reference sites; LIN
  uses 8,899 / 8,792 after condition-specific QC.
- Scores contain 7–108 source-associated loci per outcome at the fixed
  p <0.005 threshold. These are effect-score loci, not necessarily individually
  genome-wide significant associations.
- Each outcome has 999 full-pipeline neutral calibration simulations and
  200 separate validation simulations. All 102 planned primary tests were
  computed: source-conditioned Qx extension, BIO01 and BIO06 for 34 outcomes.
- All source-conditioned geographic covariance matrices retained 17 contrasts.
  Conditioning on SAP reduced the contrast covariance trace by approximately
  70% in CTL and 69% in LIN. This reflects substantial covariance shared with
  the source panel; it is not a percentage of phenotype variance explained.

## Nominal primary results

These unadjusted results are recorded for transparency. They are not declared
discoveries or grounds to choose a different correction family.

| Trial / sum | Test | Empirical p | BH q over 102 planned tests |
|---|---|---:|---:|
| CTL TG | Annual mean temperature, BIO01 | 0.003 | 0.306 |
| CTL TG | Source-conditioned Qx extension | 0.013 | 0.469 |
| LIN Cer | Coldest-month minimum temperature, BIO06 | 0.015 | 0.469 |
| LIN PA | Annual mean temperature, BIO01 | 0.022 | 0.469 |
| CTL PS | Source-conditioned Qx extension | 0.023 | 0.469 |
| CTL MG | Annual mean temperature, BIO01 | 0.040 | 0.628 |

The previously prioritized **LIN FA(22:1)** score had no evidence of a signal:
ordinary Qx p=0.934, conditional extension p=0.945, BIO01 p=0.981 and BIO06
p=0.879. Its additive-score temperature correlations were 0.013 and -0.052,
respectively. These are geographic score–temperature associations, not
correlations between predicted and measured landrace lipids.

## Ordinary Qx sensitivity to source conditioning

Ordinary Qx was designated diagnostic before results. Five LIN sums had
nominal ordinary-Qx p<0.05, but all had conditional-extension p>0.05:

| LIN sum | Ordinary Qx p | Source-conditioned extension p |
|---|---:|---:|
| AEG | 0.001 | 0.085 |
| LPC | 0.002 | 0.233 |
| PC | 0.018 | 0.247 |
| PG | 0.034 | 0.335 |
| Cer | 0.049 | 0.091 |

This sensitivity supports caution about shared ancestry/score ascertainment.
It does not by itself identify the causal reason for the unconditioned
signals. Ordinary Qx must not be substituted for the designated primary test
after inspecting these differences.

## Calibration and recovery details

101/102 primary tests passed the declared pilot calibration screen. The LIN
LPE conditional extension rejected 21/200 validation-null draws at nominal
5% (10.5%), exceeding the 10% flag threshold. That test is marked ineligible
for inference. A passing flag elsewhere remains finite, model-specific
calibration rather than a guarantee under every genetic architecture.

The original LIN AEG, LPC and PC tasks stopped in the **matched-locus diagnostic**
because exact chromosome/frequency bins contained too few unselected controls.
No wider bins or replacement sampling were introduced. The recovery records
that diagnostic as unavailable while retaining primary pipeline tests. Original
failed directories are preserved, and the other 31 completed outcomes were
left untouched. Retry source effects selected exactly the same loci; the
largest absolute change in a source beta was 2.54e-9 and in a source p-value
4.17e-8, consistent with small numerical optimization differences.

Synthetic tests now also cover unavailable control bins and R's singleton
sampling edge case. Checks found no singleton-control-pool case among the 31
originally completed real outcomes. The repaired sampling code therefore does
not invalidate those original matched diagnostics. Matched diagnostics remain
secondary and do not determine the primary results above.

Recovery jobs: test 2813228, three-task array 2813229, report 2813230. Frozen
original code remains unchanged; the repair has separate SHA256 provenance.

## Files and interpretation

- [All 136 tests, including ordinary-Qx diagnostics](all_tests.csv).
- [All 34 additive-score summaries](score_summary.csv).
- [Nominal primary results](nominal_primary_signals.csv).
- [Independent verification](verification.json).
- [Original HPC report and its own completion hashes](hpc_report/complete.json); the tables above are independently regenerated review exports.
- [Full methods and limitations](../../../SORGHUM_LIPID_ADAPTATION_PILOT.md).

Individual scores, source associations, score-locus tables and neutral
simulation draws are preserved in the private HPC run and ignored local
`sorghum-lipids-work/adaptation-review-v1` archive. No measured Lasky lipid
values exist in these inputs. Country strata, imputation, sparse scores,
weak within-SAP prediction for many sums and the fitted additive null all
limit inference. Neither these null results nor the nominal associations
establish a causal CTL–LIN management response.

No ensemble, multispecies, new GWAS or additional environment search was
launched during this review. Do not search additional environments or alter
grouping/score thresholds merely to obtain a significant result.
