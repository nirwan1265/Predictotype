# Topsoil nitrogen and sorghum lipid genetic scores: verified results

**Nine associations pass both 5% FDR corrections: eight lipid sums and CTL
LPC/PC.** Thirteen of 43 eligible outcomes have empirical P < 0.05; four
are nominal-only. CTL DGDG/MGDG remains skipped because it has fewer than
five source score loci. No thresholds, soil depths or transformations were
changed after results were inspected.

The analysis uses 1,121 accessions at 852 sites in 16 geographic groups.
N was missing for 134/1,435 targets; complete-case and fixed group-size/site
thresholds reduced the previous 18-group cohort. Group allele frequencies,
N means and drift covariance were rebuilt using the same complete-case,
equal-site weights. No missing N was filled. No additional score loci became
unusable in the retained groups.

The exposure is SoilGrids modeled total N at 0–5 cm, 1 km resolution, converted
from cg/kg to g/kg. Values range from 0.32 to 5.16 g/kg across finite target
records. It is not measured plant-available nitrogen or source-trial fertilizer
application. Source effects and phenotype definitions are the same as the
ordinary Lasky Qx/climate analysis, not the separate measured-SAP Qpc pilot.

## Associations passing both FDR corrections

| Source trial | Lipid outcome | GLS r | Empirical P | Soil-only FDR q | Expanded FDR q |
|---|---|---:|---:|---:|---:|
| CTL | FA | +0.508 | 0.0001 | 0.00073 | 0.00077 |
| LIN | AEG | +0.508 | 0.0001 | 0.00073 | 0.00077 |
| LIN | DGDG | +0.509 | 0.0001 | 0.00073 | 0.00077 |
| LIN | LPC | +0.492 | 0.0001 | 0.00073 | 0.00077 |
| LIN | PC | +0.507 | 0.0001 | 0.00073 | 0.00077 |
| LIN | PG | +0.515 | 0.0001 | 0.00073 | 0.00077 |
| CTL | TG | -0.326 | 0.0048 | 0.03017 | 0.02640 |
| CTL | LPC/PC | -0.368 | 0.0055 | 0.03025 | 0.02871 |
| LIN | MG | +0.388 | 0.0097 | 0.04742 | 0.04742 |

Positive GLS r means higher total soil N aligns with higher lipid genetic
scores in the drift-covariance-adjusted geographic comparison. Negative r
means higher soil N aligns with lower scores. GLS r ranges from −1 to +1;
it does not quantify lipid concentration per unit N, individual prediction
accuracy, causal nutrient response or adaptive benefit. P = 0.0001 is the
finite lower resolution of 9,999 matched-SNP replicates.

## Nominal-only associations

These have empirical P < 0.05 but do not pass either FDR correction.

| Source trial | Lipid outcome | GLS r | Empirical P | Soil-only FDR q | Expanded FDR q |
|---|---|---:|---:|---:|---:|
| CTL | LPC | -0.368 | 0.0123 | 0.05412 | 0.05828 |
| LIN | LPC/PC | +0.406 | 0.0211 | 0.08213 | 0.08551 |
| CTL | PS | -0.262 | 0.0224 | 0.08213 | 0.08960 |
| LIN | Cer | +0.200 | 0.0316 | 0.10695 | 0.11726 |

## What the directions mean

- **CTL LPC/PC:** r = −0.368, P = 0.0055, expanded q = 0.02871. Groups
  from lower-total-N origins tend to carry higher CTL-derived genetic scores
  for LPC relative to PC. It does not tell whether LPC rises, PC falls, or
  which enzyme acts, and is not evidence that low N directly causes PC hydrolysis.
- **LIN LPC/PC:** r = +0.406, P = 0.0211, expanded q = 0.08551. Its
  opposite direction is nominal-only. We cannot claim one consistent
  nutrient-response direction across CTL and LIN.
- **LIN PC, LPC, PG and DGDG sums:** positive associations indicate that
  higher-total-N origins tend to carry higher source-derived genetic scores
  for these classes. They do not show that LIN plants experienced high N:
  LIN labels the source trial where SNP effects were estimated, not conditions
  experimentally applied to the landraces.
- **CTL TG:** r = −0.326, P = 0.0048, expanded q = 0.02640. Higher
  CTL-derived TG scores align with lower-total-N origins. This is a candidate
  ecological association, not a demonstrated nitrogen-starvation response.
- **FA:** the measured common-species sum contains FA(22:1), not all fatty acids.

## Covariation, null assumptions and correction families

Soil N correlates with aridity index (r = 0.838), dry-quarter rainfall
(r = 0.839) and annual rainfall (r = 0.763) at the retained group level.
The soil-N test accounts for modeled genetic covariance but does not separate
N effects from moisture, temperature, soil carbon or other correlated site
properties. A significant soil-N association is therefore not independent
confirmation of a nitrogen mechanism behind the existing moisture pattern.

The soil-only family contains 44 planned tests, including the skipped outcome.
The expanded family contains the original 264 planned ordinary Qx/climate
tests plus the 44 soil-N tests, for 308. Both corrections retain the same nine
soil-N associations. The original P values and 264-test q values are preserved
in their original reports. Expanded correction values are additional columns,
not retroactive changes to the prior files. The fresh reduced-cohort Qx values
are diagnostic and are not declared as additional soil-N discoveries.

These findings remain conditional on the ordinary MAF-matched SNP null. The
null lacks verified imputation-status and background-selection matching;
source structure, SNP-effect uncertainty, imputation and geographic sampling
can affect scores. The earlier source-conditioned climate analysis and
measured-SAP Qpc did not provide corrected positive findings. Neither is an
equivalent validation on the new soil-N cohort. CTL/LIN differences also
confound year, management, planting date and sampling age. No independent
soil-N causal or adaptation claim is justified by these associations alone.

## Verified files

Review checked 129 outcome-file hashes, all stored observed and 9,999 null
statistics per eligible outcome, empirical P values, both BH families,
matching-pool availability, target membership and equal-site weights. It did
not independently rebuild the score statistics from raw genotypes. No source
model fitting or new imputation was performed during this review.

- [All 43 soil-N results](soil_N_tests.csv)
- [Nine associations passing both FDR corrections](fdr05_soil_N.csv)
- [Four nominal-only associations](nominal_only_soil_N.csv)
- [Expanded ordinary-analysis table](expanded_all_tests.csv)
- [Exposure correlations](exposure_correlations.csv)
- [Group missingness audit](group_audit.csv)
- [Verification](verification.json) and [HPC completion](complete.json)
- [Methods and extraction details](../../../SORGHUM_LIPID_SOIL_N.md)

Individual phenotype, genotype and location records remain private.
