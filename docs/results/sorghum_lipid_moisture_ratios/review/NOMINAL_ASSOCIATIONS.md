# Exploratory lipid–climate associations for discussion

**Archived source-conditioned sensitivity analysis.** The current ordinary Qx
results are presented in the [separate results note](../../sorghum_lipid_original_qx/review/README.md).
The values below belong to the earlier method and must not be mixed with the
ordinary-Qx tables.

Twelve lipid-score–climate associations had nominal empirical P < 0.05 and passed the null-calibration screen. They involve seven lipid sums across CTL and LIN. **None survives 5% FDR correction** across the 264 planned primary tests; none of the moisture associations survives the secondary 132-test moisture correction either. No eligible ratio primary test had P < 0.05. These are exploratory associations of additive genetic scores with collection-site climate, not measured Lasky lipid concentrations or demonstrated adaptation.

| SAP trial | Lipid sum | Climate variable | Conditional GLS r | Empirical P | Comprehensive FDR q |
|---|---|---|---:|---:|---:|
| CTL | TG | Annual mean temperature | +0.441 | 0.003 | 0.660 |
| CTL | TG | Aridity index (P/ET0) | -0.428 | 0.008 | 0.660 |
| CTL | TG | Driest-quarter precipitation | -0.366 | 0.010 | 0.660 |
| CTL | TG | Annual precipitation | -0.387 | 0.014 | 0.660 |
| LIN | Cer | Coldest-month minimum temperature | -0.497 | 0.015 | 0.660 |
| LIN | PA | Annual mean temperature | +0.539 | 0.022 | 0.759 |
| CTL | PE | Driest-quarter precipitation | +0.540 | 0.030 | 0.829 |
| CTL | PS | Driest-quarter precipitation | +0.331 | 0.032 | 0.829 |
| CTL | MG | Annual mean temperature | -0.387 | 0.040 | 0.829 |
| CTL | MG | Aridity index (P/ET0) | +0.381 | 0.042 | 0.829 |
| LIN | DGDG | Annual precipitation | +0.613 | 0.043 | 0.829 |
| CTL | MG | Annual precipitation | +0.380 | 0.047 | 0.829 |

CTL TG showed the clearest nominal pattern: higher scores with warmer annual temperatures and lower scores with increasing moisture. A smaller aridity index means a drier climate. LIN Cer scores were negatively associated with coldest-month minimum temperature; LIN PA scores were positively associated with annual mean temperature. These patterns are hypotheses for follow-up. Aridity and annual rainfall are strongly correlated, so their TG associations are not independent replications. The displayed r is the source-conditioned GLS association across geographic group contrasts, not raw individual-level correlation or phenotype-prediction accuracy.

## How to read conditional r and the signs

**Conditional r** is a generalized least-squares (GLS) association between climate and the lipid additive score across geographic group contrasts. The score contrasts first subtract the component expected from genetic relationships with the SAP source panel. The GLS calculation then weights the remaining contrasts using their fitted conditional drift covariance. This accounts for modeled shared ancestry; it does not guarantee removal of every population-structure bias. It is not the correlation between predicted and measured lipids, and it is not a raw Pearson correlation across all landrace individuals.

- **Positive (+):** higher values of the environmental variable align with higher lipid genetic scores in the adjusted comparison. For example, CTL TG has r = +0.441 for annual mean temperature: its score tends to be higher toward warmer origins.
- **Negative (−):** higher environmental values align with lower lipid genetic scores. CTL TG has r = −0.428 for aridity index. Because smaller index values indicate drier conditions, this points toward higher TG scores at drier origins.
- For coldest-month minimum temperature, larger values mean **milder cold months**. LIN Cer r = −0.497 therefore points toward higher scores at origins with colder minimum temperatures; it does not measure a chilling response in an experiment.
- The absolute value describes alignment in this adjusted comparison, from zero toward one. It is not an effect size in concentration units, a percentage change, or proof of causation. A negative sign does not mean a bad model, and a positive sign does not mean a beneficial lipid.

For the implementation, `r = (xᵀ W z) / sqrt((xᵀ W x)(zᵀ W z))`, where `x` is the climate-contrast vector, `z` is the source-conditioned lipid-score contrast vector, and `W` is the inverse conditional drift covariance. No held-out Lasky lipid measurements are involved.

**Empirical P** measures how extreme the association statistic is compared with the fitted neutral simulations. **FDR q** additionally accounts for examining many hypotheses. A nominal P below 0.05 is an exploratory flag here; all comprehensive q values exceed 0.05. A visible correlation can therefore coexist with insufficient evidence after correction.

TG = triacylglycerol; MG = monoacylglycerol; Cer = ceramide; PA = phosphatidic acid; PE = phosphatidylethanolamine; PS = phosphatidylserine; DGDG = digalactosyldiacylglycerol. CTL and LIN identify separately modeled SAP trials, not treatments applied to the Lasky accessions.

## Differentiation tests, separate from climate correlations

| SAP trial | Lipid sum | Test | Empirical P | Comprehensive FDR q |
|---|---|---|---:|---:|
| CTL | TG | Source-conditioned Qx extension | 0.013 | 0.660 |
| CTL | PS | Source-conditioned Qx extension | 0.023 | 0.759 |

Qx-type differentiation tests ask whether score differences among geographic groups exceed the fitted drift expectation; they do not themselves identify temperature or moisture as the cause. Our source-conditioned Qx extension is a pilot, not an exact reproduction of Berg and Coop or a validated Qpc implementation.

## Original Qx and reporting unadjusted P values

The original Qx test asks whether among-population differences in a trait's additive genetic scores exceed the expectation from genetic drift and shared ancestry. It does not identify the environmental driver. Berg and Coop obtained empirical significance using matched random SNP sets; environmental correlations were separate tests.

Berg and Coop (2014) explicitly did not impose a multiple-testing penalty in their exploratory application to a relatively small set of traits and environmental variables. They also stated that multiplicity correction or FDR may be needed for larger screens. We therefore report unadjusted empirical P values alongside FDR q values, retaining the distinction between nominal evidence and results surviving correction. [Original paper, Application to Human Data](https://doi.org/10.1371/journal.pgen.1004412).

Our current primary table uses source conditioning and pipeline-simulated neutral P values. Ordinary Qx was also calculated, but matched-SNP reference results are unavailable for some outcomes. These outputs must not be described as a completed exact reproduction of the original method. An original-method analysis should be reported separately, with matching feasibility and ascertainment documented; the declared extension results and correction families remain preserved.

## Scope and reporting

- Additive scores were retained for 1,435 Lasky accessions; geographic tests use 1,271 accessions in 18 country strata with equal-site weighting. Country strata are provisional geographic groups.
- Scores use SAP source associations adjusted for kinship and three PCs. Each outcome has 999 neutral calibration simulations and 200 separate validation simulations. Empirical P values already refer to that neutral comparison; they are not multiple-testing adjusted.
- CTL and LIN differ in year, management, planting date and sampling age, so differences between them cannot be attributed specifically to nutrient treatment.
- Original temperature-only results retain their original 102-test family in the earlier report. The table above consistently uses the expanded 264-test family; families are not selected by their most favorable q value.
- Weak source predictability, population structure, ascertainment and imputation uncertainty limit interpretation. All displayed rows passed the calibration screen, which does not remove these broader limitations.

[Complete verified results](README.md) · [Discussion CSV](nominal_associations_for_professor.csv) · [Full tests](all_tests.csv)

## Draft message to professor

Hi Professor, I completed the sorghum lipid-score adaptation pilot using SAP-derived additive effects in the Lasky landraces, accounting for population covariance and source structure. There are 12 nominal lipid–climate associations (empirical P < 0.05), but none survives FDR correction. The clearest pattern is CTL TG: positive association with annual mean temperature (r = 0.441, P = 0.003) and negative association with aridity index (r = −0.428, P = 0.008). LIN ceramide also has a nominal negative association with coldest-month minimum temperature (r = −0.497, P = 0.015). Two source-conditioned Qx differentiation tests are nominal for CTL TG and PS; no tested lipid ratio has a nominal primary association. I have kept these as exploratory signals rather than evidence of adaptation. Could we discuss whether to prioritize validation of these patterns? The full table, correction values and limitations are available in the repository results note.

[Separate ordinary Qx matched-SNP reanalysis: methods and submitted jobs](../../../SORGHUM_LIPID_ORIGINAL_QX.md).
