# Verified moisture and lipid-ratio pilot results

**Archived source-conditioned sensitivity analysis.** The current ordinary Qx
results are presented in the [separate results note](../../sorghum_lipid_original_qx/review/README.md).
The values below belong to the earlier method and must not be mixed with the
ordinary-Qx tables.

All 44 outcome tasks and the combined report completed. Direct HPC completion files were checked; 616 output checksums, additive-score identities, site weighting, observed Qx/GLS statistics, empirical P values, calibration flags and both correction families were independently verified locally. All 34 original sum outcomes retained their previous source effects and original test results.

**No result survives 5% FDR correction.** The smallest comprehensive q is 0.660 across 264 planned tests; the smallest secondary moisture-only q is 0.616 across 132 planned tests. Skipped outcomes remain in the planned denominators. Ordinary Qx is diagnostic and is not counted as another primary test.

## Strongest new moisture associations

| SAP source trait | Lasky exposure | Source-conditioned GLS correlation | Empirical P | Comprehensive q | Moisture-only q |
|---|---|---:|---:|---:|---:|
| CTL TG sum | Aridity index | -0.428 | 0.008 | 0.660 | 0.616 |
| CTL TG sum | Driest-quarter precipitation (BIO17) | -0.366 | 0.010 | 0.660 | 0.616 |
| CTL TG sum | Annual precipitation (BIO12) | -0.387 | 0.014 | 0.660 | 0.616 |

Smaller aridity-index values indicate drier origins, so the nominal pattern points toward higher CTL-derived TG additive scores at drier origins. These are genetic scores, not measured landrace lipid concentrations. Aridity and annual precipitation are strongly correlated (approximately 0.954 across target metadata); these tests are not independent replications. They do not establish drought adaptation or causal environmental effects.

## Ratios and calibration

The five prespecified ratios were DGDG/MGDG, LPC/PC, PA/PC, DG/PC and PC/PE, each evaluated separately in CTL and LIN. None of the eligible ratio primary tests has unadjusted P below 0.05. The smallest ratio moisture P is 0.086 for LIN PC/PE versus BIO17; its temperature BIO01 P is 0.055. Neither supports a corrected association.

CTL DGDG/MGDG selected only three source loci, below the fixed minimum of five, so its association tests were skipped. This is an eligibility outcome, not a failed compute job. Consequently, 258 of 264 planned primary tests were evaluated, with 257 passing null calibration. LIN LPE source-conditioned Qx failed calibration: 21/200 validation nulls rejected at nominal 5% (10.5%, above the 10% screening limit). It is ineligible for inference; no threshold was relaxed.

Scores were produced for 1,435 landraces; geographic tests use 1,271 accessions in 18 country strata with equal-site weighting. Each outcome used 999 neutral calibration simulations and 200 separate validation simulations. Ratios were constructed from measured SAP intensities with exact pseudocount removal, not by dividing predicted scores. Ratios are intensity balances, not molar ratios or reaction rates.

This is a source-conditioned Qx **extension pilot**, not a validated Qpc implementation. Country strata, source ascertainment, imputation uncertainty, weak source predictability and the fitted additive null limit interpretation. CTL and LIN also differ in year, management, planting date and sampling age. No measured Lasky lipids or new predicted-score GWAS were used. The result is absence of corrected evidence in this pilot, not evidence that lipid adaptation does not occur.

## Saved outputs

- [Nominal association table and draft message to professor](NOMINAL_ASSOCIATIONS.md)

- [All tests and both correction families](all_tests.csv)
- [Outcome and score summaries](score_summary.csv)
- [Ratio summary](ratio_summary.csv): best moisture test per ratio is descriptive, not a separately corrected discovery family.
- [Nominal primary signals](nominal_primary_signals.csv): unadjusted candidates only.
- [Independent verification](verification.json)
- [Original HPC report](hpc_report/complete.json)
- [Design, methods and scripts](../../../SORGHUM_LIPID_MOISTURE_RATIOS.md)

Individual genotypes, phenotypes, locations and target scores remain in the private run directory.
