# Sorghum lipid sums, ratios and geographic differentiation

We estimated additive SNP effects from SAP lipid phenotypes and combined them
with allele frequencies in Lasky sorghum landraces. The source sums are
**log10(sum of matched lipid-species SpATS-fitted intensities + 1)**, not a
separate genotype-BLUP table. CTL and LIN are modeled separately; these labels
identify the source trials, not treatments applied to the landraces. Ratios
use log10 intensity balances with the pseudocount removed before division.

The ordinary Berg–Coop Qx framework asks whether genetic scores differ among
geographic groups more than expected under drift and shared ancestry. Climate
association tests separately ask whether those scores align unusually strongly
with collection-site temperature or moisture. Qx itself does not identify a
climatic driver, a gene, or which population has the highest score.

We retained scores for 1,435 landraces and analyzed 1,271 accessions in 18
country strata with equal-site weighting. Of 44 planned outcomes, 43 were
eligible: CTL DGDG/MGDG had only three qualifying source loci, below the fixed
minimum of five. With 9,999 MAF-matched SNP resamples and BH correction across
264 planned tests, **55 tests pass FDR < 0.05: 20 lipid-sum Qx tests, five
ratio Qx tests and 30 climate associations**. A further **19 tests have
empirical P < 0.05 but do not pass FDR**. These are test counts, not independent
traits or biological replications.

## Lipid-sum Qx differentiation: FDR < 0.05

| Source trial | Lipid outcome | Qx | Empirical P | FDR q |
|---|---|---:|---:|---:|
| CTL | Cer | 37.31 | 0.0053 | 0.02744 |
| CTL | FA | 96.32 | 0.0001 | 0.00078 |
| CTL | LPC | 52.30 | 0.0002 | 0.00135 |
| CTL | LPE | 42.60 | 0.0014 | 0.00803 |
| CTL | MG | 64.51 | 0.0001 | 0.00078 |
| CTL | PA | 64.08 | 0.0001 | 0.00078 |
| CTL | PC | 49.20 | 0.0001 | 0.00078 |
| CTL | PG | 35.97 | 0.0081 | 0.03960 |
| CTL | PS | 76.38 | 0.0001 | 0.00078 |
| CTL | SQDG | 52.50 | 0.0001 | 0.00078 |
| CTL | TG | 97.06 | 0.0001 | 0.00078 |
| LIN | AEG | 460.30 | 0.0001 | 0.00078 |
| LIN | Cer | 127.45 | 0.0001 | 0.00078 |
| LIN | DGDG | 105.35 | 0.0001 | 0.00078 |
| LIN | LPC | 480.17 | 0.0001 | 0.00078 |
| LIN | LPE | 34.31 | 0.0099 | 0.04752 |
| LIN | MG | 47.47 | 0.0003 | 0.00193 |
| LIN | PC | 182.42 | 0.0001 | 0.00078 |
| LIN | PG | 152.32 | 0.0001 | 0.00078 |
| LIN | PS | 67.83 | 0.0001 | 0.00078 |

## Lipid-ratio Qx differentiation: FDR < 0.05

| Source trial | Lipid outcome | Qx | Empirical P | FDR q |
|---|---|---:|---:|---:|
| CTL | LPC/PC | 65.91 | 0.0001 | 0.00078 |
| CTL | PA/PC | 45.88 | 0.0007 | 0.00430 |
| CTL | DG/PC | 42.69 | 0.0008 | 0.00480 |
| LIN | LPC/PC | 36.99 | 0.0046 | 0.02478 |
| LIN | PA/PC | 40.76 | 0.0019 | 0.01067 |

## Climate associations: FDR < 0.05

| Source trial | Lipid outcome | Test / climate variable | Ordinary GLS r | Empirical P | FDR q |
|---|---|---|---:|---:|---:|
| CTL | FA | Annual mean temperature | -0.360 | 0.0007 | 0.00430 |
| CTL | FA | Aridity index (P/ET0) | +0.426 | 0.0001 | 0.00078 |
| CTL | FA | Driest-quarter precipitation | +0.489 | 0.0001 | 0.00078 |
| CTL | FA | Annual precipitation | +0.408 | 0.0001 | 0.00078 |
| CTL | LPC | Driest-quarter precipitation | -0.383 | 0.0052 | 0.02744 |
| CTL | TG | Annual mean temperature | +0.509 | 0.0001 | 0.00078 |
| CTL | TG | Driest-quarter precipitation | -0.452 | 0.0001 | 0.00078 |
| LIN | AEG | Annual mean temperature | -0.293 | 0.0001 | 0.00078 |
| LIN | AEG | Aridity index (P/ET0) | +0.322 | 0.0001 | 0.00078 |
| LIN | AEG | Driest-quarter precipitation | +0.406 | 0.0001 | 0.00078 |
| LIN | AEG | Annual precipitation | +0.299 | 0.0001 | 0.00078 |
| LIN | Cer | Aridity index (P/ET0) | +0.246 | 0.0081 | 0.03960 |
| LIN | Cer | Driest-quarter precipitation | +0.369 | 0.0001 | 0.00078 |
| LIN | Cer | Annual precipitation | +0.279 | 0.0028 | 0.01540 |
| LIN | DGDG | Annual mean temperature | -0.362 | 0.0002 | 0.00135 |
| LIN | DGDG | Aridity index (P/ET0) | +0.387 | 0.0001 | 0.00078 |
| LIN | DGDG | Driest-quarter precipitation | +0.366 | 0.0003 | 0.00193 |
| LIN | DGDG | Annual precipitation | +0.372 | 0.0001 | 0.00078 |
| LIN | LPC | Annual mean temperature | -0.285 | 0.0001 | 0.00078 |
| LIN | LPC | Aridity index (P/ET0) | +0.329 | 0.0001 | 0.00078 |
| LIN | LPC | Driest-quarter precipitation | +0.356 | 0.0001 | 0.00078 |
| LIN | LPC | Annual precipitation | +0.301 | 0.0001 | 0.00078 |
| LIN | PC | Annual mean temperature | -0.319 | 0.0002 | 0.00135 |
| LIN | PC | Aridity index (P/ET0) | +0.254 | 0.0009 | 0.00528 |
| LIN | PC | Driest-quarter precipitation | +0.427 | 0.0001 | 0.00078 |
| LIN | PC | Annual precipitation | +0.206 | 0.0064 | 0.03249 |
| LIN | PG | Annual mean temperature | -0.348 | 0.0002 | 0.00135 |
| LIN | PG | Aridity index (P/ET0) | +0.342 | 0.0001 | 0.00078 |
| LIN | PG | Driest-quarter precipitation | +0.395 | 0.0001 | 0.00078 |
| LIN | PG | Annual precipitation | +0.318 | 0.0002 | 0.00135 |

## Nominal-only tests: empirical P < 0.05, FDR q ≥ 0.05

| Source trial | Lipid outcome | Test / climate variable | Ordinary GLS r | Empirical P | FDR q |
|---|---|---|---:|---:|---:|
| CTL | DG | Qx differentiation | — | 0.0169 | 0.07562 |
| CTL | DG | Coldest-month minimum temperature | -0.350 | 0.0472 | 0.16839 |
| CTL | LPE | Annual mean temperature | +0.337 | 0.0230 | 0.09063 |
| CTL | MG | Aridity index (P/ET0) | +0.264 | 0.0320 | 0.11899 |
| CTL | MG | Annual precipitation | +0.257 | 0.0374 | 0.13525 |
| CTL | PE | Driest-quarter precipitation | +0.447 | 0.0305 | 0.11654 |
| CTL | TG | Coldest-month minimum temperature | +0.268 | 0.0179 | 0.07747 |
| CTL | TG | Aridity index (P/ET0) | -0.270 | 0.0229 | 0.09063 |
| LIN | LPC | Coldest-month minimum temperature | +0.115 | 0.0333 | 0.12210 |
| LIN | LPE | Driest-quarter precipitation | +0.384 | 0.0200 | 0.08250 |
| LIN | PE | Qx differentiation | — | 0.0173 | 0.07612 |
| LIN | PE | Aridity index (P/ET0) | -0.406 | 0.0194 | 0.08250 |
| LIN | PE | Annual precipitation | -0.426 | 0.0149 | 0.06782 |
| CTL | LPC/PC | Driest-quarter precipitation | -0.304 | 0.0131 | 0.06176 |
| CTL | PC/PE | Qx differentiation | — | 0.0200 | 0.08250 |
| LIN | DGDG/MGDG | Qx differentiation | — | 0.0309 | 0.11654 |
| LIN | DGDG/MGDG | Annual mean temperature | +0.419 | 0.0204 | 0.08286 |
| LIN | LPC/PC | Aridity index (P/ET0) | +0.415 | 0.0142 | 0.06577 |
| LIN | LPC/PC | Annual precipitation | +0.370 | 0.0302 | 0.11654 |

## Biological context: LPC/PC and HPC1

The LPC/PC result is biologically interesting in light of **Barnes et al.
(2022), including Rellán-Álvarez**, who identified maize **HPC1**, a
phospholipase A1, through linkage mapping and genome scans. That study linked
PC/LPC variation to highland adaptation and supported HPC1's metabolic role
with genome editing. [HPC1 paper](https://doi.org/10.1073/pnas.2100036119).

Our LPC/PC trait measures the reciprocal balance of PC/LPC. On a log scale,
`log10(LPC/PC) = -log10(PC/LPC)`, so reversing the ratio changes its sign but
not a Qx test based on squared differentiation when effects are correspondingly
negated. We therefore retain one ratio orientation rather than duplicate tests.
The two CTL/LIN LPC/PC results nominate this **lipid balance** for follow-up;
they do **not identify HPC1 or a sorghum HPC1 ortholog**, measure enzyme activity,
or demonstrate the maize mechanism in sorghum. CTL and LIN also share many
accessions, so these are not independent population replications.

PA/PC and DG/PC concern phospholipid/precursor balance and are reasonable
remodeling hypotheses, but their ratios cannot distinguish competing synthesis,
hydrolysis and turnover pathways. None of the ratio–climate tests passes FDR.
Thus the ratio findings concern geographic genetic differentiation, not proven
temperature- or moisture-driven changes in those balances.

## Interpreting the climate associations

**Reading r:** ordinary GLS r is a covariance-adjusted association between
climate and lipid-score contrasts across geographic groups. Positive means
higher environmental values align with higher scores; negative means they
align with lower scores. It is not prediction accuracy against measured
Lasky lipids or an effect in concentration units. Smaller aridity index means
drier climate; a higher coldest-month minimum temperature means milder cold
months. No coldest-month temperature association passes FDR in this run.

For example, CTL TG scores align positively with annual temperature
(r = +0.509) and negatively with driest-quarter rainfall (r = −0.452).
Several LIN lipid scores align positively with moisture and negatively with
annual temperature. These are directions of genetic-score associations,
not causal responses to changing temperature or rainfall. Aridity and annual
rainfall are strongly correlated, so their tests are not independent evidence.
The FA sum contains the shared measured FA(22:1) species, not total fatty acids.

## Evidence, corrections and limitations

**What the P and q values mean:** empirical P compares a statistic with matched
random SNP sets. The smallest possible value here is 0.0001; it is a simulation
resolution limit, not P = 0. FDR q additionally accounts for the 264 planned
tests, including skipped tests. The separate nominal-only table deliberately
excludes all FDR-significant rows. Berg and Coop reported unadjusted empirical
P values in their exploratory application, while explicitly noting that larger
screens may need multiplicity correction. We report both.
[Original Qx paper](https://doi.org/10.1371/journal.pgen.1004412).

This uses the ordinary Qx statistic, but is a **MAF-matched sorghum adaptation**,
not an exact replication of every matching factor in the original human study.
Imputation-status and background-selection B-value matching were unavailable;
source score loci use exploratory p<0.005 associations. Country strata,
imputation ascertainment, population structure and weak source predictability
remain limitations. CTL/LIN comparisons confound year, management, planting
date and sampling age. No measured Lasky lipids were used.

The earlier source-conditioned, end-to-end simulation analysis found no
FDR-significant primary tests. Both source conditioning and the neutral
comparison differ between analyses; the new findings are therefore
**sensitive to the method and null assumptions**, not confirmed adaptation.
The earlier summary has been replaced in the README, while its numerical
records remain available as an archived sensitivity analysis.

## Tables, methods and verification

- [All evaluated tests](all_tests.csv)
- [FDR-significant Qx tests](fdr05_qx.csv) and [climate tests](fdr05_climate.csv)
- [Nominal-only tests](nominal_only_tests.csv)
- [All nominal tests, including FDR-significant rows](nominal_tests.csv)
- [Verification](verification.json) and [HPC completion](complete.json)
- [Methods and phenotype provenance](../../../SORGHUM_LIPID_ORIGINAL_QX.md)
- [Archived source-conditioned sensitivity analysis](../../sorghum_lipid_moisture_ratios/review/README.md)

All 44 outcome checkpoints completed. Independent review checked 129 outcome
file hashes, empirical P values against stored null statistics and BH correction.
It did not independently rebuild the statistics from individual genotypes.
Private genotype, phenotype and location records remain outside this archive.
