# Sorghum lipid genetic scores versus topsoil total nitrogen

This exploratory extension tests one exposure declared before association
analysis: **SoilGrids total nitrogen, 0–5 cm depth, 1 km resolution**.
It uses the existing ordinary matched-SNP score framework for 17 sums and
five selected ratios per CTL/LIN source trial (44 planned outcomes). It does
not use the separate measured-phenotype Qpc inputs or all 136 SoLD ratios.
No new source GWAS, prediction-model training or imputation is performed.

## Extraction and units

Raster:
`~/Documents/Research/data/P_prediction/predictors/nitrogen_0-5cm_mean_1000.tif`.
WGS84 collection points are transformed to the native Homolosine CRS and
sampled at their containing raster cells, once per unique collection coordinate.
There is no interpolation or nearest-valid-cell search. Raster scale/offset
are 1/0 and no embedded units were supplied. The existing Landadapt extraction
script identifies this layer as cg/kg; the SoilGrids documentation confirms
the conversion **raw / 100 = g/kg**. No conversion is applied twice.
[ISRIC units and aggregated-product documentation](https://docs.isric.org/globaldata/soilgrids/SoilGrids_faqs_01.html).

This is modeled **total soil N**, not fertilizer application, available nitrate
or ammonium, or measured SAP trial nutrient exposure. The modern soil map is
an approximate collection-site environmental descriptor, not a reconstruction
of historical nutrient conditions or management. A zero-fertilizer source trial
is not equivalent to zero soil N.

Extraction yielded finite N for **1,301 of 1,435** target accessions; **134**
records are missing. The finite range is **0.32–5.16 g/kg**. Missing values
are excluded, not replaced using lipid scores or other environmental variables.
Nodata masking can be geographically structured and can affect representativeness.

## Complete-case geographic cohort

Of the original 1,271 geographic-analysis accessions, 113 lack N. Applying
the unchanged minimum of 20 finite-N accessions and 10 collection sites per
country then removes Cameroon (18 finite accessions) and Namibia (19).
The soil-N analysis retains **1,121 accessions, 852 sites and 16 groups**.
The original country set, exact IDs and near-match exclusion policy are retained.
Each site gets equal total weight within its group; accessions at that site
share its weight. Group genotype frequencies and group N means use exactly
the same complete-case weights.

Because the cohort changes, the group genetic covariance, contrasts and
matched-SNP statistics are rebuilt. The previous 18-group covariance is not
reused for the 16-group test. Source effects remain unchanged. A source score
locus that becomes monomorphic in the analyzed target groups is excluded from
that outcome's variance calculation and matching; counts are recorded. The
minimum five usable score loci remains unchanged, with insufficient outcomes
reported rather than relaxing eligibility.

## Test and correction families

For each eligible outcome:

1. Estimate a group covariance from MAF-matched background SNPs and calculate
   the ordinary GLS association with total soil N in g/kg.
2. Reuse source score effects and fixed source MAF bins of width 0.02. Generate
   9,999 matched-SNP score replicates under the same control policy.
3. Compare the observed soil-N association statistic with the matched null.
   Report **GLS r**, empirical P, and the two correction families below.

A positive r means higher total soil N aligns with higher lipid genetic scores;
a negative r means higher soil N aligns with lower scores. GLS r is between
−1 and +1; it is not a concentration change per g/kg, prediction accuracy or
causal response to adding nitrogen. The matched empirical P resolution is 0.0001.

- **Soil-N family:** 44 planned tests, including any skipped outcome.
- **Expanded ordinary-analysis family:** the earlier 264 planned Qx/climate
  tests plus 44 soil-N tests = **308**. Previous P values are retained, with
  an additional expanded-family q column; the original reports are untouched.

The fresh reduced-cohort Qx values produced as part of the worker are diagnostic,
not extra declared discoveries in this soil-N extension. This extension is
motivated by earlier inspected results, so it remains exploratory; the expanded
family is not a correction across every historical analysis or method.

The ordinary null still lacks verified imputation-status and background-selection
matching, and source structure can affect estimated scores. The previous
source-conditioned climate analysis and measured-SAP Qpc pilot did not provide
corrected positive findings. They do not directly validate this soil-N test.
A soil-N association alone cannot establish nitrogen-mediated adaptation.

## Covariation with climate

On the 16 N-complete groups using the same site weights, ordinary exposure-only
correlations between soil N and prior environmental variables are:

| Environmental variable | Correlation with total soil N |
|---|---:|
| Annual mean temperature | -0.511 |
| Coldest-month minimum temperature | +0.044 |
| Aridity index | +0.838 |
| Driest-quarter precipitation | +0.839 |
| Annual precipitation | +0.763 |

These are metadata summaries, not lipid associations. The planned soil-N test
is univariate and accounts for genetic covariance, but does not isolate an
independent nitrogen effect from rainfall, temperature, soil carbon or other
covarying site conditions. No additional depths or transformations are selected
after looking at the association results.

## Code and checks

- `scripts/extract_lasky_soil_n.R`: exact-coordinate extraction and units/nodata audit.
- `scripts/sorghum_lipid_soil_n.py`: complete-case groups and weights, frozen
  input manifest, worker and expanded-family report.
- `scripts/sorghum_lipid_original_qx.py`: original worker with optional frozen
  group/exposure input overrides; existing runs retain their own frozen code.
- `tests/check_sorghum_lipid_soil_n.py`: missing-soil exclusion, group thresholds,
  equal-site weighting, new-exposure worker, changed covariance dimensions,
  and correlation/test invariance to unit changes and offsets.
- `tests/check_sorghum_lipid_original_qx.py`: original worker and allele-coding
  invariance checks, retained to detect changes to the default analysis.
- `scripts/slurm/sorghum_lipid_soil_n.sbatch` and
  `scripts/slurm/submit_sorghum_lipid_soil_n.py`: tests, freeze, 44 outcome jobs
  (maximum 10 concurrent), then report. Two CPUs and 8 GB per task; CPU time
  and peak RAM recorded with `/usr/bin/time -v`.

Private inputs and individual site records remain outside public version
control. Aggregate audits and job records are retained locally under
`docs/results/sorghum_lipid_soil_n`.

## Submitted jobs

| Stage | Slurm job |
|---|---:|
| Synthetic checks | 2817020 |
| Input/code freeze | 2817021 |
| 44-outcome array | 2817022 |
| Verified combined report | 2817023 |

All 44 outcome checkpoints and the final report completed. Independent review
verified 43 eligible tests, nine associations passing both FDR corrections and
four additional nominal-only results.
[Full reviewed tables and interpretation](results/sorghum_lipid_soil_n/review/README.md).
Output root: `lipid-soil-n-v1` under the existing sorghum HPC project.
