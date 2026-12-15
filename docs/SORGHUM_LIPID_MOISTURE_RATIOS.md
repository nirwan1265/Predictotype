# Sorghum lipid sums and selected ratios: moisture and temperature extension

Status: completed and independently verified. All 44 outcomes and the combined
report finished successfully. No moisture or ratio result survives 5% FDR:
minimum comprehensive q = 0.660; minimum secondary moisture-only q = 0.616.
[Verified results and complete aggregate tables](results/sorghum_lipid_moisture_ratios/review/README.md).
The completed original temperature pilot remains unchanged. Ensembles and
multispecies prediction remain paused.

## Declared outcomes and exposures

The extension retains all 17 matched-species lipid sums in CTL and LIN and adds
five ratios in each trial: **44 outcomes** in total. Ratios are calculated from
measured SAP intensities and fitted as their own phenotypes. They are not
constructed by dividing predicted target scores.

| Ratio, one direction only | Biological motivation |
|---|---|
| DGDG/MGDG | Galactolipid balance and membrane remodeling under water deficit |
| LPC/PC | Lysophospholipid/parent-phospholipid balance, consistent with deacylation and reacylation |
| PA/PC | Phospholipid remodeling and PA signaling; PC hydrolysis is one possible contributor |
| DG/PC | Diacylglycerol/phospholipid balance; phospholipid hydrolysis is one possible contributor |
| PC/PE | Membrane phospholipid headgroup balance; not evidence for a direct PC-to-PE conversion |

The hypotheses concern abundance balance, not measured reaction rates. A ratio
cannot identify the responsible enzyme or distinguish every biosynthetic and
degradative route. Reverse ratios are not duplicated because they negate the
same log-ratio trait.

If the source columns are `z = log10(class intensity + 1)`, the modeled ratio is

`log10((10^z_numerator - 1)/(10^z_denominator - 1))`.

The stable implementation removes each pseudocount before taking the ratio;
it does not simply subtract the supplied log columns. Zero/nonpositive
back-transformed components are rejected. These are intensity ratios across
the measured molecular species, not calibrated molar ratios. CTL and LIN use
the same matched species definitions as the earlier sums and remain separate
because year, management, planting date and sampling age are confounded.

The three newly declared moisture exposures are:

1. **Aridity index**, the primary moisture exposure: precipitation/reference
   evapotranspiration, dimensionless; smaller values indicate drier climate.
2. **BIO17**, precipitation of the driest quarter, in mm.
3. **BIO12**, annual precipitation, in mm.

BIO01 and BIO06 from the completed temperature pilot remain in the expanded
report. They are not replaced or dropped after their null results.

## Completed exposure audit

All 1,435 original target IDs match the Landadapt aridity and WorldClim tables
exactly, without fuzzy matching. Coordinates match the previous audit for all
IDs and all five climate variables are finite. The aridity table has already
applied `raw/10000`; that equality was checked and is not applied a second
time. No zero aridity/nodata value enters the analysis; zero dry-quarter
precipitation remains a legitimate observation.

| Exposure | Target-accession range |
|---|---:|
| Aridity index | 0.0026–2.2247 |
| BIO17 | 0–282 mm |
| BIO12 | 11–3,326 mm |

Individual-target exposure correlation is approximately **0.954 between
aridity and annual precipitation**, and 0.598 between aridity and BIO17.
These are metadata summaries, not independent environmental replications
or lipid associations. The tests remain univariate source-conditioned GLS
tests and do not isolate independent causal effects of these correlated
climatic variables.

Inputs are Landadapt `data/Aridity/sorghum_aridity_values.csv` and
`data/WorldClim/worldclim_sorghum_BIO_PCA.csv`, joined to the exact-ID location
table already used. No monthly-raster download or new extraction is required.
Different raster resolutions do not resolve uncertainty in collection-site
coordinates or planting-season exposure.

Private matched data and source hashes:
`sorghum-lipids-work/moisture-ratio-inputs-v1`. Aggregate audit and exposure
correlations are archived in `docs/results/sorghum_lipid_moisture_ratios`.

## Reuse and calibration

Private HPC root:
`/share/maize/ntanduk/imputation/Predictotype-sorghum-lipids-v1/lipid-moisture-ratios-v1`.

The extension reuses the completed `lipid-adaptation-v1` genotype panel,
source/discovery marker split, source kinship and three source PCs, target
geographic groups, equal-site weights, source-conditioning covariance and
allele orientations. Large genotype/cache files are linked rather than copied.
Their hashes and file stamps are checked; the original run is not modified.
The represented target cohort remains 1,271 accessions in 18 country strata,
with additive scores retained for all 1,435 targets.

Original sum task IDs 1–34 and their random seeds are preserved. Ratio tasks
35–44 are appended. The original source phenotype values and first two
environment contrasts must be unchanged. The final report compares all
original sum statistics and empirical P values with the completed pilot and
stops if they differ beyond numerical tolerance.

The original outputs did not preserve per-simulation score-contrast vectors,
so sums need their neutral draws regenerated to evaluate new exposures.
This repeats the same source additive-score/null calculation, **not** all
nine prediction algorithms or genotype imputation. New outputs save binary
observed/calibration/validation score contrasts and variance factors so that
later exposure analyses can reuse those draws without rerunning effect
estimation. Slopes are labeled per degree C, per aridity-index unit or per mm
as appropriate; rainfall slopes are never mislabeled per degree C.

Each outcome uses the previously declared p<0.005 source-effect threshold,
minimum five score loci, 999 neutral calibration draws, 200 separate validation
draws and 999 matched-locus diagnostic resamples. REML/source association,
effect estimation and locus selection are repeated in each neutral draw.
Unavailable exact matched-locus bins are recorded as unavailable; no wider
bins or replacement sampling are used. Primary statistics and null-calibration
flags remain available independently of that secondary diagnostic.

## Multiplicity and interpretation

The comprehensive primary family has **44 x 6 = 264 planned tests**:
source-conditioned Qx extension plus the five climate exposures. This includes
the previously inspected temperature hypotheses. Report BH FDR and Bonferroni
using that denominator, with skipped outcomes still counted.

Also report a clearly labeled **moisture-only family of 44 x 3 = 132 tests**.
It is secondary; do not choose the family producing the smallest adjusted
P value. Ordinary Qx and matched-locus resampling remain diagnostics, not
alternative paths to a significant result. The original temperature report
keeps its original 102-test correction and is preserved separately.

The pilot empirical P resolution is 0.001. It cannot resolve the comprehensive
Bonferroni threshold 0.05/264; do not invent greater precision. Every finding
also requires an adequate null-calibration check. Geography/ancestry, sparse
scores, imputation uncertainty, weak source predictability and the fitted
additive null remain limitations. Testing moisture after null temperature
results is explicitly an exploratory extension, not an independent
confirmation. No outcome establishes lipid-mediated drought tolerance by
itself.

## Scripts and submission

| Stage | Slurm job |
|---|---:|
| Synthetic algebra, ratio, cache and final-checkpoint checks | 2814203 |
| Verify/link frozen inputs and build measured-ratio phenotypes | 2814204 |
| 44 outcome tasks, maximum 44 simultaneous | 2814205 |
| Combined report and original-sum compatibility verification | 2814206 |

Each stage completed with exit 0:0. The final `complete.json` records all
44 outcomes, 34 original sums verified, 258 eligible primary tests and 257
passing calibration. Direct files and aggregate output hashes were checked.
Independent local review verified 616 output files and recomputed statistics,
empirical P values and both FDR families. Submission settings remain in
`docs/results/sorghum_lipid_moisture_ratios/lipid_moisture_ratios_jobs.json`.

- `scripts/sorghum_lipid_moisture_ratios.py`: exposure audit, immutable-input
  freeze, direct measured-ratio construction and expanded report.
- `scripts/sorghum_lipid_adaptation.R`: generalized environmental contrasts,
  additive effects and neutral simulation, with reusable contrast exports.
- `scripts/slurm/sorghum_lipid_moisture_ratios.sbatch` and
  `scripts/slurm/submit_sorghum_lipid_moisture_ratios.py`: synthetic checks,
  freeze, 44 outcome tasks (maximum 44 concurrent), then verified report.
- `scripts/review_sorghum_lipid_adaptation.py`: supports both the original
  temperature study and the expanded variable/test family.

Local tests passed for exact pseudocount removal, ratio-scale invariance,
invalid-denominator rejection, unique ratio orientations, cache linking,
preservation of source sums and temperature calculations, five-exposure
ratio integration, units and contrast-draw export/checksums. The generalized
reviewer also reproduces the completed original 34-outcome result unchanged.
The final-checkpoint test deliberately changes an old result and verifies
that compatibility failure cannot leave a successful extension completion
marker. It does not fit additional real models.

Four CPUs/32 GB are requested per outcome, with 8 GB for test/freeze/report
stages. Resource use is measured with `/usr/bin/time -v`. No GPU is required.

## References

- [Multiomic analyses of two sorghum cultivars reveals the change of membrane lipids in their responses to water deficit](https://doi.org/10.1016/j.plaphy.2022.02.015).
- [Marla et al., chilling transcriptome/lipidome study](https://doi.org/10.3835/plantgenome2017.03.0025).
- [WorldClim bioclimatic variable definitions](https://worldclim.org/data/bioclim.html).
- [Global Aridity Index database v3](https://doi.org/10.1038/s41597-022-01493-1).
- [Original Qx/temperature pilot and its limitations](SORGHUM_LIPID_ADAPTATION_PILOT.md).
