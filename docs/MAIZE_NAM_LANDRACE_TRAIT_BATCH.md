# Ames multi-trait prediction in NAM and landraces

Checked December 14, 2026. All 376 Slurm tasks completed successfully, all 306
model fits completed, and all 34 experiments were annotated at both primary
thresholds. GWAS produced 304 valid score scans. The two landrace SACC linear
penalized models returned constant scores and were recorded as untestable.
Completed outputs and compact reports are archived under
`docs/results/maize_new_target_traits`.

Submitted December 13, 2026 at the user's request for all usable requested traits
and additional available phenotypes. The frozen plan contains 17 traits, two
target populations and nine models per trait and population. This is 306 fits
and 306 corresponding predicted-score scans. Phosphorus and DTA were already
completed and are not repeated.

## Frozen source labels

| Trait | Ames training lines | Units |
| --- | ---: | --- |
| Grain yield | 172 | g/plant, grain moisture adjusted to 14% |
| Stover yield | 179 | g dry stover/plant |
| Saccharification efficiency | 178 | nmol glucose/mg material/hour |
| Grain Zn | 1,454 | micrograms/g |
| Grain Fe | 1,453 | micrograms/g |
| Grain Mg | 1,454 | micrograms/g |
| Grain Mn | 1,454 | micrograms/g |
| Grain Ca | 1,454 | micrograms/g |
| Grain K | 1,454 | micrograms/g |
| Grain Cu | 1,454 | micrograms/g |
| Grain B | 1,454 | micrograms/g |
| Grain Mo | 1,454 | micrograms/g |
| Grain Ni | 1,453 | micrograms/g |
| Plant height | 1,942 | cm |
| Ear height | 1,932 | cm |
| Days to silking | 1,908 | days |
| Anthesis-silking interval | 1,908 | days |

Nitrogen is absent from the three checked phenotype resources. No nitrogen
phenotype, protein conversion or proxy was fabricated. Redundant GDD versions
and height ratios were not added as separate experiments.

Grain/stover yield and saccharification labels come from Gesteiro et al. 2023,
Supplementary Table S1. The initial field planting contained 836 Ames lines,
but detailed phenotyping selected an adapted subset. The supplement contains
245 named rows, with 237 grain-yield values, 245 stover values and 244
saccharification values. Exact matches to the current Ames genotype cohort
produce the smaller training cohorts above. These are different counts and
must not be reported interchangeably.

The six PDF table pages were rendered and checked. Extraction used word
coordinates to retain empty cells in their correct columns, including the
missing H41 saccharification cell and missing grain-yield cells. Genotype
names were matched by normalized accession or the previously audited ionome
inbred alias. Ambiguous matches and reused phenotype rows were excluded. No
fuzzy matching or suffix stripping was used. Source matching remains
provisional and does not exclude unknown genetic aliases.

The ten element phenotypes reuse the audited Wu 2021 accession matches.
PH, EH, DTS and ASI use the Peiffer 2014 workbook. ASI is the workbook's trait
estimate and may be negative. It was not recalculated as the difference of
separately estimated DTA and DTS BLUPs. Full input audits, raw public source
files, extracted values and checksums are in
`docs/results/maize_new_target_traits_inputs`.

Sources

- [Yield and biomass study](https://doi.org/10.3390/agronomy13051352)
- [Public supplementary ZIP](https://mdpi-res.com/d_attachment/agronomy/agronomy-13-01352/article_deploy/agronomy-13-01352-s001.zip)
- [Grain element study](https://doi.org/10.1093/g3journal/jkab059)
- [Peiffer phenotype resource](https://doi.org/10.1534/genetics.113.159152)

## Prediction design

NAM retains 3,847 lines after excluding the IBM-labelled sample. Landraces
retain 3,539 targets. Existing imputed target genotypes and the original
85,891 source-LD candidate SNPs are reused. Target compatibility already
requires estimated DR2 >=0.8 and missingness <=0.05. No new imputation runs.
For each phenotype's source subset, markers are rechecked for MAF >=0.01 and
nonzero variance. Prediction marker counts therefore differ among traits.

Each fit uses rrBLUP, LASSO, elastic net, random forest, XGBoost, SVR, DNN, CNN
or RNN through the existing adapters. Neural settings retain the maximum of
100 epochs, patience 15, batch size 32 and learning rate 0.001. Effective model
settings, seed and R session are saved with every fit. Missing target dosages
are filled from the corresponding source marker means. No target phenotype
is passed to fitting or tuning. Fixed architectures and controls were not
selected using target results.

Known NAM PH/EH/DTS/ASI values are joined only during final aggregation, after
predictions have been frozen, to calculate correlation, RMSE, MAE and bias.
Other target traits have n=0 and undefined accuracy metrics. Landrace target
measurements are unavailable in these inputs. A large prediction cohort does
not establish predictive accuracy. Original BLUPs can share estimation and
field environments across populations, so the measured NAM comparison is not
a claim of independent field-trial validation.

## Association and multiplicity

Each worker fits one model, freezes its predictions and performs one score-GWAS
scan using the shared genotype design prepared before predictions exist.
Target QC uses MAF >=0.01, missingness <=0.05 and nonconstant markers. The P3D
engine estimates null covariance once per outcome with rrBLUP and scans GLS
F tests in blocks of 1,024 markers. Kinship and three PCs are shared across
models within each experiment. NAM adds intercepts for 25 recorded families.

Outputs contain per-model Bonferroni and BH-FDR, the original nine-model
Bonferroni within each trait/population, and an additional strict batch
Bonferroni. The batch denominator is the sum of nine times each retained
marker count over all 34 trait/population experiments. It is frozen after
preparation and before fitting. Requested models with constant outcomes and
retained untestable markers remain in the denominator. Within-model FDR gene
unions do not control FDR across the entire batch.

Constant or fixed-covariate-explained outcomes are recorded as untestable.
Unexpected failures generate a failure record and a nonzero worker exit.
Finalization depends on termination of its own nine workers and preserves
failed/incomplete model status. An unrelated failed trait does not prevent
another trait's annotation. A failure during shared preparation prevents
the frozen batch from launching until resolved.

Annotation uses AGPv4 gene bodies plus 25 kb and official v5 cross-references.
SNP positions remain AGPv4. `gwas/v5` contains the per-trait primary candidates.
`gwas/v5_batch` contains candidates passing the stricter full-batch primary
threshold. The secondary per-model FDR and Bonferroni tables in those two
annotation folders are unchanged secondary sets. Shared markers and nearby
genes are not independent discoveries. Genotype-derived score associations
do not independently validate trait effects or justify selecting models by
how many biologically plausible genes they produce.

The previous landrace masked-anchor r2 of 0.248 and Goodman-reference-based
Ames imputation remain limitations. More traits increase study breadth but
do not compensate for genotype uncertainty or absent target measurements.

## Slurm execution

Working directory is
`/share/maize/ntanduk/imputation/Predictotype-new-targets-v1`.

| Stage | Slurm job |
| --- | --- |
| 34 shared preparation tasks, eight at a time | 2777653 |
| Freeze full-batch correction denominator | 2777654 |
| 306 fit-and-scan tasks, at most 50 at a time | 2777655 |
| 34 independent finalization/annotation jobs | 2777656--2777689 |
| Final batch report | 2777690 |

Each model worker requests four CPUs, 40 GB RAM and up to 24 hours. A single
array enforces the global 50-worker cap across all traits and models.
The completed source genotype checksums and complete job mapping are archived
locally. The jobs run on Slurm independently of the Mac or SSH connection.

Outputs are under `trait_batch_v1/TRAIT/TARGET`. The batch report will be
`trait_batch_v1/completion_report.csv`, with combined scan counts in
`association_summary.csv` and measured-subset metrics in
`evaluation_summary.csv`. Failed and skipped outcomes remain visible. Model
fit timing and whole-worker GNU time resource logs are both retained. The
whole-worker measurement includes fitting, data loading and score scanning.

Entry points are `scripts/prepare_maize_new_target_traits.R`,
`scripts/maize_new_target_traits.R` and
`scripts/slurm/submit_maize_new_target_traits.py`. Reusing the submission
entry point in the current directory is intentionally refused because the
batch has already been submitted.
