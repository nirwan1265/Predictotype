# Three-trait transfer: figure data and reproducibility

This archive supports the [README experiment section](../../../EARLIER_EXPERIMENTS.md#transfer-learning-stomatal-traits-from-1001-genomes-to-atpolydb).
It combines completed δ¹³C, stomatal-density and stomatal-size runs. No prediction
models or GWAS were rerun while preparing the figures.

## Measured phenotype relationships

`measured_phenotypes.csv` joins the frozen trait-cohort observation files by
accession ID and source/target role. It retains missing values as `NA`, including
targets with no measurements. Source IDs are excluded from the target set.
The measurements, not model predictions, determine these correlations.

For the main comparison, each pair uses the same complete-case subset: **270
source accessions** and **40 targets** with all three traits measured. This
excludes 16 source and four measured target accessions that lack δ¹³C. The cohorts
are plotted separately and never pooled to calculate r. Pearson r and Spearman
rho are saved in `measured_correlations.csv`; R independently checks both against
the saved observations when plotting.

These are descriptive across-accession phenotypic correlations. They do not
estimate genetic correlation, establish pleiotropy, or adjust for population
structure and relatedness. The source and target values come from the same study.
No inferential p-values or confidence intervals are attached to this comparison.

## Prediction and score mapping

- `prediction_summary.csv`: all 30 model/trait results, including source-mean
  baselines. Correlation, RMSE, MAE and bias are checked against individual
  measured-target predictions during export.
- `target_predictions.csv`: all 5,820 rows (194 targets × ten predictors × three
  traits), retaining missing observed values. These are not the observations
  used to calculate the phenotype–phenotype correlations.
- `gwas_summary.csv`: all 27 completed score scans and their hit counts.
- `*_associations.csv.gz`: all **2,196,216** model–SNP rows across three compressed
  files, with model, marker, chromosome, position and raw p-value. No SNPs are
  thinned for the Manhattan figures. Full effect/SE/adjusted-p tables remain in
  the original scan directories recorded in provenance.
- `chromosomes.csv`: physical chromosome lengths from the same TAIR10 GFF3,
  used for consistent chromosome offsets and axis positions.

Each Manhattan figure has one panel per model. Colors identify models consistently
across traits; they do not encode ML/DL in these plots. The nine panels share a
y scale within each trait; y ranges may differ between traits. All figures use
the same physical genomic x scale. The dashed threshold is `0.05 / (9 × M)`:
M = 79,646 for δ¹³C and 82,189 for density/size. Larger dots identify SNPs below
that threshold; counts are SNPs, not independent loci. If a p-value is numerically
zero, only its plotting value is floored at R's smallest positive normalized
double; the saved raw value is retained.

The score outcomes are genotype-derived predictions for all 194 targets, not
observations or mixtures of observed and predicted values. The genotype-based
response makes these exploratory model-output associations. Multiplicity
correction does not independently validate trait loci or account for prediction
uncertainty. These plots are not evidence of neural-network superiority.

## Candidate table

`candidate_gene_support.csv` preserves each strict model–SNP–gene match for
seven previously reviewed illustrative candidates, including exact position,
distance, raw and across-model adjusted p-values and literature URLs.
`candidate_gene_summary.csv` groups this evidence across traits. The full
annotation sets remain available separately:

- [δ¹³C](../d13c_score_annotation/README.md)
- [Stomatal density](../stomatal_density_score_annotation/README.md)
- [Stomatal size](../stomatal_size_score_annotation/README.md)

The seven candidates are not an exhaustive gene list, a predefined enrichment
set, or seven independent loci. Nearby genes are not necessarily the affected
genes. The cited papers support gene-level functions, not our variant effects;
density/development evidence is not automatically evidence for stomatal size.
This presentation reuses the existing literature review rather than claiming a
new comprehensive review of every size candidate.

## Reproduce

From the repository root, rebuild the archive from the named local runs:

```bash
python3 scripts/export_stomatal_transfer_figures.py
```

`--data-root` changes the phenotype-audit root. Existing annotation provenance
pins the original GWAS directories; relocate those paths explicitly if moving
the raw runs. `input_provenance.csv` records source paths and SHA256 hashes.
The export validates frozen phenotype hashes, cohort memberships, saved prediction
metrics, scan counts and across-model Bonferroni values.

The figures can be rebuilt from this archive alone, without raw genotypes or
external run folders:

```r
# Install only if needed:
# install.packages(c("ggplot2", "patchwork", "data.table", "ragg"))
source("scripts/plot_stomatal_transfer.R")
```

The script applies the supplied 24-point theme, 22-point facet labels and bold
panel letters. There are no embedded plot titles or captions; README text carries
them. It saves one measured-correlation figure, one ranked prediction figure per
trait, and one nine-model Manhattan figure per trait, each as PNG and PDF in
`docs/figures/`. Statistical/ML predictors are blue and DL predictors orange in
the ranked figures. The constant baseline is retained in CSVs but omitted from
correlation rankings. A UTF-8 locale is selected for Greek symbols and units.
