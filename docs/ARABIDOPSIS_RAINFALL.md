# Rainfall: train on 1001 Genomes, predict AtPolyDB, then map target associations

The outcome is **WorldClim 2.1 BIO12 annual precipitation (mm/year)** at each
accession's collection location, representing the 1970–2000 climate baseline.
It is an estimated environment of origin, not plant performance, drought tolerance
or rainfall measured during a growing experiment.
[WorldClim data](https://worldclim.org/data/worldclim21.html) and
[BIO variable definitions](https://worldclim.org/data/bioclim.html).

This workflow uses **source genotype QC and LD pruning only** for prediction.
There is no source GWAS or GWAS-selected prediction arm. The target association
analysis is a separate command, run after prediction.

## Install and prepare

Use the existing `predictotype` Conda environment and PLINK 1.9 installation.
Python requires NumPy, already used by the previous workflows. R uses the existing
model packages plus `terra` for raster extraction and `digest` for provenance checks.

```r
# Install only packages that are missing in the R installation you will use:
needed <- c("terra", "digest", "data.table", "jsonlite", "rrBLUP", "glmnet",
            "ranger", "xgboost", "e1071", "keras3", "reticulate")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) install.packages(missing, repos="https://cloud.r-project.org")
```

From the repository root in Terminal:

```bash
conda activate predictotype
python scripts/arabidopsis_rainfall.py check-tools
python scripts/arabidopsis_rainfall.py prepare
```

Preparation reads the Arabidopsis rows in
`~/Documents/Github/Landadapt/data/geoloc/all_species_geoloc.csv` and extracts BIO12
from `~/Documents/Github/Landadapt/data/WorldClim/cache/climate/wc2.1_10m/wc2.1_10m_bio_12.tif`.
The raster is **10 arc-minutes, not 10 metres**. Geographic points are WGS84 and
are transformed to the raster CRS before extracting cell values. Missing
coordinates, country centroids, invalid coordinates and the suspicious (0,0)
placeholder are excluded from environmental extraction. Shared village/town
coordinates are retained but recorded. Missing rainfall stays missing.

Defaults create `rainfall-geographic-audit/` under the external
`~/Documents/Research/data/Arabidopsis/1001_Genomes_Data/` directory.
`cohort_summary.json` reports actual training and evaluation counts. The earlier
cached values suggested up to 996 source and 134 evaluated targets before spatial
exclusions; these are not promised final counts. All **194 currently imputed
AtPoly targets** receive predictions. This does not impute or predict all 1,307
accessions from the original AtPoly archive.

## Geographic separation and validation

Before any model fitting, the source cohort excludes:

1. Every exact target accession ID.
2. Source accessions in a rainfall raster cell occupied by a target with accepted
   coordinates, even if that target's rainfall value is missing.
3. Source accessions within **50 km** of any target with accepted coordinates.

The exclusion uses target locations and cell IDs, never target rainfall magnitudes
or prediction results. `source_exclusion_audit.csv` records the reason and nearest
known target distance. Unknown target coordinates cannot be screened for distance;
report those predictions separately from geographically validated targets.

Within source training, a **200 km equal-area grid (EPSG:6933)** defines geographic
blocks. Blocks connected by a shared rainfall raster cell are joined so the same
cell never crosses validation folds. Whole groups are assigned to five folds,
balancing sample counts with a deterministic, outcome-independent ordering.

- LASSO and elastic net use those folds for lambda selection.
- DNN, CNN and RNN use source fold 1 for early stopping, leaving the other four
  folds for weight fitting. The validation fraction is therefore approximate.
- Other methods retain their previous fixed controls; no target-based tuning.

Internal folds are geographically **blocked, not buffered**: neighboring blocks
can touch. LD selection, marker QC and mean imputation are fitted on the full outer
source cohort before internal validation. Their internal scores are training aids,
not independently preprocessed nested-validation accuracy estimates. The external
target labels remain withheld. Neural fits do not refit all source samples after
early stopping. The one-step RNN architecture is unchanged.

`--buffer-km` and `--block-km` override these design choices **at preparation**.
Changing them requires new audit and selection directories; do not choose them
by inspecting target performance. Shared genotype ancestry and coordinate
uncertainty can persist after geographic separation. Existing imputation reference
genotypes are reused, including geographically excluded source accessions; their
rainfall labels are excluded from phenotype training, not their reference haplotypes.

## Select LD markers, export, fit

Run each command only after the preceding one succeeds:

```bash
python scripts/arabidopsis_rainfall.py select
python scripts/arabidopsis_rainfall.py export
```

Selection uses the quality-eligible genome-wide imputation pool (observed anchors
plus estimated DR2 >=0.8), source MAF >=0.01 and missingness <=0.05, then PLINK
`--indep-pairwise 50kb 1 0.2`. The eligible pool uses target genotype quality,
not target outcomes. LD is fitted on the geographically retained source samples.
There is no marker cap, source GWAS, or source PCA/GWAS stage. The source-only LD
stage does not require GEMMA or invoke R.

Output: `atpoly-rainfall-ld/`. Inspect `selection_summary.json` for the retained
SNP count and a single-genotype-matrix memory lower bound. Model/R copies can need
several times that amount. Heavy inputs stay outside Git. Completed selection
stages are reused only with unchanged inputs/settings. Use a new output directory
if the code/settings changed. An interrupted panel export requires archiving or
removing that generated incomplete `ld_panel/` before retrying.

In a fresh R session, from the repository root:

```r
source("scripts/use_conda_backend.R")
source("examples/arabidopsis_rainfall_models.R")
rainfall_models$summary
rainfall_models$output_dir
```

This fits rrBLUP, LASSO, elastic net, random forest, XGBoost, SVR, DNN, CNN and RNN,
plus a source-mean baseline. All use the same LD panel and target accessions.
Neural settings remain maximum 100 epochs, patience 15, batch size 32 and learning
rate 0.001. Outputs include:

- `summary.csv`: all-target prediction count and evaluated count, correlation,
  RMSE, MAE, bias, status and any failures. Errors/bias are in mm/year.
- `target_predictions.csv`: predictions for all 194 targets; extracted outcomes
  remain NA where unavailable. Missing outcomes are never replaced by predictions.
- `one_per_rainfall_cell_metrics.csv`: the same models evaluated on one accession
  per rainfall cell, selected by lowest lexicographic ID, to reduce repeated-site
  weighting. Failed models remain in the main summary and have no cell score.
- `source_geographic_validation.csv`: source IDs, groups, folds and neural roles.
- Frozen input tables, genotype orientation, preprocessing and training details.

Main scores weight accessions equally; cell scores weight represented cells equally.
Neither is a test on unrelated populations or proof of environmental adaptation.
Use the cell scores alongside the accession scores rather than selecting whichever
looks better. Exact-ID exclusion does not resolve accession aliases/near-duplicates.

## Association analysis in AtPolyDB

This does **not** feed back into prediction or select a new prediction marker set.
The primary outcome is raster-extracted target rainfall. It uses one accession
per known rainfall cell, chosen before inspecting outcome values, with target
kinship, three genotype PCs and linear longitude/latitude covariates. Each tested
SNP passes additional target MAF/variance QC. It scans the retained source-LD
prediction panel, **not all dense imputed SNPs**. It is an exploratory environmental
association scan; small samples, spatial confounding and imputation uncertainty
limit interpretation. Bonferroni-adjusted p and BH q are saved; hit counts are
markers, not independent loci.

```r
source("scripts/arabidopsis_rainfall_gwas.R")
rainfall_gwas <- run_rainfall_gwas(rainfall_models$output_dir)
rainfall_gwas$summary
```

For the requested GWAS of **predicted rainfall**, rrBLUP is fixed in advance;
the script does not select a model from target performance. For a comparison using
the same known target cells and geographic covariates:

```r
rainfall_predicted_gwas <- run_rainfall_gwas(
  rainfall_models$output_dir, outcome="predicted")
```

To map predicted rainfall in **all 194 targets**, including unknown locations:

```r
rainfall_predicted_all <- run_rainfall_gwas(
  rainfall_models$output_dir, outcome="predicted", all_targets=TRUE)
```

The all-target option uses kinship/PCs without geographic covariates and retains
repeated sites. Its p-values cannot be compared directly with the one-per-cell
scan as if the designs were identical. **Predicted-score GWAS tests a score
constructed from genotypes**: recovered associations can arise from model weights
and LD. They are not independent replication, new trait observations or proof of
adaptive effects. Population/geographic control does not remove that circularity.

Each association call creates a new output folder with `associations.csv`,
`summary.csv`, exact sample/outcome records, target QC and model design. In a new
R session, pass the saved model-run directory instead of `rainfall_models$output_dir`.
TensorFlow is unnecessary for the association stage.

## Checks

Syntax, executable-path discovery and tiny synthetic checks were run by the assistant. No project-data
extraction, QC, LD, model fitting, imputation or association analysis was run.
Checks cover same-cell and distance exclusions, outcome-independent source folds,
frozen cohorts, no R/PCA/GWAS invocation in LD-only selection, explicit glmnet
fold alignment, missing outcomes, synthetic raster extraction, one-target-per-cell
association sampling, identical observed/predicted designs, multiple-testing
adjustment and metadata hash guards. Existing CL/P31/FT10 input checks still pass.

```bash
python tests/check_rainfall_workflow.py
Rscript --vanilla tests/check_geographic_validation.R
Rscript --vanilla tests/check_rainfall_associations.R
```

For custom locations, use Python `--audit-dir`, `--genomewide`, `--fam`,
`--geolocations`, `--raster`, `--selection-dir`, `--plink`, `--rscript`, and set
`ATPOLY_RAINFALL_SELECTION_DIR` in R to your selection output directory.
