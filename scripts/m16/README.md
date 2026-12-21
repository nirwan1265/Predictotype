# Run the frozen M1-16 predictor

[Project](../../README.md) · [Results and simulation design](../../docs/M16_BENCHMARK.md)

This is a standalone implementation of the weighted research fitter. Run commands from the repository root in a dedicated Python environment with Rscript on PATH. Use the RSCRIPT environment variable for a different executable. XGBoost may require an OpenMP runtime.

```sh
python -m pip install -r scripts/m16/requirements.txt
Rscript -e 'install.packages("BGLR", repos="https://cloud.r-project.org")'
python scripts/m16/checks.py
python scripts/m16/predict.py source.csv target.csv results_m16 --map markers.csv
```

## Files

Each row in the first two CSVs represents one individual. The short examples show headers and one row. Use at least 12 source samples, with variable outcomes and polymorphic markers in every training partition. Small examples are for software checks only.

| File | Header | Example row |
|---|---|---|
| source.csv | `id,y,s1,s2,s3` | `line01,68.7,0,2,1` |
| target.csv | `id,s1,s2,s3` | `line49,1,2,0` |
| markers.csv | `id,chromosome,position` | `s1,1,140500` |

Supply dosage from 0 to 2, leaving missing cells blank. Use the same genome build, ordered marker names and counted allele in both genotype files. The CLI checks IDs and column order. Allele harmonization is the caller's responsibility. Use globally unique sample IDs and exclude duplicates across panels. The target file must contain genotypes only. For within-population evaluation, hold out individuals before calling the fitter and join their outcomes only after prediction.

Marker positions are in base pairs. With a map, LD uses up to 50 neighboring markers on each side within 250 kb on the same chromosome. Omitting the map invokes a more expensive genome-wide LD calculation. Choose a new output directory for every fit.

| Output | Meaning |
|---|---|
| M16.csv | Target ID and predicted phenotype in source units |
| weights.csv | Three validation partitions and the final fit, one redundancy weight per learner |
| M16_cv.csv | Validation mean squared errors for the six Major shares |
| share.txt | Selected Major share |

## Training algorithm

1. Split the training set three ways for Major tuning (seed 2026). Repeat the remaining fit steps on each training partition and finally on all training individuals.
2. Cross-fit 11 [base predictors](learners.py) in three inner folds (seed 470). They are rrBLUP, random forest, XGBoost, SVR, BayesA, BayesB, BayesCπ, epistatic GBLUP, a 50/50 additive–epistatic kernel, Bayesian LASSO and RKHS. The [BGLR fits](bayes_oof.R) use 1,500 iterations, 500 burn-in and thinning by five.
3. Build [16 features per polymorphic SNP](features.py) from one measured slope, 11 predicted slopes, three weighted summaries and minor allele frequency. For each varying predictor, assign mass proportional to the reciprocal of the sum of its squared correlations with all out-of-fold predictors, including itself. Constant columns receive zero mass. Normalize to sum to one. Apply these weights only to slope spread, direction agreement and mean absolute discrepancy with the measured slope. A distinct predictor can still be inaccurate.
4. A shared 16 → 4 → 1 network learns marker scales for ridge regression (seed 123, 50 AdamW updates). Scales include an LD score raised to −0.25. The Major component concentrates extra variance on the top 1% by absolute marginal association after adjusting for the intercept and three genotype PCs. The background retains all polymorphic markers.
5. Choose the smallest share among 0%, 1%, 5%, 10%, 20% and 40% within one paired standard error of the lowest validation MSE. Refit on all source individuals and apply source preprocessing to target genotypes.

## Post-prediction GWAS

The predictor ends at phenotype prediction. Use [calibration.py](calibration.py) separately with allele-aligned GWAS vectors. Estimate the cutoff from null scans produced with the same model, marker filters and screening rule. Exclude the evaluation population pair from calibration.

```python
# From scripts/m16, with aligned arrays and independent calibration inputs
from calibration import supported_score, threshold

score = supported_score(source_p, source_beta, predicted_p, predicted_beta)
calls = score < threshold(training_null_scan_minima, alpha=0.05)
```

For the exact simulation archive layout, [generate.R](generate.R) records the AlphaSimR 1.6.1 design for genome indices 0–89. Each invocation requires a fresh data directory for that index. [extract.py](extract.py) takes one integer index from 0–179 (two marker masks per pair). It reads existing reciprocal GWAS archives under `results/{genome}/{trait}_{mask}_{direction}/archive.tar.gz` and writes compact scan records to `out/`. [report.py](report.py) reads all 180 trusted local records plus `data/{genome}/{trait}_truth.csv` and produces grouped calibration reports. Only load pickle files generated locally from trusted data.

These are analysis tools for existing archives. The public tables contain aggregate results. Individual genotypes, phenotypes, trained fold artifacts and cluster GWAS archives are excluded. The generator alone cannot recreate the end-to-end cluster benchmark.
