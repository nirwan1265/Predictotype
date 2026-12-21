# Predictotype

Predictotype predicts phenotypes from genotypes and tests how much genetic signal survives prediction. We evaluate two questions separately. How well do predictions track measured phenotypes in held-out individuals? When we predict across populations, can a genome-wide association study (GWAS) recover regions that contain known causal variants?

[Run the frozen model](scripts/m16/README.md) · [Benchmark design and results](docs/M16_BENCHMARK.md) · [R package guide](docs/GETTING_STARTED.md) · [Earlier experiments](EARLIER_EXPERIMENTS.md)

## What to run

| Goal | Method | Required information |
|---|---|---|
| Predict held-out individuals or another population | **M1-16 + Adaptive Major + LD + RW** | Source genotypes and phenotypes, aligned target genotypes, optional marker positions |
| Evaluate genetic associations after transfer | **Empirical calibration + source-supported association testing** | Measured source GWAS, predicted target GWAS and matched null scans |
| Fit individual baselines in R | [predictotype R package](docs/PACKAGE_GUIDE.md) | Genotypes and measured training phenotypes |

The frozen predictor is a [Python research implementation](scripts/m16/predict.py) with an R/BGLR backend. It runs separately from the R package's `gp_fit()` interface. “Frozen” refers to the design and tuning rules. Each training set gets its own fitted model.

### How the predictor works

Eleven algorithms make out-of-fold predictions within the training population. For each SNP, we compare the effects estimated from these predictions with the effect estimated from measured phenotypes. A small neural network turns 16 features per SNP into marker scales for genomic ridge regression.

- **Redundancy weighting (RW)** reduces the influence of closely correlated predictors in three SNP summaries. Both within-population and transfer fits use RW.
- **Linkage disequilibrium (LD)** adjusts scales for correlated markers.
- **Adaptive Major** allows extra weight on the top 1% of markers ranked by absolute PC-adjusted marginal association. Training-only validation can select zero extra weight.

Target phenotypes are held out for evaluation. GWAS calibration changes which associations pass the screen. It leaves phenotype predictions unchanged.

## Within-population prediction

We compared 18 models on 353 panel–trait combinations using five matched folds. The table shows mean Pearson correlations across combinations. Each combination carries equal weight.

| Model | Pooled r | Mean-fold r | First places by pooled r |
|---|---:|---:|---:|
| M1-14 + LD | **0.3966** | 0.4083 | 16 |
| M1-14 | 0.3964 | 0.4081 | 25 |
| **Frozen M1-16** | 0.3963 | 0.4079 | 14 |
| RKHS | 0.3902 | 0.4142 | 51 |
| rrBLUP | 0.3774 | **0.4177** | 54 |

Pooled r uses all held-out predictions for a trait together. Mean-fold r averages five separate correlations. The ranking changes with the metric. Frozen M1-16 ranked third by pooled r and fifth by mean-fold r.

**All 18 models** · [Pooled correlations](docs/results/standalone353/pooled_summary.csv) · [Mean-fold correlations](docs/results/standalone353/mean_fold_summary.csv)

## Cross-population GWAS in simulated maize

Across 90 independently generated population pairs, we tested the same frozen M1-16 predictions under three association rules. Counts accumulate over 17,280 scans with genetic signal. The null error rate uses a separate 4,320 scans with no signal.

| GWAS rule | Null scans with ≥1 hit | Regional recoveries | Unmatched leads | Pooled precision |
|---|---:|---:|---:|---:|
| Bonferroni | 18.08% | 10,609 | 27,217 | 28.05% |
| Empirical calibration | 4.91% | 8,480 | 16,496 | 33.95% |
| **Calibration + source support** | **4.91%** | **11,259** | **11,889** | **48.64%** |

The combined screen recovered the most regions among the tested methods. M1-14 + LD + Major with source support had higher precision (56.99%). These comparisons measure the effect of changing the GWAS rule on fixed predictions. They cannot isolate an effect of RW.

A regional match means a lead falls within 250 kb of a previously unmatched causal site. An association with a predicted phenotype is a hypothesis for follow-up. It does not independently establish causality in the target population.

[Simulation results at all thresholds](docs/results/calib30/summary.csv) · [How to interpret FWER, FDR and regional precision](docs/M16_BENCHMARK.md#interpreting-the-gwas-results)

## Earlier workflows

The [original project guide](EARLIER_EXPERIMENTS.md) preserves the earlier R benchmarks, figures, candidate genes and references. It includes [Arabidopsis transfer](EARLIER_EXPERIMENTS.md#transfer-learning-across-populations), [maize Ames to Goodman](EARLIER_EXPERIMENTS.md#maize-transfer-learning-flowering-time-from-ames-to-goodman) and [landrace studies](EARLIER_EXPERIMENTS.md#transfer-learning-to-landraces). Those experiments used their own model settings.
