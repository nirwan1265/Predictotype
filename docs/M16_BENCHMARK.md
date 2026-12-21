# Predictotype benchmark and simulation record

[Project overview](../README.md) · [Run M1-16](../scripts/m16/README.md)

## Which results include RW?

| Experiment | Model label | What was evaluated |
|---|---|---|
| Within-population, five folds | `WeightedM16` | M1-16 + Adaptive Major + LD + RW |
| Frozen transfer fitter | `M16` in the fit output | Same model trained on the source population |
| Independent maize simulation | `M16_AdaptiveMajor_LD_RW` | Same predictor, followed by a GWAS on predicted target phenotypes |
| Source-supported simulation | `M16_AdaptiveMajor_LD_RW_support` | Same predictions, with source evidence and a separately calibrated cutoff |

These labels are specific to these experiments. In the [earlier pilot](results/redundant16/summary.csv), `M16` meant the **unweighted** control and `Weighted` meant RW. Check the fit provenance before reusing earlier predictions.

**Rerun guidance.** The 353 matched comparisons already include RW. The original M1-14 variants are separate controls. To add the frozen model to an older experiment, fit only the missing model using the original split. To change the GWAS rule, reuse frozen predictions or saved association statistics. An aggregate correlation table alone cannot reproduce a GWAS. Real-data calibration requires appropriate null scans for the population and analysis pipeline.

## What changed with redundancy weighting?

In the [paired pilot](results/redundant16/summary.csv), mean transfer correlation changed from 0.32245 to 0.32350. The weighted version recovered 33 regions versus 31, with 23 versus 25 unmatched leads. Both had zero null scans with discoveries. Only three independent population pairs contributed to these 12 transfers. The pilot informed model selection. It cannot establish that RW generally reduces false positives.

In the larger experiment, **all three M1-16 screens used RW**. The decrease from 27,217 to 11,889 unmatched leads therefore measures the change in the downstream GWAS procedure.

## Within-population evaluation

Each quantitative panel–trait combination contributes once. The 353 matched combinations exclude the overlapping EZ_rice panel. Different traits may share individuals. These rows do not represent 353 independent populations.

Five shuffled outer folds (seed 123) hold out each individual once. The M16 fitter receives only training outcomes. The final comparison reuses existing fits, aligns the four added baselines to the same held-out rows and scores all 18 models. Both summaries have 353 available and paired values for every model.

- **Pooled r** concatenates the five out-of-fold prediction vectors for a trait and computes one Pearson correlation with the corresponding measurements.
- **Mean-fold r** takes the unweighted mean of five within-fold correlations for that trait. It is less sensitive to shifts in the level of predictions between folds. Both metrics are then averaged equally over panel–trait combinations.
- **Wins** count combinations where a model attained the highest correlation, including ties. Mean rank uses average ranks for ties. A small difference in means does not establish statistical superiority.

| Model | Pooled r | Mean-fold r | Pooled wins |
|---|---:|---:|---:|
| M1-14 + LD | 0.3966 | 0.4083 | 16 |
| M1-14 | 0.3964 | 0.4081 | 25 |
| Frozen M1-16 | 0.3963 | 0.4079 | 14 |
| M1-14 + LD + Major | 0.3913 | 0.4008 | 21 |
| M1-14 + Major | 0.3913 | 0.4008 | 13 |
| RKHS | 0.3902 | 0.4142 | 51 |
| rrBLUP | 0.3774 | 0.4177 | 54 |
| SVR | 0.3773 | 0.4037 | 30 |
| RF | 0.3673 | 0.3796 | 10 |
| LightGBM | 0.3655 | 0.3734 | 22 |
| ElasticNet | 0.3615 | 0.3699 | 18 |
| XGBoost | 0.3542 | 0.3623 | 11 |
| LASSO | 0.3514 | 0.3604 | 6 |
| DNN | 0.3336 | 0.3401 | 23 |
| BayesB | 0.3268 | 0.3367 | 11 |
| BayesCπ | 0.2918 | 0.3008 | 18 |
| CNN | 0.2362 | 0.2877 | 7 |
| RNN | 0.0734 | 0.1546 | 3 |

[Full pooled summary](results/standalone353/pooled_summary.csv) · [Full mean-fold summary](results/standalone353/mean_fold_summary.csv)

## Independent simulation design

[AlphaSimR generator](../scripts/m16/generate.R) · [All calibrated and Bonferroni results](results/calib30/summary.csv)

We simulated maize with AlphaSimR 1.6.1. Each pair has two populations of 400 individuals, 10 chromosomes and 10,000 sites before filtering. Seeds start at 8713000. Thirty new genome pairs per split time (10, 35 and 100 generations) give **90 independent pairs**. Both transfer directions use all 400 source individuals. Measured target outcomes enter evaluation only.

| Factor | Values |
|---|---|
| Architecture | Additive, additive + dominance, additive + pairwise epistasis |
| Causal sites | 10, 50, 200 or 500, shared effects and founder minor allele frequency ≥10% in both groups |
| Target pooled broad-sense heritability | 0.2, 0.4, 0.6, 0.8 plus an independent Gaussian noise null |
| Marker availability | Visible or causal sites removed before both fitting and GWAS |
| Direction | A → B and B → A |

Dominance uses within-population F1 hybrids. The other designs use inbreds. The nonzero heritabilities share residual draws within a design. Directions, masks and traits within one genome pair are related. The 21,600 scans per method comprise 4,320 null and 17,280 signal scans. For uncertainty estimates, resample whole population pairs within split times.

## Interpreting the GWAS results

The mixed-model scans include kinship and three genotype PCs. Target markers require minor allele frequency ≥1%. For the source-supported score, align markers and effect alleles. If the measured source effect and predicted target effect have the same nonzero sign, take the **larger** of their two P-values. Otherwise assign 1. A missing source marker receives 1. Source and prediction share training information, so this is a screening score rather than independent replication.

For each model and rule, take one minimum score per null scan. Keep each population pair in a single fold (genome index modulo five). Estimate a common cutoff across divergence levels using the other four folds' 3,456 null minima. For nominal error α, use the floor of (3,456 + 1) × α as the one-based ascending rank. Scores must fall strictly below that cutoff. The same held-out fold supplies the null error estimate and signal evaluation. The Bonferroni reference uses P ≤ 0.05 divided by markers tested.

| Screen, nominal 5% | Null FWER | Recovered | Unmatched | Mean regional FDR | Pooled precision |
|---|---:|---:|---:|---:|---:|
| rrBLUP + support | 4.95% | 2,358 | 4,070 | 11.15% | 36.68% |
| M1-14 + LD + Major + support | 5.09% | 10,200 | 7,699 | 16.20% | 56.99% |
| Frozen M1-16 + support | 4.91% | 11,259 | 11,889 | 17.96% | 48.64% |
| Measured source alone | 4.95% | 10,707 | 12,447 | 18.33% | 46.24% |

- **Null FWER** is the fraction of all-noise scans with any discovery. For supported M1-16 it was 7.01%, 4.24% and 3.47% at the three split times. The overall 4.91% does not guarantee 5% in every setting.
- **Recovered** counts leads matched to the nearest unclaimed causal site within 250 kb on the same chromosome after greedy 250 kb clumping. Lead order follows increasing score. Counts sum across scans. A linked marker can be associated without being causal. Unmatched leads are operational false positives under this distance rule.
- **Exact** counts significant causal SNPs before clumping in visible-site scenarios only. Supported M1-16 recovered 9,119 such SNP occurrences. Regional counts also include masked runs.
- **Mean regional FDR** averages unmatched fractions over signal scans, assigning zero to scans with no calls. **Pooled precision** divides total recovered regions by total calls. They use different weighting and need not sum to one.
- **Audit.** One Bonferroni lead in the M1-14 + LD + Major control changed after CSV export tied three P-values near the 250 kb boundary. The archived-score recount gives 20,471 recoveries versus 20,472 in the original scan. Frozen M1-16 totals matched.

The population pairs were new for the frozen prediction comparison. The correction was developed on these simulations and evaluated by grouped cross-fitting. Its performance on fresh populations, different causal architectures and real traits remains uncertain. The published summaries support descriptive comparisons only.
