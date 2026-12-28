# Predictotype

Predictotype is an R package and research toolkit for **predicting phenotypes from genetic markers**. It can predict traits for unmeasured individuals within a population or transfer what it learns from one population to another of the same species. We also ask whether a genome-wide association study (GWAS) of the predictions can recover the genomic regions associated with the measured trait.

The Predictotype model combines evidence from 11 algorithms. Each predicts phenotypes for training individuals held out from its fit. A neural network compares how strongly each genetic marker (SNP) relates to those predictions and to the measured phenotype. It uses that evidence to adjust the weight of each marker in a genomic ridge model.

**Predictotype was competitive on prediction accuracy and recovered more measured GWAS leads than rrBLUP across plant transfers.** Across [353 panel–trait combinations](#organisms), Predictotype had the highest mean pooled correlation among the methods compared (0.3963). When correlations were averaged across folds, rrBLUP led with 0.4177 versus 0.4079 for Predictotype.

In the [cross-population benchmark](#transfer-prediction), Predictotype led or finished within 0.02 of the highest mean correlation for each of the four species. Individual traits showed larger differences.

[Arabidopsis flowering time](#flowering-time-and-seed-width) illustrates why we evaluate both outcomes. When transferring from AtPoly to Ath1001, the models predicted flowering time almost equally well (Predictotype *r* = 0.661, rrBLUP *r* = 0.666). Both ranked the same marker near the strongest measured association on chromosome 5. **Only Predictotype’s marker passed the genome-wide significance threshold.** In rice, Predictotype recovered the exact lead SNP for seed width in the held-out AUS group. rrBLUP reported no significant leads for that trait.

Across [202 plant transfer tasks](#plant-gwas), Predictotype matched **20 of 195 significant measured leads**, compared with **6 of 195** for rrBLUP. Rice accounted for 13 of the 14 additional matches. Neither method recovered a significant maize flowering-time lead. These matches show agreement with measured GWAS results. We evaluate recovery of known causal variants separately in [simulated maize](#simulations).

The R package provides data preparation and individual prediction methods. The current Predictotype model runs through a separate Python command with R/BGLR for the Bayesian fits.

[Run Predictotype](scripts/m16/README.md) · [R package](docs/GETTING_STARTED.md) · [Algorithms](#algorithms) · [Model](#model) · [Simulations](#simulations) · [Organisms](#organisms)

<a id="algorithms"></a>
## 1. Prediction algorithms

### 1.1 The 11 algorithms that feed Predictotype

Each row below supplies one prediction vector. We use these vectors to estimate SNP effects. We never average the 11 predicted phenotypes into a final score.

| Algorithm | How it predicts a phenotype | Reference |
|---|---|---|
| rrBLUP | Fits additive effects for all markers with a common ridge penalty estimated from the data. | [rrBLUP](https://cran.r-project.org/web/packages/rrBLUP/rrBLUP.pdf) |
| Random forest (RF) | Averages trees trained on resampled individuals with random subsets of markers at each split. | [RandomForestRegressor](https://scikit-learn.org/stable/modules/generated/sklearn.ensemble.RandomForestRegressor.html) |
| XGBoost | Adds regularized trees sequentially to correct prediction errors. | [XGBoost](https://xgboost.readthedocs.io/en/stable/) |
| Support vector regression (SVR) | Uses a radial kernel to learn nonlinear relationships with a tolerance band for small errors. | [SVR](https://scikit-learn.org/stable/modules/generated/sklearn.svm.SVR.html) |
| BayesA | Lets each marker have its own effect variance, allowing different amounts of shrinkage. | [BGLR](https://cran.r-project.org/web/packages/BGLR/BGLR.pdf) |
| BayesB | Allows zero effects and marker-specific variances for included markers. | [BGLR](https://cran.r-project.org/web/packages/BGLR/BGLR.pdf) |
| BayesCπ | Estimates the inclusion probability with a shared variance for included markers. | [BGLR BayesC](https://cran.r-project.org/web/packages/BGLR/BGLR.pdf) |
| Bayesian LASSO | Shrinks marker effects toward zero with a double-exponential prior. | [BGLR BL](https://cran.r-project.org/web/packages/BGLR/BGLR.pdf) |
| Epistatic GBLUP | Squares entries of the genomic relationship matrix to model additive-by-additive similarity. | [Kernel implementation](scripts/m16/learners.py) |
| Multi-kernel GBLUP | Combines centered additive and epistatic kernels in equal proportions. | [Kernel implementation](scripts/m16/learners.py) |
| RKHS | Uses a Gaussian kernel to give more influence to genetically similar individuals. | [Kernel implementation](scripts/m16/learners.py) |

We also evaluate individual components as predictors in their own right. The tables show only components with separate predictions for the individuals being evaluated. An algorithm used to build training features does not automatically produce a prediction for the held-out population.

<a id="model"></a>
## 2. The Predictotype model

Suppose ten algorithms give a SNP similar effects and one gives a very different estimate. The ten may rely on nearly identical information. Predictotype measures that overlap, summarizes the evidence for each marker, and learns how strongly to shrink its effect.

![Predictotype training and prediction diagram. Training genotypes and phenotypes supply per-marker evidence to a neural network. Target genotypes enter only after ridge fitting.](docs/figures/predictotype.svg)

### Step 1 · Make predictions within the training population

Start with aligned genotype dosages and measured training phenotypes. Hold the target individuals aside. Inside each training partition, divide the individuals into three folds. Fit each of the 11 learners on two folds and predict the third. Repeat until every training individual has 11 predictions from fits that excluded that individual.

The fitter estimates marker means from the relevant training subset, imputes missing dosages with those means and excludes constant markers. All transformations applied to target genotypes come from training.

### Step 2 · Build 16 features for each SNP

For each standardized marker, estimate its marginal slope against the measured phenotype and against each out-of-fold prediction vector. These slopes summarize association and can reflect linkage with other markers.

| Input to the network | Features | What the network sees |
|---|---:|---|
| Measured slope | 1 | Strength and direction of the observed association |
| Predicted slopes | 11 | One estimate from each algorithm |
| Weighted spread | 1 | How much the algorithms disagree |
| Weighted sign agreement | 1 | Fraction of predictor weight matching the observed direction |
| Weighted absolute discrepancy | 1 | Average distance from the observed slope |
| Minor allele frequency | 1 | How common the less frequent allele is |

**Redundancy weighting (RW).** Compute correlations between the 11 out-of-fold prediction vectors. Each varying predictor receives a weight proportional to the reciprocal of the sum of its squared correlations with all predictors, including itself. Normalize the weights to sum to one. Constant predictors receive zero weight.

For example, two identical predictions and one unrelated prediction receive weights of ¼, ¼ and ½. These weights affect only the three summaries. All 11 slopes remain available. A distinctive predictor can still be inaccurate.

### Step 3 · Learn a marker scale

Standardize the features across variable training markers. The same neural network processes every SNP. Its 16 inputs feed four hidden units with a tanh activation, followed by a single linear output. For marker *j* the calculation is

$$
h_j=\tanh(W f_j+b), \qquad g_j=1+0.5\tanh(v^T h_j+c).
$$

The raw scale lies between 0.5 and 1.5. The fitter then divides each scale by the root mean square across markers. A larger scale lets the ridge model shrink that marker less. The signed effect is estimated during ridge fitting.

### Step 4 · Account for linkage and major effects

- **Linkage disequilibrium (LD).** Nearby SNPs often carry overlapping information. With marker positions, estimate an LD score from up to 50 neighbors on each side within 250 kb on the same chromosome. Multiply each scale by the LD score raised to −0.25. Without a map the fitter uses genome-wide correlations.
- **Polygenic background.** Square the adjusted scales and divide by their mean to obtain background weights across all variable markers.
- **Adaptive Major.** Rank markers by absolute marginal association after adjusting for an intercept and three genotype principal components. Keep the top 1% for an extra component and normalize its weights to mean one across the entire marker set. Blend the background and extra component using a share selected from 0%, 1%, 5%, 10%, 20% and 40%. At zero the full background remains.

### Step 5 · Fit, validate and predict

Let *X* be the centered, scaled training genotype matrix and *D* the diagonal matrix of blended marker weights. Predictotype solves a weighted ridge problem for standardized outcome *y*.

$$
\hat\beta = D X^T(X D X^T + I)^{-1}y.
$$

During training, each network update uses the ridge solution and a penalty that favors marker scales near one. The fitter uses 50 AdamW updates with learning rate 0.01 and weight decay 0.05.

A separate three-fold training split evaluates the Major shares. Each fit rebuilds its own out-of-fold predictions and RW summaries. Choose the smallest share within one paired standard error of the minimum validation mean squared error. Refit on the full training population, apply the estimated effects to target genotypes and restore the source phenotype scale.

[Feature calculations](scripts/m16/features.py) · [Network and solver](scripts/m16/predict.py) · [Input formats and commands](scripts/m16/README.md)

<a id="simulations"></a>
## 3. Evaluation on simulated maize

We used [AlphaSimR](scripts/m16/generate.R) to generate two populations with **400 individuals each**, 10 chromosomes and 10,000 sites before filtering. We know which SNPs affect each simulated phenotype, so we can test both prediction accuracy and locus recovery.

| Design choice | What we varied |
|---|---|
| Population separation | 10, 35 or 100 generations, with 30 independent pairs per setting |
| Trait complexity | 10, 50, 200 or 500 causal SNPs shared by both populations |
| Gene action | Additive, additive with dominance in hybrids, or additive with pairwise interactions |
| Heritability | 20%, 40%, 60% or 80%, plus a noise-only control |
| Marker availability | Keep the causal SNPs visible or hide them before training and GWAS |
| Transfer direction | Train on all of A and predict B, then reverse |

Each simulation series contains 90 independent population pairs. The 17,280 signal and 4,320 noise-only scans per method include repeated settings on the same pairs. The tables compare Predictotype with its component algorithms where matched predictions are available. **Bold underlining** marks the best value in each comparable numeric column. Differences are descriptive.

### 3.1 Predicting phenotypes in a held-out population

**Predictotype averaged r = 0.1480 versus 0.0973 for rrBLUP** on the same independent population pairs. We calculated Pearson correlation between predicted and measured target phenotypes for each signal scenario, then averaged those correlations. Both simulation series test cross-population prediction. Section 4 covers within-population prediction on real data.

| Model | Mean r ↑ | Significant regions recovered per scan ↑ | Matches among top 10 ↑ | Noise-only scans with a hit ↓ |
|---|---:|---:|---:|---:|
| rrBLUP | 0.0973 | 0.048 | 0.870 | <ins><strong>7.57%</strong></ins> |
| Predictotype | <ins><strong>0.1480</strong></ins> | <ins><strong>0.614</strong></ins> | <ins><strong>1.483</strong></ins> | 18.08% |

Both scans used the same Bonferroni rule (0.05 divided by the number of tested SNPs). The top-ten comparison counts causal regions matched by the ten highest-ranked leads regardless of significance. Predictotype recovered more regions, but also produced more false alarms when the phenotype was random. Section 3.3 evaluates how to reduce those false alarms.

### 3.2 How does transfer accuracy change with the population and trait?

The table shows mean Pearson correlation for each setting. Each row averages over all other factors. For example, the 20% heritability row includes all three population separations. The noise-only controls have no genetic signal and are used to measure false alarms.

| Setting | rrBLUP | Predictotype |
|---|---:|---:|
| Heritability · 20% | 0.0383 | <ins><strong>0.0409</strong></ins> |
| Heritability · 40% | 0.0773 | <ins><strong>0.1018</strong></ins> |
| Heritability · 60% | 0.1164 | <ins><strong>0.1824</strong></ins> |
| Heritability · 80% | 0.1573 | <ins><strong>0.2668</strong></ins> |
| Generations apart · 10 | 0.1405 | <ins><strong>0.1913</strong></ins> |
| Generations apart · 35 | 0.0830 | <ins><strong>0.1363</strong></ins> |
| Generations apart · 100 | 0.0685 | <ins><strong>0.1164</strong></ins> |
| Genetic effects · Additive | 0.1246 | <ins><strong>0.1979</strong></ins> |
| Genetic effects · Additive + dominance | 0.0963 | <ins><strong>0.1460</strong></ins> |
| Genetic effects · Additive + interactions | 0.0711 | <ins><strong>0.1000</strong></ins> |
| Causal SNPs · 10 | 0.0909 | <ins><strong>0.2335</strong></ins> |
| Causal SNPs · 50 | 0.1005 | <ins><strong>0.1548</strong></ins> |
| Causal SNPs · 200 | 0.0977 | <ins><strong>0.1071</strong></ins> |
| Causal SNPs · 500 | <ins><strong>0.1002</strong></ins> | 0.0966 |
| Causal markers · Hidden | 0.0636 | <ins><strong>0.0837</strong></ins> |
| Causal markers · Visible | 0.1311 | <ins><strong>0.2122</strong></ins> |
| Training direction · A → B | 0.0977 | <ins><strong>0.1482</strong></ins> |
| Training direction · B → A | 0.0970 | <ins><strong>0.1478</strong></ins> |

Predictotype's advantage over rrBLUP was largest for traits driven by few SNPs. At 10 causal SNPs, mean correlation was 0.2335 versus 0.0909. At 500 SNPs, rrBLUP led 0.1002 to 0.0966. Both methods lost accuracy as the populations separated.

[All 576 combinations per model](docs/results/predictotype/prediction_signal.csv) · [Noise-only results](docs/results/predictotype/prediction_null.csv)

#### Which component algorithms transfer well on their own?

We evaluated four components on a separate set of 90 simulated population pairs. The population sizes, genetic designs and evaluation rules were the same, but the individuals differed. Only rrBLUP had independent target predictions in both experiments among the 11 components. Compare scores within each table. Predictotype was evaluated on the pairs in section 3.1.

| Model | Mean r ↑ | Regions per scan ↑ | Top 10 matches ↑ | Null FWER ↓ |
|---|---:|---:|---:|---:|
| rrBLUP | <ins><strong>0.1015</strong></ins> | 0.0550 | 0.8758 | <ins><strong>8.38%</strong></ins> |
| RF | 0.0815 | 0.3496 | 1.0109 | 34.07% |
| XGBoost | 0.0980 | <ins><strong>0.5520</strong></ins> | <ins><strong>1.2521</strong></ins> | 74.77% |
| SVR | 0.0754 | 0.0284 | 0.6300 | 22.41% |

<details>
<summary>Component correlations by heritability, separation, effect type, SNP count, visibility and direction</summary>

| Setting | rrBLUP | RF | XGBoost | SVR |
|---|---:|---:|---:|---:|
| Heritability · 20% | <ins><strong>0.0420</strong></ins> | 0.0195 | 0.0251 | 0.0311 |
| Heritability · 40% | <ins><strong>0.0815</strong></ins> | 0.0572 | 0.0685 | 0.0612 |
| Heritability · 60% | <ins><strong>0.1209</strong></ins> | 0.1015 | 0.1201 | 0.0904 |
| Heritability · 80% | 0.1616 | 0.1478 | <ins><strong>0.1780</strong></ins> | 0.1191 |
| Generations apart · 10 | <ins><strong>0.1432</strong></ins> | 0.1135 | 0.1346 | 0.1188 |
| Generations apart · 35 | <ins><strong>0.0923</strong></ins> | 0.0726 | 0.0886 | 0.0637 |
| Generations apart · 100 | 0.0691 | 0.0583 | <ins><strong>0.0707</strong></ins> | 0.0438 |
| Genetic effects · Additive | <ins><strong>0.1311</strong></ins> | 0.1023 | 0.1239 | 0.0963 |
| Genetic effects · Additive + dominance | <ins><strong>0.0995</strong></ins> | 0.0855 | 0.0994 | 0.0747 |
| Genetic effects · Additive + interactions | <ins><strong>0.0740</strong></ins> | 0.0566 | 0.0706 | 0.0553 |
| Causal SNPs · 10 | 0.1061 | 0.2000 | <ins><strong>0.2128</strong></ins> | 0.0773 |
| Causal SNPs · 50 | <ins><strong>0.1066</strong></ins> | 0.0739 | 0.1043 | 0.0807 |
| Causal SNPs · 200 | <ins><strong>0.0952</strong></ins> | 0.0291 | 0.0447 | 0.0734 |
| Causal SNPs · 500 | <ins><strong>0.0981</strong></ins> | 0.0229 | 0.0299 | 0.0703 |
| Causal markers · Hidden | <ins><strong>0.0676</strong></ins> | 0.0431 | 0.0506 | 0.0538 |
| Causal markers · Visible | 0.1354 | 0.1199 | <ins><strong>0.1453</strong></ins> | 0.0970 |
| Training direction · A → B | <ins><strong>0.1019</strong></ins> | 0.0816 | 0.0970 | 0.0765 |
| Training direction · B → A | <ins><strong>0.1011</strong></ins> | 0.0814 | 0.0989 | 0.0744 |

</details>

[All component scenarios](docs/results/predictotype/individual_signal.csv) · [Component noise controls](docs/results/predictotype/individual_null.csv)

### 3.3 Can the predicted trait recover causal regions?

**What is the ground truth?** In every signal scan we know which 10, 50, 200 or 500 SNPs generated the trait. We use that list to score discoveries. A GWAS on measured phenotypes is a useful comparison, but it can miss causal SNPs too.

| What we count | Number of opportunities | What qualifies as a recovery |
|---|---:|---|
| Exact causal SNP | 1,641,600 across 8,640 visible-site scans | The causal SNP itself passes the screen, before grouping nearby hits. |
| Causal site recovered within 250 kb | 3,283,200 across 17,280 visible and hidden scans | A lead falls within 250 kb of a causal site on the same chromosome. Each lead and causal site can be matched once. |

Each causal count occurs in 2,160 visible scans, so the first denominator is 2,160 × (10 + 50 + 200 + 500). Including hidden sites doubles it. These totals count repeated opportunities across settings and directions. They are **not** counts of unique variants. Dense clusters of causal sites can share one lead, so the second denominator counts sites, not independently resolvable regions.

**How we decide which associations to report**

1. **Predicted target GWAS.** Fit the phenotype predictor using only the source population. In the target population, test each marker against the predicted phenotype. A small P-value may reflect patterns learned during training, even when the source phenotype was noise.
2. **Optional source support.** Also test the marker against the measured source phenotype. Align the counted allele. If both effects point in the same direction, use the larger (weaker) P-value as the score. For example, target 0.00001 and source 0.003 give a score of 0.003. A missing or opposite effect gives a score of 1. The source supplied the training data, so agreement is not independent replication.
3. **Empirical calibration.** Run the same procedure on simulated traits with no genetic signal. Record the smallest score from each whole-genome scan. Use those minima to set a cutoff that aims to let only 5% of noise-only scans report any hit. We split population pairs into five groups, learn the cutoff from 3,456 noise scans in four groups, and test it on the fifth. Each model and screening rule gets its own cutoff. Calibration changes which markers pass, leaving phenotype predictions unchanged.

**Results at a nominal 5% genome-wide error rate**

Predictotype with source support recovered **9,119 / 1,641,600 (0.555%)** exact causal SNPs. Under the same procedure rrBLUP recovered **1,652 / 1,641,600 (0.101%)**. That is about 5.5 times as many exact recoveries, although both methods missed most causal sites. Regional recovery was **11,259 / 3,283,200 (0.343%)** versus **2,358 / 3,283,200 (0.072%)**.

| Screen | Exact SNPs ↑ | Regions ↑ | Unmatched ↓ | Precision ↑ | Mean FDR ↓ | Null FWER ↓ |
|---|---:|---:|---:|---:|---:|---:|
| Predictotype · calibrated cutoff only | 6,835 | 8,480 | 16,496 | 33.95% | 18.98% | <ins><strong>4.907%</strong></ins> |
| Predictotype · source agreement, then calibrated cutoff | <ins><strong>9,119</strong></ins> | <ins><strong>11,259</strong></ins> | 11,889 | <ins><strong>48.64%</strong></ins> | 17.96% | <ins><strong>4.907%</strong></ins> |
| rrBLUP · calibrated cutoff only | 448 | 715 | <ins><strong>2,422</strong></ins> | 22.79% | <ins><strong>8.54%</strong></ins> | <ins><strong>4.907%</strong></ins> |
| rrBLUP · source agreement, then calibrated cutoff | 1,652 | 2,358 | 4,070 | 36.68% | 11.15% | 4.954% |
| Measured source GWAS · calibrated cutoff | 8,475 | 10,707 | 12,447 | 46.24% | 18.33% | 4.954% |

Unmatched leads have no remaining causal site within the matching window. Low unmatched counts can accompany low discovery counts. Precision pools leads, while mean false discovery rate (FDR) averages per-scan unmatched fractions. Family-wise error rate (FWER) measures the fraction of noise-only scans with any hit.

Predictotype with source support recovered the most regions here. The same predictions with Bonferroni produced 27,217 unmatched leads and 18.08% null FWER. The reduction after calibration and support comes from the GWAS procedure. These simulations assume shared causal effects and cannot establish independent biological validation.

#### Regional recovery by simulation setting

Both methods below use the calibrated source agreement rule. Counts sum over scans. Compare recovery and unmatched leads together. Each group of rows partitions the same scans, so adding across different factors would double-count them.

| Setting | Causal opportunities | rrBLUP recovered | Predictotype recovered | rrBLUP unmatched | Predictotype unmatched |
|---|---|---|---|---|---|
| Heritability · 20% | 820,800 | 161 | 338 | 331 | 571 |
| Heritability · 40% | 820,800 | 407 | 1,598 | 705 | 1,867 |
| Heritability · 60% | 820,800 | 716 | 3,586 | 1,186 | 3,762 |
| Heritability · 80% | 820,800 | 1,074 | 5,737 | 1,848 | 5,689 |
| Generations apart · 10 | 1,094,400 | 1,024 | 4,056 | 2,207 | 5,751 |
| Generations apart · 35 | 1,094,400 | 671 | 3,635 | 1,154 | 3,587 |
| Generations apart · 100 | 1,094,400 | 663 | 3,568 | 709 | 2,551 |
| Genetic effects · Additive | 1,094,400 | 1,016 | 5,262 | 2,060 | 5,452 |
| Genetic effects · Additive + dominance | 1,094,400 | 790 | 3,495 | 1,184 | 4,000 |
| Genetic effects · Additive + interactions | 1,094,400 | 552 | 2,502 | 826 | 2,437 |
| Causal SNPs · 10 | 43,200 | 1,488 | 6,447 | 3,007 | 8,656 |
| Causal SNPs · 50 | 216,000 | 625 | 3,978 | 646 | 2,391 |
| Causal SNPs · 200 | 864,000 | 138 | 630 | 253 | 533 |
| Causal SNPs · 500 | 2,160,000 | 107 | 204 | 164 | 309 |
| Causal markers · Hidden | 1,641,600 | 472 | 1,982 | 1,907 | 6,382 |
| Causal markers · Visible | 1,641,600 | 1,886 | 9,277 | 2,163 | 5,507 |
| Training direction · A → B | 1,641,600 | 1,196 | 5,592 | 2,103 | 5,967 |
| Training direction · B → A | 1,641,600 | 1,162 | 5,667 | 1,967 | 5,922 |

[Study design, error rates and limitations](docs/M16_BENCHMARK.md)

<a id="organisms"></a>
## 4. Evaluation on real organisms

### 4.1 Within-population phenotype prediction

Predictotype had the highest pooled mean among the methods shown. rrBLUP led on mean-fold correlation. Seven of the 11 components were individually evaluated on all 353 combinations.

For each of 353 panel–trait combinations, five folds held out individuals from the same panel. Pooled *r* combines all out-of-fold predictions before computing correlation. Mean-fold *r* averages the five separate correlations. We then average each metric equally across combinations.

| Algorithm | Pooled r ↑ | Mean-fold r ↑ |
|---|---:|---:|
| RKHS | 0.3902 | 0.4142 |
| rrBLUP | 0.3774 | <ins><strong>0.4177</strong></ins> |
| SVR | 0.3773 | 0.4037 |
| RF | 0.3673 | 0.3796 |
| XGBoost | 0.3542 | 0.3623 |
| BayesB | 0.3268 | 0.3367 |
| BayesCπ | 0.2918 | 0.3008 |
| Predictotype | <ins><strong>0.3963</strong></ins> | 0.4079 |

[All pooled trait scores](docs/results/predictotype/pooled.csv) · [All mean-fold trait scores](docs/results/predictotype/mean_fold.csv)

#### Organism averages

Best baseline means the individual algorithm with the highest average pooled correlation for that organism. The panel count varies widely, so single-trait results deserve particular caution.

| Organism | Panel–trait combinations | Predictotype | Best baseline | Baseline r |
|---|---:|---:|---|---:|
| Arabidopsis | 103 | 0.3588 | RKHS | <ins><strong>0.3589</strong></ins> |
| Barley | 2 | 0.6184 | RF | <ins><strong>0.6210</strong></ins> |
| Bean | 5 | <ins><strong>0.5920</strong></ins> | rrBLUP | 0.5813 |
| Drosophila | 46 | <ins><strong>0.0453</strong></ins> | XGBoost | 0.0391 |
| Lentil | 5 | 0.8136 | RKHS | <ins><strong>0.8141</strong></ins> |
| Loblolly pine | 17 | 0.8253 | RKHS | <ins><strong>0.8281</strong></ins> |
| Maize | 40 | <ins><strong>0.6101</strong></ins> | rrBLUP | 0.6099 |
| Mouse | 19 | 0.3055 | SVR | <ins><strong>0.3425</strong></ins> |
| Oyster | 2 | 0.3972 | XGBoost | <ins><strong>0.4207</strong></ins> |
| Pig | 1 | 0.2806 | RKHS | <ins><strong>0.3046</strong></ins> |
| Rice | 32 | <ins><strong>0.6840</strong></ins> | rrBLUP | 0.6730 |
| Sorghum | 59 | <ins><strong>0.2218</strong></ins> | RKHS | 0.2172 |
| Soybean | 2 | 0.4209 | rrBLUP | <ins><strong>0.4409</strong></ins> |
| Wheat | 20 | 0.5723 | RKHS | <ins><strong>0.5873</strong></ins> |

<a id="transfer-prediction"></a>
### 4.2 Cross-population transfer learning

Four components have individual transfer predictions across the 252 tasks. Each column averages only tasks with finite correlations for every displayed method. Counts in parentheses show included tasks over available tasks. Rice includes held-out RDP1 groups and C7AIR panels. Maize and Arabidopsis include both directions. Human tasks predict expression of three genes in held-out GEUVADIS populations.

| Algorithm | Rice (207/207) | Maize (14/14) | Arabidopsis (14/16) | Human (15/15) |
|---|---:|---:|---:|---:|
| RF | 0.2130 | 0.4444 | 0.3538 | 0.1350 |
| SVR | 0.2502 | 0.5018 | 0.0241 | 0.1298 |
| XGBoost | 0.1693 | 0.3986 | 0.3017 | 0.1241 |
| rrBLUP | 0.2690 | <ins><strong>0.5055</strong></ins> | 0.3907 | <ins><strong>0.1553</strong></ins> |
| Predictotype | <ins><strong>0.3120</strong></ins> | 0.4978 | <ins><strong>0.3927</strong></ins> | 0.1369 |

SVR had two undefined Arabidopsis correlations. On all 16 Arabidopsis tasks, rrBLUP averaged **0.3812** and Predictotype **0.3795**. The small lead on the 14 matched tasks reverses on the full set.

[Matched transfer scores](docs/results/predictotype/transfer.csv) · [Earlier experiments and data sources](EARLIER_EXPERIMENTS.md)

<a id="plant-gwas"></a>
### 4.3 Do predicted phenotypes recover associations seen in measured traits?

For **202 plant transfer tasks**, we ran two GWAS in the target population. One used measured phenotypes held out from training. The other used predictions for the same individuals. We counted measured leads with a predicted lead on the same chromosome within 250 kb. A match measures agreement with a measured-trait study. The real causal variants are unknown.

Both scans used Bonferroni significance and grouped nearby hits before matching. The top-ten columns instead compare the ten strongest leads from each scan regardless of significance. Neither procedure applies the simulation-specific calibration thresholds or the source-support filter.

| Organism | Tasks | Significant measured leads | Recovered by rrBLUP | Recovered by Predictotype | Top-ten matches, rrBLUP | Top-ten matches, Predictotype |
|---|---:|---:|---:|---:|---:|---:|
| Rice | 172 | 86 | 0 | <ins><strong>13</strong></ins> | 60 | <ins><strong>95</strong></ins> |
| Maize | 14 | 14 | 0 | 0 | 1 | 1 |
| Arabidopsis | 16 | 95 | 6 | <ins><strong>7</strong></ins> | 6 | <ins><strong>11</strong></ins> |
| Total | 202 | 195 | 6 | <ins><strong>20</strong></ins> | 67 | <ins><strong>107</strong></ins> |

Predictotype recovered **20 of 195** significant measured leads (10.3%) versus **6 of 195** for rrBLUP (3.1%). Rice accounted for 13 of the 14 additional matches. Predictotype called 442 significant leads versus 426 for rrBLUP. A predicted lead can cover more than one measured lead here. These counts cannot establish a false discovery rate.

#### Flowering time and seed width

- **Arabidopsis flowering time (FT10), AtPoly → Ath1001.** The measured GWAS found two significant leads. Predictotype matched one and rrBLUP matched neither. The strongest measured lead was on chromosome 5 at 18,590,741 bp. Both models ranked a marker 8,050 bp away at 18,582,691 among their top ten. Its P-value was 7.84 × 10⁻⁸ for Predictotype and 2.24 × 10⁻⁶ for rrBLUP. Only Predictotype crossed the threshold of 3.53 × 10⁻⁷. In the reverse transfer the measured scan had no significant leads.
- **Rice seed width, RDP1 with AUS held out.** Predictotype recovered the exact measured lead `id5002716` on chromosome 5 at 5,343,859 bp. The measured scan had two significant leads. Predictotype called one, and rrBLUP called none.
- **Maize days to anthesis, Ames ↔ Goodman.** Neither method recovered a significant measured lead in either direction. The rice improvement did not extend to this trait.

[Download task-level GWAS results](docs/results/predictotype/target_gwas.csv) · [Study methods](docs/M16_BENCHMARK.md)

The GWAS table excludes 35 rice tasks with insufficient targets or constant values and 15 human expression tasks evaluated separately in local genomic windows. The three C7AIR top-ten records retain recovery counts but lack lead-count fields in the archived export.
