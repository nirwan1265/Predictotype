# Predictotype

Predictotype learns how much weight to give each genetic marker when predicting a phenotype. It uses predictions from 11 algorithms to characterize each SNP, then fits one genomic prediction model. A separate GWAS analysis tests which genetic signals survive prediction across populations.

[Run Predictotype](scripts/m16/README.md) · [R package](docs/GETTING_STARTED.md) · [Algorithms](#algorithms) · [Model](#model) · [Simulations](#simulations) · [Organisms](#organisms)

<a id="algorithms"></a>
## 1. Prediction algorithms

**Inside** marks the 11 algorithms that supply out-of-fold predictions to Predictotype. **Standalone** marks the 13 models scored individually in the 353-trait benchmark. A method can serve both roles. References link to the method or implementation.

| Algorithm | How it predicts a phenotype | Role | Reference |
|---|---|---|---|
| rrBLUP | Fits additive effects for all markers with a common ridge penalty estimated from the data. | Both | [rrBLUP](https://cran.r-project.org/web/packages/rrBLUP/rrBLUP.pdf) |
| Random forest (RF) | Averages trees trained on resampled individuals with random subsets of markers at each split. | Both | [RandomForestRegressor](https://scikit-learn.org/stable/modules/generated/sklearn.ensemble.RandomForestRegressor.html) |
| XGBoost | Adds regularized trees sequentially to correct prediction errors. | Both | [XGBoost](https://xgboost.readthedocs.io/en/stable/) |
| Support vector regression (SVR) | Uses a radial kernel to learn nonlinear relationships with a tolerance band for small errors. | Both | [SVR](https://scikit-learn.org/stable/modules/generated/sklearn.svm.SVR.html) |
| BayesA | Lets each marker have its own effect variance, allowing different amounts of shrinkage. | Inside | [BGLR](https://cran.r-project.org/web/packages/BGLR/BGLR.pdf) |
| BayesB | Allows zero effects and marker-specific variances for included markers. | Both | [BGLR](https://cran.r-project.org/web/packages/BGLR/BGLR.pdf) |
| BayesCπ | Estimates the inclusion probability with a shared variance for included markers. | Both | [BGLR BayesC](https://cran.r-project.org/web/packages/BGLR/BGLR.pdf) |
| Bayesian LASSO | Shrinks marker effects toward zero with a double-exponential prior. | Inside | [BGLR BL](https://cran.r-project.org/web/packages/BGLR/BGLR.pdf) |
| Epistatic GBLUP | Squares entries of the genomic relationship matrix to model additive-by-additive similarity. | Inside | [Kernel implementation](scripts/m16/learners.py) |
| Multi-kernel GBLUP | Combines centered additive and epistatic kernels in equal proportions. | Inside | [Kernel implementation](scripts/m16/learners.py) |
| RKHS | Uses a Gaussian kernel to give more influence to genetically similar individuals. | Both | [Kernel implementation](scripts/m16/learners.py) |
| LASSO | Uses an absolute-value penalty that can shrink marker effects to zero. | Standalone | [LASSO](https://scikit-learn.org/stable/modules/linear_model.html#lasso) |
| Elastic net | Combines absolute and squared penalties to handle groups of correlated markers. | Standalone | [Elastic net](https://scikit-learn.org/stable/modules/linear_model.html#elastic-net) |
| LightGBM | Grows boosted trees by splitting the leaf with the largest gain. | Standalone | [LightGBM](https://lightgbm.readthedocs.io/en/latest/Features.html) |
| Dense neural network (DNN) | Learns nonlinear combinations of pooled genotype inputs through a fully connected hidden layer. | Standalone | [PyTorch Linear](https://docs.pytorch.org/docs/stable/generated/torch.nn.Linear.html) |
| Convolutional neural network (CNN) | Applies shared filters across neighboring bins of ordered genotype inputs. | Standalone | [PyTorch Conv1d](https://docs.pytorch.org/docs/stable/generated/torch.nn.Conv1d.html) |
| Recurrent neural network (RNN) | Processes ordered genotype bins with a gated recurrent unit and averages hidden states. | Standalone | [PyTorch GRU](https://docs.pytorch.org/docs/stable/generated/torch.nn.GRU.html) |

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

Each simulation series contains 90 independent population pairs. The 17,280 signal and 4,320 noise-only scans per method include repeated settings on the same pairs. The tables compare Predictotype with individual methods and omit earlier development variants. **Bold underlining** marks the best value in each comparable numeric column. Differences are descriptive.

### 3.1 Phenotype prediction

Accuracy is Pearson correlation between predictions and measured target phenotypes, averaged over signal scenarios. Both simulation series held out a whole population. We have no separate within-population simulation benchmark. The five-fold within-population results in section 4 use real data.

The first simulation series tested nine individual algorithms. The independent series used fresh population pairs and included Predictotype and rrBLUP. Compare methods within each series only.

**Individual algorithms · first series**

| Algorithm | Mean r ↑ | Regions per scan ↑ | Top 10 region matches ↑ | Null FWER ↓ |
|---|---:|---:|---:|---:|
| LASSO | <ins><strong>0.1490</strong></ins> | <ins><strong>1.531</strong></ins> | <ins><strong>1.637</strong></ins> | 100.00% |
| ElasticNet | 0.1430 | 1.271 | 1.521 | 99.93% |
| rrBLUP | 0.1015 | 0.055 | 0.876 | <ins><strong>8.38%</strong></ins> |
| XGBoost | 0.0980 | 0.552 | 1.252 | 74.77% |
| RF | 0.0815 | 0.350 | 1.011 | 34.07% |
| SVR | 0.0754 | 0.028 | 0.630 | 22.41% |
| DNN | 0.0149 | 0.020 | 0.512 | 30.79% |
| CNN | 0.0107 | 0.046 | 0.523 | 48.38% |
| RNN | 0.0061 | 0.035 | 0.522 | 38.52% |

Region counts and null errors here use Bonferroni. Top 10 counts use ranked leads regardless of significance. LASSO had high correlation but made a discovery in every noise-only scan. [All baseline metrics](docs/results/predictotype/simulation_baselines.csv)

### 3.2 Transfer learning · independent series

Both methods saw the same source lines and markers. Only target genotypes entered prediction. The table averages correlations over the other design factors for each column.

| Method | 10 generations | 35 generations | 100 generations | Visible | Hidden | Overall r |
|---|---:|---:|---:|---:|---:|---:|
| Predictotype | <ins><strong>0.1913</strong></ins> | <ins><strong>0.1363</strong></ins> | <ins><strong>0.1164</strong></ins> | <ins><strong>0.2122</strong></ins> | <ins><strong>0.0837</strong></ins> | <ins><strong>0.1480</strong></ins> |
| rrBLUP | 0.1405 | 0.0830 | 0.0685 | 0.1311 | 0.0636 | 0.0973 |

[Transfer correlations by split and mask](docs/results/predictotype/simulation_transfer.csv)

### 3.3 Can the predicted trait recover causal regions?

We run a GWAS on target predictions and check whether the measured source GWAS supports each marker. For effects in the same direction we take the larger P-value. Opposite signs receive a score of one. Each rule gets its own cutoff estimated from noise-only scans on other population pairs. The measured source alone provides a reference.

The table uses a nominal 5% genome-wide null error rate. All Predictotype rows use identical phenotype predictions.

| Screen | Exact SNPs ↑ | Regions ↑ | Unmatched ↓ | Precision ↑ | Mean FDR ↓ | Null FWER ↓ |
|---|---:|---:|---:|---:|---:|---:|
| Predictotype · calibration | 6,835 | 8,480 | 16,496 | 33.95% | 18.98% | <ins><strong>4.907%</strong></ins> |
| Predictotype · calibration + support | <ins><strong>9,119</strong></ins> | <ins><strong>11,259</strong></ins> | 11,889 | <ins><strong>48.64%</strong></ins> | 17.96% | <ins><strong>4.907%</strong></ins> |
| rrBLUP · calibration | 448 | 715 | <ins><strong>2,422</strong></ins> | 22.79% | <ins><strong>8.54%</strong></ins> | <ins><strong>4.907%</strong></ins> |
| rrBLUP · calibration + support | 1,652 | 2,358 | 4,070 | 36.68% | 11.15% | 4.954% |
| Measured source alone | 8,475 | 10,707 | 12,447 | 46.24% | 18.33% | 4.954% |

Exact counts include only visible causal SNPs. Regional recovery uses one-to-one matching within 250 kb after clumping. Low unmatched counts can accompany low discovery counts. Precision pools leads, while mean false discovery rate (FDR) averages per-scan unmatched fractions. Family-wise error rate (FWER) measures the fraction of noise-only scans with any hit.

Predictotype with source support recovered the most regions here. The same predictions with Bonferroni produced 27,217 unmatched leads and 18.08% null FWER. The reduction after calibration and support comes from the GWAS procedure. These simulations assume shared causal effects and cannot establish independent biological validation.

[Study design, error rates and limitations](docs/M16_BENCHMARK.md)

<a id="organisms"></a>
## 4. Evaluation on real organisms

### 4.1 Within-population phenotype prediction

Predictotype had the highest pooled mean among the methods shown. rrBLUP led on mean-fold correlation. The table excludes development variants and compares the current model with individual baselines.

For each of 353 panel–trait combinations, five folds held out individuals from the same panel. Pooled *r* combines all out-of-fold predictions before computing correlation. Mean-fold *r* averages the five separate correlations. We then average each metric equally across combinations.

| Algorithm | Pooled r ↑ | Mean-fold r ↑ |
|---|---:|---:|
| Predictotype | <ins><strong>0.3963</strong></ins> | 0.4079 |
| RKHS | 0.3902 | 0.4142 |
| rrBLUP | 0.3774 | <ins><strong>0.4177</strong></ins> |
| SVR | 0.3773 | 0.4037 |
| RF | 0.3673 | 0.3796 |
| LightGBM | 0.3655 | 0.3734 |
| ElasticNet | 0.3615 | 0.3699 |
| XGBoost | 0.3542 | 0.3623 |
| LASSO | 0.3514 | 0.3604 |
| DNN | 0.3336 | 0.3401 |
| BayesB | 0.3268 | 0.3367 |
| BayesCπ | 0.2918 | 0.3008 |
| CNN | 0.2362 | 0.2877 |
| RNN | 0.0734 | 0.1546 |

[All pooled trait scores](docs/results/predictotype/pooled.csv) · [All mean-fold trait scores](docs/results/predictotype/mean_fold.csv)

#### Organism averages

Best baseline means the individual algorithm with the highest average pooled correlation for that organism. The panel count varies widely, so single-trait results deserve particular caution.

| Organism | Panel–trait combinations | Predictotype | Best baseline | Baseline r |
|---|---:|---:|---|---:|
| Arabidopsis | 103 | 0.3588 | RKHS | <ins><strong>0.3589</strong></ins> |
| Barley | 2 | 0.6184 | RF | <ins><strong>0.6210</strong></ins> |
| Bean | 5 | <ins><strong>0.5920</strong></ins> | ElasticNet | 0.5882 |
| Drosophila | 46 | <ins><strong>0.0453</strong></ins> | DNN | 0.0405 |
| Lentil | 5 | 0.8136 | RKHS | <ins><strong>0.8141</strong></ins> |
| Loblolly pine | 17 | 0.8253 | RKHS | <ins><strong>0.8281</strong></ins> |
| Maize | 40 | <ins><strong>0.6101</strong></ins> | rrBLUP | 0.6099 |
| Mouse | 19 | 0.3055 | SVR | <ins><strong>0.3425</strong></ins> |
| Oyster | 2 | 0.3972 | LightGBM | <ins><strong>0.4270</strong></ins> |
| Pig | 1 | 0.2806 | RKHS | <ins><strong>0.3046</strong></ins> |
| Rice | 32 | <ins><strong>0.6840</strong></ins> | rrBLUP | 0.6730 |
| Sorghum | 59 | <ins><strong>0.2218</strong></ins> | RKHS | 0.2172 |
| Soybean | 2 | 0.4209 | rrBLUP | <ins><strong>0.4409</strong></ins> |
| Wheat | 20 | 0.5723 | RKHS | <ins><strong>0.5873</strong></ins> |

### 4.2 Cross-population transfer learning

The transfer benchmark contains 252 tasks. Each column averages only tasks with finite correlations for every displayed method. Counts in parentheses show included tasks over available tasks. Rice includes held-out RDP1 groups and C7AIR panels. Maize and Arabidopsis include both directions. Human tasks predict expression of three genes in held-out GEUVADIS populations.

| Algorithm | Rice (207/207) | Maize (14/14) | Arabidopsis (14/16) | Human (15/15) |
|---|---:|---:|---:|---:|
| CNN | 0.0827 | 0.3567 | 0.2597 | 0.1021 |
| DNN | 0.1742 | 0.3982 | 0.2779 | 0.0687 |
| ElasticNet | 0.2205 | 0.4463 | 0.3087 | 0.1127 |
| LASSO | 0.2129 | 0.4455 | 0.3230 | 0.1257 |
| Predictotype | <ins><strong>0.3120</strong></ins> | 0.4978 | <ins><strong>0.3927</strong></ins> | 0.1369 |
| RF | 0.2130 | 0.4444 | 0.3538 | 0.1350 |
| RNN | 0.0511 | 0.1832 | 0.1487 | 0.0833 |
| SVR | 0.2502 | 0.5018 | 0.0241 | 0.1298 |
| XGBoost | 0.1693 | 0.3986 | 0.3017 | 0.1241 |
| rrBLUP | 0.2690 | <ins><strong>0.5055</strong></ins> | 0.3907 | <ins><strong>0.1553</strong></ins> |

SVR had two undefined Arabidopsis correlations. On all 16 Arabidopsis tasks, rrBLUP averaged **0.3812** and Predictotype **0.3795**. The small lead on the 14 matched tasks reverses on the full set.

[Matched transfer scores](docs/results/predictotype/transfer.csv) · [Earlier experiments and data sources](EARLIER_EXPERIMENTS.md)

The current organism predictions already include redundancy weighting. Any new association screen should reuse aligned predictions and establish suitable null cutoffs for the relevant organisms and analysis settings.
