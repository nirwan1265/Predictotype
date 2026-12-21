# Predictotype benchmark and simulation record

[Project overview](../README.md) · [Run Predictotype](../scripts/m16/README.md)

## Which results include RW?

| Experiment | Model label | What was evaluated |
|---|---|---|
| Within-population, five folds | `WeightedM16` | Predictotype |
| Transfer fitter | `M16` in the fit output | Same model trained on the source population |
| Independent maize simulation | `M16_AdaptiveMajor_LD_RW` | Same predictor, followed by a GWAS on predicted target phenotypes |
| Source-supported simulation | `M16_AdaptiveMajor_LD_RW_support` | Same predictions, with source evidence and a separately calibrated cutoff |

These labels are specific to these experiments. In the [earlier pilot](results/redundant16/summary.csv), `M16` meant the **unweighted** control and `Weighted` meant RW. Check the fit provenance before reusing earlier predictions.

**Rerun guidance.** The 353 matched comparisons already include RW. To add the Predictotype model to an older experiment, fit only the missing model using the original split. To change the GWAS rule, reuse existing predictions or saved association statistics. An aggregate correlation table alone cannot reproduce a GWAS. Real-data calibration requires appropriate null scans for the population and analysis pipeline.

## What changed with redundancy weighting?

In the [paired pilot](results/redundant16/summary.csv), mean transfer correlation changed from 0.32245 to 0.32350. The weighted version recovered 33 regions versus 31, with 23 versus 25 unmatched leads. Both had zero null scans with discoveries. Only three independent population pairs contributed to these 12 transfers. The pilot informed model selection. It cannot establish that RW generally reduces false positives.

In the larger experiment, **all three Predictotype screens used RW**. The decrease from 27,217 to 11,889 unmatched leads therefore measures the change in the downstream GWAS procedure.

## Within-population evaluation

Each quantitative panel–trait combination contributes once. The 353 matched combinations exclude the overlapping EZ_rice panel. Different traits may share individuals. These rows do not represent 353 independent populations.

Five shuffled outer folds (seed 123) hold out each individual once. The M16 fitter receives only training outcomes. The comparison uses seven component algorithms evaluated separately on the same held-out folds. All eight methods have 353 paired correlations.

- **Pooled r** concatenates the five out-of-fold prediction vectors for a trait and computes one Pearson correlation with the corresponding measurements.
- **Mean-fold r** takes the unweighted mean of five within-fold correlations for that trait. It is less sensitive to shifts in the level of predictions between folds. Both metrics are then averaged equally over panel–trait combinations.

The [main comparison](../README.md#organisms) ranks Predictotype alongside those seven components. Ranks and wins in the summary files use only these eight methods.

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
| Predictotype + support | 4.91% | 11,259 | 11,889 | 17.96% | 48.64% |
| Measured source alone | 4.95% | 10,707 | 12,447 | 18.33% | 46.24% |

- **Null FWER** is the fraction of all-noise scans with any discovery. For supported Predictotype it was 7.01%, 4.24% and 3.47% at the three split times. The overall 4.91% does not guarantee 5% in every setting.
- **Recovered** counts leads matched to the nearest unclaimed causal site within 250 kb on the same chromosome after greedy 250 kb clumping. Lead order follows increasing score. Counts sum across scans. A linked marker can be associated without being causal. Unmatched leads are operational false positives under this distance rule.
- **Exact** counts significant causal SNPs before clumping in visible-site scenarios only. Supported Predictotype recovered 9,119 such SNP occurrences. Regional counts also include masked runs.
- **Mean regional FDR** averages unmatched fractions over signal scans, assigning zero to scans with no calls. **Pooled precision** divides total recovered regions by total calls. They use different weighting and need not sum to one.

The population pairs were new for the prediction comparison. The correction was developed on these simulations and evaluated by grouped cross-fitting. Its performance on fresh populations, different causal architectures and real traits remains uncertain. The published summaries support descriptive comparisons only.

## Rebuilding the simulation tables

Run [simulation_tables.py](../scripts/m16/simulation_tables.py) with Python, pandas and NumPy. Arguments in order are the Predictotype experiment metrics CSV, the component experiment metrics CSV, the calibrated scan CSV and an output directory. The first two files are the archived per-scan metrics, with Bonferroni and top-ten rows paired by genome, trait design, direction and model. The third file comes from [report.py](../scripts/m16/report.py). These raw archives remain on the cluster.

The public signal CSVs show one row per model and combination of six settings. Each row averages 30 independent genome pairs. H2 is broad-sense heritability, split is generations since separation, planned is the causal count, and source 0 and 1 indicate A and B. A, AD and AE denote additive, additive with dominance and additive with pairwise interactions. Regions and unmatched leads are means per scan under Bonferroni. The null CSVs give the fraction of noise-only scans with any significant lead. For those controls the planned count determines the matching marker mask only.
