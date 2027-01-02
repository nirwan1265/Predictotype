# Matched real-data GBLUP benchmark

Comparison plan recorded before scoring these runs. Include all 353
panel–trait tasks in manuscript/data/benchmark/pooled.csv and all 249 transfer
tasks in docs/results/transfer_compare/prediction.csv after excluding tasks 221, 231 and 233 under the published complete-case rule. Within-panel
models use the original five shuffled folds (seed 123) and genomic inputs.
Transfer models use the original source/target boundaries and aligned
genomic inputs. Train and rank SNPs with source phenotypes only. Assess
prediction on the same measured target rows as Predictotype.

Fit weighted GBLUP and GBLUP with fixed top SNPs using the same definitions as
the selfing study. Weights are one plus the source association statistic
adjusted for three genotype PCs. Fixed markers are the top 1% after source LD
pruning at r² 0.5 and are excluded from the random-effect kernel. Use the same
source mean to impute target missing genotypes.

The primary outcome is Pearson correlation, pooled over held-out individuals
for within-panel prediction and computed per target for transfer. Also report
mean-fold correlation for within-panel tasks. Compare Predictotype minus each
baseline. Report task wins, ties (absolute difference below 1e-8), losses,
mean and median paired differences, and corresponding results by species.
Use a percentile 95% interval with 10,000 bootstrap draws of panel clusters,
keeping all tasks in each sampled cluster. For transfer, keep transfers
sharing source or target panels in the same cluster. Treat GEUVADIS as one
cluster. Report cluster counts, undefined correlations and missing tasks.
Report no interval when there is only one cluster. A pooled difference
does not establish superiority for every species or a gain in GWAS recovery.

## Transfer GWAS follow-up

The task manifest selects the 199 plant transfers with archived measured and
predicted scans for all nine original models. Reuse the saved GBLUP predictions
and the archived target genotype panels. Use the original target filter,
kinship model and Bonferroni threshold. Compare representatives of significant
regions using the original 250 kb window, then count exact representative SNP
matches and matches with target dosage LD r² >= 0.5 within that window.
Report all methods where archived scan statistics are available and aggregate
the four primary models on the shared task set. Merge measured lead positions
within 250 kb on each chromosome for the across-trait region count. The
collapsed count describes distinct regions under that rule.

The selfing bootstrap uses the 15 held-out pairs, preserves all four transfers
per pair, and resamples within sample-size and marker-density strata.
The interval conditions on the original fitted score thresholds and split.
