# Independent selfing validation

Cluster workspace: `/share/maize/ntanduk/imputation/selfing_independent`.
The `jobs.tsv` file records Slurm IDs. Generator pilot 3185258 completed pair 00.
The comparison pilot uses pair 00, trait A10, and direction 0. The remaining
comparison tasks depend on successful completion of that pilot and generation
of pairs 01–29.

The generator uses a generic MaCS history with a 35-generation split followed by
six generations of selfing. Each pair has 200 or 1,000 individuals per group
and 500 or 1,500 sites per chromosome on five chromosomes. A10 and A50 are
additive traits with nominal pooled heritability 0.6 and typed causal sites.
Both directions are evaluated. Genetic map positions are scaled synthetic coordinates.

The models are Predictotype, the same model with its Major share fixed to zero,
LightGBM and rrBLUP. The cluster snapshot preserves the frozen fitter with an
optional fixed share. Target phenotypes enter only after predictions are saved.
The signed source-supported association score is the larger of the measured
source and predicted target P values for concordant allelic effects.
Original maize simulation events supply model-specific fixed cutoffs for
5% and 10% training mean FDR. The no-Major variant shares Predictotype's cutoff
to isolate the effect of changing the fitted model at a fixed threshold.
The new simulation reports achieved FDR and causal recovery, with no
recalibration on the new pairs. The design evaluates signal traits and does
not estimate null FWER.

## Standalone breeding comparators

Slurm pilot 3197151 gates the remaining simulation transfers (3197152) and
eight-model report (3197153). Real-panel job 3197187 covers rice Seed_width
with AUS held out, both soybean protein splits, both barley heading-date
splits under both water treatments, and BXD chow males to HS males for ALP.

The weighted GBLUP baseline uses mean-normalized weights of one plus the
source marker association statistic after adjusting for three genotype PCs.
The fixed-effect baseline takes the top 1% by that statistic after source LD
pruning at r-squared 0.5, removes those SNPs from the random-effect kernel, and
estimates the fixed and random effects jointly using REML/GLS. BayesR uses the
upstream Fortran implementation at commit c09a7c56303e65cf0f4f02402f20731a3c8ebc,
10,000 iterations with 5,000 burn-in, and source frequencies to score target
dosages. Its training input contains source rows only.

The simulation follow-up preserves the same 15 calibration and 15 evaluation
pairs. The real scans use the historical matching rules for each panel.
