# Additional validation and computational resources

## Existing association controls

The completed P3D scans already include an intercept, three genotype principal
components and a genomic relationship matrix. These adjust broad ancestry and
relatedness within the scanned target cohort. The null covariance is estimated
once per phenotype with rrBLUP, followed by blockwise GLS F tests. They do not
test the independence of prediction training and evaluation.

## Prediction controls proposed for the manuscript

1. Summarize source and target PCA and each target's maximum source kinship.
2. Fit an ancestry baseline using source PCs and source phenotypes. Project target
   genotypes using the source marker centre, scale and PC loadings.
3. Re-evaluate with related groups kept together or exclude source relatives of
   evaluation lines using a documented, justified threshold. Record retained
   sample sizes. A threshold must be chosen after inspecting the kinship scale,
   without optimizing target accuracy.
4. Compare accuracy within target ancestry groups when sample sizes permit.

These are proposed analyses, not completed controls or launched HPC tasks.

## Candidate recovery assessment

Distinguish gene annotation from statistical validation. A large candidate window
and many model scans can intersect biologically plausible genes by chance.

For prospective traits, freeze a literature-derived list of established loci
before reading the new association results. Exclude untestable reference loci
from denominators using the retained marker coverage. Collapse adjacent signals
into LD-supported loci, to avoid counting many SNPs as independent discoveries.
Compare reference-locus ranks, recovery and effect directions across models and
with observed-phenotype GWAS. Assess enrichment using regions matched for marker
coverage, LD and gene density. Report retrospective examples separately.

For prediction-process calibration, shuffle source labels, refit every model,
predict the target and rerun its scan. Preserve the source population structure
in a justified null design. Arbitrarily shuffling final predicted scores alone
does not reproduce the full genotype-to-prediction dependence. This expensive
analysis has not been run. Standard scan FDR is not a substitute.

A candidate with a related lipid annotation is not automatically a validated
grain phosphorus gene. Report annotation evidence and source publications with
their actual trait, experiment and evidence type.

## Resource reporting for the new maize experiments

Five traits, nine individual models, no ensemble. Each prediction task requests
4 CPUs, 48 GB RAM and a 24-hour limit. Up to three fits per trait can run at once.
The wrapper saves GNU time -v output under runs/TRAIT/resources, including maximum
resident set size in kB and process wall time. The adapter separately saves time
spent inside gp_fit under runs/TRAIT/MODEL/fit_runtime.csv. SLURM accounting adds
node and process allocation information. GPU training is not requested.

Report process and fitting times in different columns. Process peak RSS includes
genotype loading and preprocessing. Shared-node load and per-backend threading
can affect elapsed time. This is a descriptive comparison, not a hardware-independent
efficiency claim. All 45 model fits and five dependent scan/annotation jobs completed. The archived resource summaries contain model-specific fitting clocks and whole-process peak memory.

Completed arrays and dependent analysis job IDs are in
docs/results/maize_extension_inputs/submission.tsv.
