# Completed 17-trait NAM and landrace batch

The frozen job manifest is `jobs.json`. Preparation is job 2777653 and the
306 model/score-scan worker array is 2777655. Final report job is 2777690.
All 376 Slurm tasks completed with exit code zero. All 306 models fitted.
There are 304 successful score-GWAS scans and two constant-outcome skips,
landrace SACC LASSO and elastic net. All 34 experiments have per-trait and
full-batch primary gene annotations with v5 cross-references.

Input traits, source sample counts, sources and filtering are documented in
`docs/MAIZE_NAM_LANDRACE_TRAIT_BATCH.md`.

Full HPC results are under
`/share/maize/ntanduk/imputation/Predictotype-new-targets-v1/trait_batch_v1`.
The checked numerical reports and primary v5 gene tables are archived in this
directory. The complete scheduler record is `job_accounting.psv`, and the
machine-readable verification summary is `verified_summary.json`.

Useful entry points

- `nam_measured_trait_summary.csv` reports the correlation and RMSE winners
  for the four measured NAM traits. All use 3,847 evaluation lines.
- `evaluation_summary.csv` preserves all 306 model rows. Unmeasured traits
  have n=0 and missing accuracy metrics, rather than fabricated correlations.
- `trait_population_summary.csv` distinguishes model-specific significant SNP
  tests, unique associated SNPs and gene-window candidates across all 34 panels.
- `gene_overlap_summary.csv` reports descriptive NAM/landrace candidate overlap.
- `association_summary.csv` preserves per-model primary, full-batch, within-scan
  Bonferroni and within-scan FDR counts, including skipped outcomes.
- `TRAIT/TARGET/predictions_wide.csv` retains all nine frozen prediction columns.
- `TRAIT/TARGET/gwas/v5` contains primary candidates corrected over nine models
  within that trait/population. The `v5_batch` directory contains primary
  candidates passing the stricter correction across the complete frozen batch.

The batch denominator is 13,295,475 requested marker tests, including the two
skipped scores. Within-scan FDR is not an experiment-wide FDR guarantee. The
primary raw association files and secondary full gene tables remain on HPC.
Gene windows are plus/minus 25 kb around AGPv4 gene bodies. v5 cross-references
retain ambiguity and do not lift SNP coordinates.

Regenerate compact reports with
`python3 scripts/summarize_maize_trait_batch.py`. That script verifies completion,
the unknown-outcome rules and the relationship between per-trait and full-batch
annotation thresholds. No models are fitted and no GWAS is rerun.

The best NAM correlation was 0.713 for DTS with random forest, 0.483 for ear
height with rrBLUP, 0.262 for plant height with rrBLUP and 0.147 for ASI with
rrBLUP. Different models minimized RMSE for some traits. Full measured labels
and original phenotype construction share the limitations documented in the
batch methods note. Unknown grain yields/elements and landrace phenotypes have
no direct accuracy estimate. Candidate gene functions have not been reviewed
across this whole batch, and no biological superiority is inferred from hit counts.

A [focused shared-candidate review](shared_candidate_review/README.md) now covers
GY, SY, SACC, Zn and Fe. It archives the 151 strict-batch shared trait–gene rows,
selected historical symbols, and a literature shortlist that distinguishes
exact maize experiments from pathway hypotheses and ambiguous ID mappings.
