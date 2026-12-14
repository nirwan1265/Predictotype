# Romero Navarro landrace predicted-score DTA scans

HPC working directory
/share/maize/ntanduk/imputation/Predictotype-new-targets-v1
Results directory landrace-dta-gwas-v1.

Submitted jobs
- shared design and target marker QC 2776731
- nine-model scan array 2776732, concurrency 50
- combine, gene annotation and published-hit comparison 2776733

Inputs are 3,539 target samples and 34,074 target-compatible prediction markers
before scan-specific MAF>=0.01, missingness<=0.05 and nonconstant-marker QC.
Outcomes are the nine frozen Ames-trained DTA predictions. No measured target FT
values are read and no observed-phenotype GWAS is fabricated. No model retraining
or tuning is performed by these scripts.

All scans use the same target kinship and first three genotype PCs as covariates.
Unlike NAM, no family intercepts are included because no verified NAM-like
family grouping is available for these landrace targets.
The P3D engine estimates the covariance once per outcome, then uses GLS F tests.
Per-scan Bonferroni and BH-FDR are recorded. Primary prediction-score significance
uses a nine-times-marker-count Bonferroni family. Untestable retained markers
remain in its denominator.

Annotation is within +/-25 kb of AGPv4 gene bodies, followed by official v5
gene ID cross-references. SNP coordinates remain AGPv4.
Comparison uses the archived, frozen union of the two user-supplied Romero
Navarro flowering-related gene tables (1,005 legacy IDs). Explicit official
legacy-to-v4/v5 cross-references are used, retaining one-to-many mappings.

The published_comparison output directory will contain
- overlap_summary.csv per model and threshold set
- predicted_primary_published_matches.csv
- within_scan_bonferroni_published_matches.csv
- within_scan_fdr_published_matches.csv
- reference_marker_coverage.csv
- provenance.json and README.md

Direct gene overlaps and proximity-only candidates are distinguished.
Marker coverage within the annotation window is reported for mapped reference
genes. Unmapped and uncovered IDs are flagged instead of being treated as
failed recoveries. Gene-ID overlap is descriptive, with no enrichment p-value
or claim of independent biological replication. The published testcross
phenotypes and environments differ from the source Ames inbred DTA outcome.
No individual-level landrace prediction accuracy can be calculated yet.

Genotype quality remains a limitation: the earlier landrace regional
masked-anchor r2 was 0.2476, and original landrace calls were already imputed.
Target-specific DR2 filtering does not by itself establish empirical untyped-site
accuracy. Prediction-score GWAS is dependent on the genotype-to-prediction step.

All jobs completed successfully. The scan QC retained 30,774 SNPs. Completed output tables are archived under docs/results/landrace_dta_gwas. Five published IDs match primary corrected candidates and seven match the broader within-scan FDR set. No enrichment p-value is calculated.
