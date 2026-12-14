# NAM predicted-score DTA association scans

HPC directory
/share/maize/ntanduk/imputation/Predictotype-new-targets-v1/nam-dta-gwas-v2

Preparation job 2776540 completed. Scan array 2776541 completed all nine predicted
outcomes and observed DTA as the tenth outcome. Array concurrency is 50, allowing
all ten scans to run simultaneously. Dependent job 2776542 completed, combining summaries and producing annotations,
annotates positional candidates within 25 kb using AGPv4 GFF3, and adds v5
gene cross-references using the official mapping table. Coordinates stay v4.

Input prediction panel contains 3,848 lines and 62,544 target-compatible source markers
before target GWAS MAF/missingness/variance QC. One line has metadata population IBM and is excluded before GWAS, leaving 3,847 NAM lines across 25 recorded families. The excluded row is saved in excluded_non_NAM.csv. All scans share the same retained
marker set, kinship and covariates. The fixed design includes family intercepts
and the first three genotype PCs, with rank-redundant columns removed.
NAM family control is additional to the kinship/PC controls used in the earlier
Goodman scans. This reduces between-family differences being mistaken for
within-family association. It is not full family-specific QTL-effect mapping.

The P3D implementation estimates covariance once per outcome using rrBLUP,
then uses blockwise GLS F tests. Per-scan Bonferroni and BH-FDR are saved.
Primary predicted significance applies Bonferroni over nine scans times retained
markers. The observed phenotype has a separate scan correction.
Significant SNPs may be linked and do not represent independent loci.

These are exploratory analyses of genotype-derived predicted scores.
Population correction and multiplicity correction do not establish independent
causal genetic validation. Published gene or locus concordance is one reference
comparison, and does not measure individual phenotype prediction accuracy.


The initial shared design 2776504 included the one IBM-labelled line in the
workbook NAM category. Its scan array 2776505 and dependent annotation job
2776506 were cancelled during the cohort check. The original run directory is
preserved. The v2 jobs use the frozen prediction values on the corrected cohort.

All corrected v2 jobs completed. Retained scan panel contains 59,713 markers. Results are archived under docs/results/nam_dta_gwas.
