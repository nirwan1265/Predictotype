# Completed NAM DTA association scans

All ten scans and the annotation stage completed successfully.
Cohort contains 3,847 NAM lines in 25 families, excluding the IBM-labelled line
in excluded_non_NAM.csv. After target MAF, variance and missingness filtering,
59,713 markers were tested in each scan.

Nine predicted outcomes are corrected as one primary family across nine times
59,713 SNP tests. Observed DTA has its own 59,713-test correction.
Within-scan Bonferroni and BH-FDR are also available.
Counts represent marker tests, not independent loci or validated genes.

The MLM includes family intercepts, genomic kinship and three genotype PCs.
Variance components are fitted once per outcome (P3D), followed by GLS F tests.
Predicted-score association remains dependent on genotype-to-score fitting.
Neither multiple-testing correction nor kinship removes that dependence.

The AGPv4 chromosome 8 marker at 126,885,347, previously highlighted near ZCN8,
passes the nine-scan primary correction for rrBLUP, LASSO, elastic net, random
forest and XGBoost. Observed DTA has P=0.00028858 at this marker and does not
pass genome-wide correction. Gene Zm00001d010752 corresponds to v5
Zm00001eb353250, 3,104 bp from the marker.

Annotation uses the AGPv4 GFF3 with 25-kb windows and official v5 ID
cross-references. Coordinates remain v4. The primary predicted candidate table
contains 452 distinct v4 genes; the observed primary table contains 20.
Their association with a nearby marker is not a causal assignment.

Full association CSVs and shared design remain on the HPC at
/share/maize/ntanduk/imputation/Predictotype-new-targets-v1/nam-dta-gwas-v2
Local copies include summary, design, v4/v5 annotation tables and exact
marker statistics at the ZCN8-associated marker across all ten outcomes.
