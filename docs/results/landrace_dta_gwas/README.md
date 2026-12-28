# Completed landrace predicted DTA association and reference comparison

All nine scans and the dependent v4/v5 annotation and published-hit comparison
completed successfully. Shared cohort contains 3,539 target samples and
30,774 SNPs after GWAS QC, with genomic kinship and three PC covariates.
Primary correction is Bonferroni across nine times the retained markers.

Five distinct published legacy gene IDs match the primary corrected candidates.
Seven match the broader within-scan BH-FDR sets. Gene ID correspondence is
available for 825 of the 1,005 published IDs in either v4 or v5; 523 have a
scanned marker within 25 kb of at least one mapped gene interval.
These overlap counts are descriptive, not enrichment-test results.

The primary matched IDs are GRMZM2G028046, GRMZM2G179264, GRMZM2G323936,
GRMZM5G896883 and GRMZM2G133308. GRMZM2G179264 corresponds to ZCN8,
Zm00001d010752 in v4 and Zm00001eb353250 in v5.
The marker 8:126885347:A:C is 3,104 bp from this gene and passes primary
correction for LASSO, elastic net and XGBoost. This is the same marker
highlighted in the earlier Goodman and NAM predicted-score scans.

Two of the five matched legacy IDs have ambiguous one-to-many cross-references.
Direct overlap and nearby candidates remain distinguished in the expanded
tables. Numbers of significant SNPs are not numbers of independent loci.
No individual-level landrace flowering-time prediction accuracy is available.
Weak regional imputation validation, previous imputation of source archive
calls, and differences from the published testcross design remain limitations.
Association with genotype-derived scores is dependent on prediction fitting.

The complete association CSVs and shared matrix are on HPC at
/share/maize/ntanduk/imputation/Predictotype-new-targets-v1/landrace-dta-gwas-v1.
The local archive includes scan summaries, v4/v5 annotation and the full
published-reference comparison. primary_matched_genes.csv provides a compact
five-gene view reproducible by scripts/summarize_landrace_published_matches.py.
