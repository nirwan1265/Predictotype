# Regional maize positional annotation

AGPv4, 1-based inclusive gene bodies; distance <= 25,000 bp from either boundary. Overlap has distance zero. Nearby genes are not established regulatory targets. No genes outside the requested window are included.

Observed primary hits use within-scan Bonferroni <0.05. Predicted primary hits use Bonferroni over all nine models and scanned SNPs. Broader within-scan Bonferroni and BH tables are separate; these combine model labels, not evidence of independent replication. Each set includes SNPs, expanded SNP–gene rows and unique candidate genes. Empty tables mean no hits at that threshold. Inspect ../summary.csv for failed/skipped scans.

Predicted-score associations are exploratory and circular; they do not independently validate trait biology. Descriptions are copied from the GFF3, often only gene IDs. No functional consequences or literature roles are inferred.
