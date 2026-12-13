# Phosphorus candidate gene tables

- [All 115 directly overlapped genes](DIRECT_GENES.md): complete readable table; direct-overlap support only.
- [All 1,916 genes within ±10 kb](ALL_GENES.md): complete readable table, including nearby-only candidates.
- [Full window-candidate CSV](all_models_candidate_genes.csv): original full-precision gene summary, suitable for Excel or R.
- [Full model–SNP–gene evidence CSV](all_models_significant_snp_genes.csv): exact positions, distances, model support and adjusted p-values.
- [Original direct-gene summary CSV](all_models_overlapping_genes.csv): genes with at least one direct hit; its aggregated model support can also include nearby hits. Use DIRECT_GENES.md for direct-only support.
- [Scan statuses](gwas_summary.csv).

These lists come from 363 distinct SNPs passing Bonferroni correction across nine requested models × 62,187 SNPs. All strict hits are from random forest, SVM or DNN. No biological-role filtering or literature review was performed. A gene's annotation description is not proof of a phosphorus-related function or a causal effect.

The measured-P31 scan completed with **zero Bonferroni-significant SNPs**, so its [gene table](measured_target_snp_genes.csv) is empty. These candidate lists therefore concern predicted scores only. rrBLUP failed; LASSO and elastic net had constant predictions and were not testable. Failed/untestable scans are not zero-hit results.

CSV files are unchanged copies of the recovered annotation outputs. [Source paths and checksums](table_sources.json) identify the exact run. No GWAS or prediction models were rerun.
