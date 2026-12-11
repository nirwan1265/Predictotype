# Cauline-leaf-number predicted-score GWAS: positional annotation

Strict across-model set: 49 distinct SNPs; 26 directly overlapped genes; 341 genes within the window.

Primary threshold: saved across-model Bonferroni p < 0.05. The broader within-model significant set is saved separately. Empty tables mean no hits at that threshold, not failed prediction.

Gene-body window: ±10000 bp. Coordinates assume TAIR10, 1-based inclusive. The same GFF3 and annotation engine are used as for density and δ13C. Nearest genes outside the window are explicitly labelled; nearby genes are not established regulatory targets.

Files: all_models_significant_snps.csv (distinct SNPs), all_models_significant_snp_genes.csv (expanded model–SNP–gene rows), all_models_overlapping_genes.csv (direct overlaps), all_models_candidate_genes.csv (window candidates), per_model_significant_snp_genes.csv (broader threshold), model_shared_snps.csv (pairwise support), gwas_summary.csv and provenance.json.

These are genotype-derived score associations, not independent measured-trait discoveries. No allele consequences, literature validation, enrichment or causal gene assignments are performed automatically. Input hashes are in provenance.json.
