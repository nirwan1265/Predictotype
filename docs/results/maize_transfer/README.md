# Archived maize regional transfer results

Original prediction run: `maize-regional-transfer-15498c727032`; GWAS run: `maize-regional-gwas-154981518360c`.

- `prediction_summary.csv`: nine models plus source-mean baseline; metrics verified against `target_predictions.csv` (2,070 rows).
- `prediction_design.json`: input region, cohorts and quality filters.
- `gwas_summary.csv`, `design.json`, `target_marker_qc.csv`: association status and design.
- `gene_annotation/*with_v5.csv`: complete candidate/SNP–gene tables with v4 identifiers, v5 cross-references, mapping status and original v4 coordinates. Primary observed tables are empty because no observed-height SNP passed Bonferroni correction.
- `gene_annotation/v5_mapping_provenance.json`: original input paths and SHA256 hashes.
- `LITERATURE.md`: evidence-ranked candidates, paper references and interpretation limits.

Replot from the repository root: `Rscript scripts/plot_maize_transfer.R`. This renders saved results only and does not fit models or run GWAS. PNG/PDF outputs are in `docs/figures/maize_transfer_regional.*`. No Manhattan plot is generated.

Prediction workflow: [regional transfer](../../MAIZE_REGIONAL_TRANSFER.md). Association workflow: [regional GWAS](../../MAIZE_REGIONAL_GWAS.md). Mapping code: [add_maize_v5_gene_ids.py](../../../scripts/add_maize_v5_gene_ids.py).

This is one regional transductive Ames → Goodman comparison, not five splits or whole-genome independent validation. Raw genotypes, trained models and imputation outputs stay outside Git.
