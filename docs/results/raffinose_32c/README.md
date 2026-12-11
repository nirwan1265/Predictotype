# Raffinose at 32°C: saved transfer results

207 measured source accessions → 194 AtPoly targets; 43 measured targets used
for evaluation, 151 predicted only. Prediction panel: 82,882 source-QC/LD SNPs.
Source and measured target phenotypes come from the same AraPheno 1910 study.

- `prediction_summary.csv`: nine models and source-mean baseline.
- `target_predictions.csv`: all 1,940 predictions, with unmeasured outcomes NA.
- `measured_target_predictions.csv` and `unmeasured_target_predictions.csv`: separate subsets.
- `gwas_summary.csv`, `gwas_design.json`: six requested score scans, all successful.
- `score_associations.csv.gz`: all 479,514 plotted association rows, no thinning.
- `gene_annotation/`: complete strict and broader gene/SNP tables and annotation provenance.
- `literature_candidate_support.csv`: exact support for the three discussed genes.
- [Literature note](LITERATURE.md): evidence and limitations.
- `provenance.json`: original paths, SHA256 checksums and verification description.

Rebuild from the named local runs using `python scripts/export_raffinose_results.py`.
Render from the archived tables using `Rscript scripts/plot_raffinose_results.R`.
Neither command fits prediction models or runs GWAS. The exporter recomputes
prediction metrics and verifies across-model adjusted p-values and hit counts.
Figures use the supplied 24-point theme and captions in the main README.
Statistical models are grouped under ML in the two-color prediction legend.
Undefined correlations are shown separately below the ranked finite values;
no zero correlations or confidence intervals are invented.
