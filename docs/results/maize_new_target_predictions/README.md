# Completed Ames-to-NAM and landrace DTA prediction

All chromosome imputations, all 18 individual model fits and both prediction
merge jobs completed. NAM has 3,848 predictions per model on a 62,544-marker
target-compatible panel. Landraces have 3,539 predictions per model on 34,074
markers. Source model training used 1,942 Ames lines and their DTA values.

The raw predictions retain observed=NA for every target. No target phenotype
was read during prediction. After prediction completed, the independently saved
NAM audit table was used for scoring with scripts/evaluate_nam_dta_predictions.R.
All 3,848 predicted lines had finite DTA. A later metadata check identified one IBM-panel line within the workbook NAM label. Primary evaluation now excludes that line, using 3,847 NAM lines. The initial evaluation is preserved as evaluation_metrics_3848_including_IBM.csv. No predictions or settings
were changed in response to those scores.

Random forest has the highest NAM correlation and SVM the lowest NAM RMSE
and MAE. Consult the corrected evaluation_metrics.csv for primary scores. All nine methods underestimate NAM DTA
on average. See predictions/nam/evaluation_metrics.csv.
No landrace prediction accuracy is reported pending measured FT matching.

The source and NAM outcomes derive from the shared Peiffer phenotype resource,
and NAM founders/relatives may occur in the diversity panels. This is
cross-population prediction, not independent field-trial validation.
Exact sample matching does not prove absence of genotype duplicates or aliases.

The landrace imputation pilot was weak (mean site dosage r2 0.2476). Both target
panels apply DR2>=0.8 and target missingness<=0.05 to the frozen source-LD
candidate markers. The marker subset differs between target panels. Models
were refitted on each target-compatible source subset, using fixed settings.
Landrace original archive calls were already imputed with Beagle4. Regional
mask accuracy is not empirical accuracy at previously untyped sites.

Complete genotype panels and per-chromosome quality logs remain under
/share/maize/ntanduk/imputation/Predictotype-new-targets-v1/genomewide.
Blind model predictions are under that directory's predictions subdirectory.
The local archive contains both long and wide predictions, run summaries,
pilot accuracy and source-target matching records. These new predictions have
not been used for GWAS yet.
