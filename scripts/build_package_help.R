# Regenerate installed help and NAMESPACE from source signatures; no model fitting.
# Run from repository root: Rscript scripts/build_package_help.R
files <- list.files('R', pattern='\\.R$', full.names=TRUE)
e <- new.env(); for (f in files) sys.source(f,e)
exports <- sort(ls(e,pattern='^gp_'))
writeLines(c(paste0('export(',exports,')')), 'NAMESPACE')
dir.create('man',showWarnings=FALSE)
params <- list(
 path='Path to the input file.', invalid_calls='Whether unsupported HapMap calls cause an error or audited marker exclusion.',
 trait='Phenotype column name.', missing_codes='Numeric genotype or phenotype missing sentinels, as applicable.',
 environment='Wheat environment index, 1 through 4.', X='Numeric sample-by-marker matrix with unique sample row names and marker column names. Raw missing values are allowed for preprocessing and tuning.',
 y='Numeric phenotype vector named by sample ID.', train_fraction='Fraction of eligible samples assigned to outer training.',
 seed='Integer random seed.', groups='Optional named group labels. Groups remain together in outer splits and tuning folds.',
 X_train='Raw training genotype matrix.', encoding='Genotype encoding: dosage012, additive101, or binary01.',
 max_missing='Maximum training missing fraction per marker.', min_maf='Minimum training minor allele frequency; use zero for binary01 DArT.',
 preprocessor='Object returned by gp_fit_preprocessor.', y_train='Named training outcomes.', map='Marker data frame with marker, chromosome and numeric position columns.',
 p_threshold='Training GWAS screening p-value threshold.', n_pcs='Number of training GWAS principal components.',
 selection='Use all QC-passing markers or training-only GWAS-selected markers.',
 observed='Observed numeric outcomes.', predicted='Predicted numeric outcomes.', prepared='Prepared split from gp_prepare.',
 model='Model name; see Details.', control='Named model control list; see Details.', models='Unique vector of model names.',
 controls='Named list of control lists, keyed by model.', grid='Nonempty list of candidate control lists for one model.',
 preprocessing='Named list containing missing_codes, max_missing, min_maf, p_threshold and/or n_pcs. Defaults: -9, 0.2, 0, 0.05, 3.',
 folds='Number of inner tuning folds. All candidate folds must succeed for selection.',
 seeds='Unique integer seeds for repeated outer holdouts.', tune='Logical; enable nested tuning before each final model fit. Defaults to FALSE.',
 grids='Named list of candidate grids by model. Missing entries use gp_tuning_grid.',
 output_dir='Optional new output directory for checkpoint CSVs, tuning records and final benchmark.rds. Backend fits are not retained by gp_benchmark.',
 genotype_file='Path to maize HapMap or rice C7AIR S4 workbook.', phenotype_file='Path to TASSEL phenotype table.',
 '...'='Arguments passed to gp_benchmark, including models, seeds, controls, tune, grids and preprocessing.',
 object='Result returned by gp_fit, including its live fitted backend model.')
for(n in exports) {
 f<-get(n,e); usage<-paste(trimws(deparse(args(f),width.cutoff=90), which='right'),collapse='\n')
 usage<-sub('function ',paste0(n,' '),usage,fixed=TRUE); usage<-sub('\nNULL$','',usage)
 title<-switch(n,gp_benchmark='Repeated Genomic Prediction Benchmarks',gp_tune='Training-Only Hyperparameter Tuning',gp_predict='Predict Outcomes for New Genotypes',gp_tuning_grid='Small Default Tuning Grids',paste('Genomic Prediction:',sub('gp_','',n)))
 arguments<-vapply(names(formals(f)),function(a) paste0('\\item{',a,'}{',params[[a]],'}'),character(1))
 details<-if(n %in% c('gp_fit','gp_compare','gp_benchmark','gp_tune','gp_tuning_grid','gp_maize','gp_wheat','gp_rice')) paste0(
 'Models: rrblup, lasso, elastic_net, svm, random_forest, xgboost, gbm, bayesian_ridge, bayesian_lasso, dnn, cnn, rnn, dnn_rnn. Backends are optional suggested packages.\n',
 'Controls: rrblup has no exposed tuning parameter (variance components are estimated). LASSO: lambda or nfolds (5). Elastic net additionally alpha (0.5). With lambda NULL, glmnet selects lambda.min by internal CV; explicit lambda avoids that additional CV. SVM: cost (1), gamma (1/marker count), epsilon (0.1). Forest: trees (500), mtry (backend default), min_node_size (5). XGBoost/GBM: trees (500), depth (3), learning_rate (0.01). Bayesian models: n_iter (6000), burn_in (1000).\n',
 'Neural controls: epochs (100), batch_size (32), learning_rate (0.01 by legacy default; use 0.001 to reproduce the published experiments), patience (15), validation_fraction (0.2), verbose (0). DNN/hybrid: hidden_units (256,128,64,32), dropout (0.1), l2 (0.001). RNN: lstm_units (64); hybrid: lstm_units (32). CNN: cnn_filters (32,16,8), cnn_allow_unmapped (FALSE). CNN kernels/strides and dense head are fixed. RNN is a single-timestep LSTM, not recurrence over SNPs.\n',
 'Tuning minimizes mean inner-fold RMSE and selects the first candidate on ties. QC, imputation and GWAS selection are re-estimated within every tuning fold. Outer test outcomes never select parameters. Internal glmnet CV and neural early stopping use the already prepared inner-training data; their internal scores are not held-out accuracy estimates. Neural models reserve validation samples and are not refit on all training samples. Default grids are small demonstrations, not optimal or exhaustive searches. Bayesian defaults and rrBLUP have singleton grids.\n',
 'Use gp_fit plus gp_predict when fitted models or deployment predictions are needed. gp_benchmark returns metrics, predictions, split IDs, tuning details and configuration without retaining backend models. Failures remain visible in per_split. Groups define a harder transfer experiment and can create unequal split sizes.') else
 'Missing genotypes must be represented by NA or an explicitly documented sentinel. Means and marker QC are learned on training genotypes only. Do not use test outcomes for GWAS selection. Rice import reconciles complementary allele labels and audits ambiguous strands; external-panel harmonization requires additional care.'
 value<-switch(n,gp_metrics='A one-row data frame with n, correlation, rmse and mae.',gp_predict='A numeric vector of predictions named by sample.',gp_tuning_grid='A list of candidate control lists.',gp_tune='A list with selected control, candidate scores, fold assignments and training IDs.',gp_benchmark='A list with summary, per_split, predictions, splits, tuning, settings and session.', 'A list containing data, preprocessing, split, model or experiment results as appropriate; inspect names() for components.')
 writeLines(c(paste0('\\name{',n,'}'),paste0('\\alias{',n,'}'),paste0('\\title{',title,'}'),
  paste0('\\description{',title,' with explicit genotype encoding and sample alignment.}'),
  '\\usage{',usage,'}', '\\arguments{',arguments,'}',paste0('\\details{',details,'}'),paste0('\\value{',value,'}')),
  file.path('man',paste0(n,'.Rd')))
}
