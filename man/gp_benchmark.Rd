\name{gp_benchmark}
\alias{gp_benchmark}
\title{Repeated Genomic Prediction Benchmarks}
\description{Repeated Genomic Prediction Benchmarks with explicit genotype encoding and sample alignment.}
\usage{
gp_benchmark (X, y, map = NULL, encoding = "dosage012", models = c("rrblup", "elastic_net", "random_forest",
    "xgboost", "svm"), seeds = 123:127, train_fraction = 0.8, selection = c("all", "gwas"),
    preprocessing = list(), controls = list(), tune = FALSE, grids = list(), folds = 3L, groups = NULL,
    output_dir = NULL, ensemble = FALSE, ensemble_folds = 5L)
}
\arguments{
\item{X}{Numeric sample-by-marker matrix with unique sample row names and marker column names. Raw missing values are allowed for preprocessing and tuning.}
\item{y}{Numeric phenotype vector named by sample ID.}
\item{map}{Marker data frame with marker, chromosome and numeric position columns.}
\item{encoding}{Genotype encoding: dosage012, additive101, or binary01.}
\item{models}{Unique vector of model names.}
\item{seeds}{Unique integer seeds for repeated outer holdouts.}
\item{train_fraction}{Fraction of eligible samples assigned to outer training.}
\item{selection}{Use all QC-passing markers or training-only GWAS-selected markers.}
\item{preprocessing}{Named list containing missing_codes, max_missing, min_maf, p_threshold and/or n_pcs. Defaults: -9, 0.2, 0, 0.05, 3.}
\item{controls}{Named list of control lists, keyed by model.}
\item{tune}{Logical; enable nested tuning before each final model fit. Defaults to FALSE.}
\item{grids}{Named list of candidate grids by model. Missing entries use gp_tuning_grid.}
\item{folds}{Number of inner tuning folds. All candidate folds must succeed for selection.}
\item{groups}{Optional named group labels. Groups remain together in outer splits and tuning folds.}
\item{ensemble}{Enable a single constrained stack of two to nine models. Each outer training set supplies its own out-of-fold predictions. Tuning, when requested, repeats inside each stacking fold.}
\item{ensemble_folds}{Number of stacking folds. Named groups stay together.}
\item{output_dir}{Optional new output directory for checkpoint CSVs, tuning records and final benchmark.rds. Backend fits are not retained by gp_benchmark.}
}
\details{Models: rrblup, lasso, elastic_net, svm, random_forest, xgboost, gbm, bayesian_ridge, bayesian_lasso, dnn, cnn, rnn, dnn_rnn. Backends are optional suggested packages.
Controls: rrblup has no exposed tuning parameter (variance components are estimated). LASSO: lambda or nfolds (5). Elastic net additionally alpha (0.5). With lambda NULL, glmnet selects lambda.min by internal CV; explicit lambda avoids that additional CV. SVM: cost (1), gamma (1/marker count), epsilon (0.1). Forest: trees (500), mtry (backend default), min_node_size (5). XGBoost/GBM: trees (500), depth (3), learning_rate (0.01). Bayesian models: n_iter (6000), burn_in (1000).
Neural controls: epochs (100), batch_size (32), learning_rate (0.01 by legacy default; use 0.001 to reproduce the published experiments), patience (15), validation_fraction (0.2), verbose (0). DNN/hybrid: hidden_units (256,128,64,32), dropout (0.1), l2 (0.001). RNN: lstm_units (64); hybrid: lstm_units (32). CNN: cnn_filters (32,16,8), cnn_allow_unmapped (FALSE). CNN kernels/strides and dense head are fixed. RNN is a single-timestep LSTM, not recurrence over SNPs.
Tuning minimizes mean inner-fold RMSE and selects the first candidate on ties. QC, imputation and GWAS selection are re-estimated within every tuning fold. Outer test outcomes never select parameters. Internal glmnet CV and neural early stopping use the already prepared inner-training data; their internal scores are not held-out accuracy estimates. Neural models reserve validation samples and are not refit on all training samples. Default grids are small demonstrations, not optimal or exhaustive searches. Bayesian defaults and rrBLUP have singleton grids.
Use gp_fit plus gp_predict when fitted models or deployment predictions are needed. gp_benchmark returns metrics, predictions, split IDs, tuning details and configuration without retaining backend models. Failures remain visible in per_split. Groups define a harder transfer experiment and can create unequal split sizes.}
\value{A list with summary, per_split, predictions, splits, tuning, ensembles (weights, predictions, fold IDs and out-of-fold matrices), settings and session.}
