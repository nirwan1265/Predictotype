\name{gp_tune}
\alias{gp_tune}
\title{Training-Only Hyperparameter Tuning}
\description{Training-Only Hyperparameter Tuning with explicit genotype encoding and sample alignment.}
\usage{
gp_tune (X, y, model, grid = gp_tuning_grid(model), map = NULL, encoding = "dosage012", selection = c("all",
    "gwas"), preprocessing = list(), control = list(), folds = 3L, seed = 123L, groups = NULL)
}
\arguments{
\item{X}{Numeric sample-by-marker matrix with unique sample row names and marker column names. Raw missing values are allowed for preprocessing and tuning.}
\item{y}{Numeric phenotype vector named by sample ID.}
\item{model}{Model name; see Details.}
\item{grid}{Nonempty list of candidate control lists for one model.}
\item{map}{Marker data frame with marker, chromosome and numeric position columns.}
\item{encoding}{Genotype encoding: dosage012, additive101, or binary01.}
\item{selection}{Use all QC-passing markers or training-only GWAS-selected markers.}
\item{preprocessing}{Named list containing missing_codes, max_missing, min_maf, p_threshold and/or n_pcs. Defaults: -9, 0.2, 0, 0.05, 3.}
\item{control}{Named model control list; see Details.}
\item{folds}{Number of inner tuning folds. All candidate folds must succeed for selection.}
\item{seed}{Integer random seed.}
\item{groups}{Optional named group labels. Groups remain together in outer splits and tuning folds.}
}
\details{Models: rrblup, lasso, elastic_net, svm, random_forest, xgboost, gbm, bayesian_ridge, bayesian_lasso, dnn, cnn, rnn, dnn_rnn. Backends are optional suggested packages.
Controls: rrblup has no exposed tuning parameter (variance components are estimated). LASSO: lambda or nfolds (5). Elastic net additionally alpha (0.5). With lambda NULL, glmnet selects lambda.min by internal CV; explicit lambda avoids that additional CV. SVM: cost (1), gamma (1/marker count), epsilon (0.1). Forest: trees (500), mtry (backend default), min_node_size (5). XGBoost/GBM: trees (500), depth (3), learning_rate (0.01). Bayesian models: n_iter (6000), burn_in (1000).
Neural controls: epochs (100), batch_size (32), learning_rate (0.01 by legacy default; use 0.001 to reproduce the published experiments), patience (15), validation_fraction (0.2), verbose (0). DNN/hybrid: hidden_units (256,128,64,32), dropout (0.1), l2 (0.001). RNN: lstm_units (64); hybrid: lstm_units (32). CNN: cnn_filters (32,16,8), cnn_allow_unmapped (FALSE). CNN kernels/strides and dense head are fixed. RNN is a single-timestep LSTM, not recurrence over SNPs.
Tuning minimizes mean inner-fold RMSE and selects the first candidate on ties. QC, imputation and GWAS selection are re-estimated within every tuning fold. Outer test outcomes never select parameters. Internal glmnet CV and neural early stopping use the already prepared inner-training data; their internal scores are not held-out accuracy estimates. Neural models reserve validation samples and are not refit on all training samples. Default grids are small demonstrations, not optimal or exhaustive searches. Bayesian defaults and rrBLUP have singleton grids.
Use gp_fit plus gp_predict when fitted models or deployment predictions are needed. gp_benchmark returns metrics, predictions, split IDs, tuning details and configuration without retaining backend models. Failures remain visible in per_split. Groups define a harder transfer experiment and can create unequal split sizes.}
\value{A list with selected control, candidate scores, fold assignments and training IDs.}
