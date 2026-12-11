\name{gp_fit}
\alias{gp_fit}
\title{Genomic Prediction: fit}
\description{Genomic Prediction: fit with explicit genotype encoding and sample alignment.}
\usage{
gp_fit (prepared, model = c("rrblup", "lasso", "elastic_net", "svm", "gbm", "xgboost", "random_forest",
    "bayesian_ridge", "bayesian_lasso", "dnn", "cnn", "rnn", "dnn_rnn"), seed = 123L, control = list(), score = TRUE)
}
\arguments{
\item{prepared}{Prepared split from gp_prepare.}
\item{model}{Model name; see Details.}
\item{seed}{Integer random seed.}
\item{control}{Named model control list; see Details.}
\item{score}{Logical; when FALSE, test outcomes may be missing and metrics is NULL. Predictions are still returned for every test sample. Training outcomes must remain observed.}
}
\details{Models: rrblup, lasso, elastic_net, svm, random_forest, xgboost, gbm, bayesian_ridge, bayesian_lasso, dnn, cnn, rnn, dnn_rnn. Backends are optional suggested packages.
Controls: rrblup has no exposed tuning parameter (variance components are estimated). LASSO: lambda or nfolds (5). Elastic net additionally alpha (0.5). With lambda NULL, glmnet selects lambda.min by internal CV; explicit lambda avoids that additional CV. SVM: cost (1), gamma (1/marker count), epsilon (0.1). Forest: trees (500), mtry (backend default), min_node_size (5). XGBoost/GBM: trees (500), depth (3), learning_rate (0.01). Bayesian models: n_iter (6000), burn_in (1000).
Neural controls: epochs (100), batch_size (32), learning_rate (0.01 by legacy default; use 0.001 to reproduce the published experiments), patience (15), validation_fraction (0.2), verbose (0). DNN/hybrid: hidden_units (256,128,64,32), dropout (0.1), l2 (0.001). RNN: lstm_units (64); hybrid: lstm_units (32). CNN: cnn_filters (32,16,8), cnn_allow_unmapped (FALSE). CNN kernels/strides and dense head are fixed. RNN is a single-timestep LSTM, not recurrence over SNPs.
Tuning minimizes mean inner-fold RMSE and selects the first candidate on ties. QC, imputation and GWAS selection are re-estimated within every tuning fold. Outer test outcomes never select parameters. Internal glmnet CV and neural early stopping use the already prepared inner-training data; their internal scores are not held-out accuracy estimates. Neural models reserve validation samples and are not refit on all training samples. Default grids are small demonstrations, not optimal or exhaustive searches. Bayesian defaults and rrBLUP have singleton grids.
For explicit grouped validation, LASSO/elastic net accept foldid, an integer vector named by every training ID with folds 1..nfolds. Neural models accept validation_ids, a character vector of source training IDs reserved for early stopping. These controls override random inner assignment; callers must construct and verify geographic or family groups. Outer preprocessing and marker selection still precede internal validation.

Use gp_fit plus gp_predict when fitted models or deployment predictions are needed. gp_benchmark returns metrics, predictions, split IDs, tuning details and configuration without retaining backend models. Failures remain visible in per_split. Groups define a harder transfer experiment and can create unequal split sizes.}
\value{A list containing data, preprocessing, split, model or experiment results as appropriate; inspect names() for components.}
