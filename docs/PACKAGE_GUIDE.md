# predictotype: installable genomic prediction workflows

New users: follow the [getting-started guide](GETTING_STARTED.md) for installation,
Conda, a one-fit trial and fully worked custom-data formatting.

Install from the repository (the repository name does not need to match the R package name):

```r
install.packages("remotes")
remotes::install_github("nirwan1265/Phentype-Prediction-using-ML-DL",
                        dependencies = NA, build_vignettes = FALSE)
library(predictotype)
```

Only base/recommended R packages are required to load predictotype. Install the
backends you intend to run:

```r
install.packages(c("rrBLUP", "glmnet", "ranger", "xgboost", "e1071"))
# Dataset readers:
install.packages(c("BGLR", "readxl"))
# Neural models: use an already configured keras3 backend, or configure once
# in a fresh R session following https://keras3.posit.co/:
# install.packages("keras3")
# keras3::install_keras()
```

For neural models, see the [Conda/reticulate setup guide](PYTHON_SETUP.md).
It provides an environment recipe and fresh-session backend selection.

## Dataset experiment functions

These calls fit models. Run them yourself when ready. Defaults are five seeds
123:127, 80/20 repeated holdouts, and rrBLUP, elastic net, random forest, XGBoost
and radial SVR. No data download runs automatically. Maize/rice default to MAF
0.05; wheat binary DArT uses zero. All use training missingness <=0.2.

```r
rice <- gp_rice(
  "data/Rice_diversity/Rice_diversity_S4 Table.  SNP Genotype Data Matrix .xlsx",
  output_dir = "rice-package-run")
wheat <- gp_wheat(environment = 1, output_dir = "wheat-package-run")
maize <- gp_maize("/path/mdp_genotype.hmp.txt", "/path/mdp_traits.txt",
                  trait = "dpoll", output_dir = "maize-package-run")
rice$summary
```

Every call needs a new output directory. The returned object contains summary,
per_split, predictions, splits, tuning and settings. Files include summary.csv,
per_split_metrics.csv, test_predictions.csv, tuning.rds and benchmark.rds.
Intermediate scores are checkpointed after each model. Failed fits remain
explicit rows. Preparation errors stop the experiment. Model objects are not
retained by this runner; use gp_fit for a reusable fitted model.

## Parameters and training-only tuning

Set `controls` for fixed parameters. Set `tune = TRUE` to compare candidate
control lists by mean inner-fold RMSE. Candidate values override fixed controls.
Every outer split gets its own tuning; there is no test-set-based selection.
The same API works with gp_rice, gp_maize, gp_wheat and gp_benchmark.

```r
rice_tuned <- gp_rice(
  "data/Rice_diversity/Rice_diversity_S4 Table.  SNP Genotype Data Matrix .xlsx",
  models = c("rrblup", "elastic_net", "random_forest", "xgboost", "svm"),
  tune = TRUE, folds = 3,
  controls = list(random_forest = list(trees = 500),
                  xgboost = list(trees = 500, learning_rate = 0.01)),
  grids = list(
    elastic_net = list(list(alpha = 0.1, lambda = 0.1),
                       list(alpha = 0.5, lambda = 0.1),
                       list(alpha = 0.9, lambda = 1)),
    random_forest = list(list(min_node_size = 3), list(min_node_size = 10)),
    xgboost = list(list(depth = 2), list(depth = 4)),
    svm = list(list(cost = 1), list(cost = 10))
  ), output_dir = "rice-tuned-run")
rice_tuned$tuning[["1_elastic_net"]]$scores
```

These are example grids, not recommendations for optimum values. Lambda is in
the units of the model's outcome; choose its range within training data. Without
an explicit lambda, glmnet runs an additional internal CV for lambda.min. The
preprocessing for that additional CV is shared from its containing training
partition. Neural early stopping similarly uses that partition's preprocessing.
Neither internal score is reported as independent test accuracy.

Each tuning fold refits QC/imputation and optional GWAS on that fold's training
samples. Groups, when supplied as sample-named labels, remain together in outer
splits and inner folds. All folds must succeed for a candidate to be eligible;
mean RMSE ties choose the first candidate. If all candidates fail, the outer
model is recorded as failed. No silent retry or use of outer test outcomes.

rrBLUP estimates variance components directly and has a singleton grid: it is
not artificially tuned. Default Bayesian grids are also singletons. See
`gp_tuning_grid("svm")` and `?gp_fit` for the supported controls and defaults.

## Neural experiments

Use explicit learning_rate=0.001 to match the earlier benchmarks. The legacy
shared gp_fit default is 0.01, retained for compatibility. These calls perform
many fits if tuning is enabled:

```r
nn_controls <- list(
  dnn = list(learning_rate = 0.001, epochs = 100, batch_size = 32),
  cnn = list(learning_rate = 0.001, epochs = 100, batch_size = 32),
  rnn = list(learning_rate = 0.001, epochs = 100, batch_size = 32)
)
rice_nn <- gp_rice(
  "data/Rice_diversity/Rice_diversity_S4 Table.  SNP Genotype Data Matrix .xlsx",
  models = c("rrblup", "dnn", "cnn", "rnn"), controls = nn_controls,
  tune = TRUE, folds = 3,
  grids = list(
    dnn = list(list(hidden_units = c(64, 32), dropout = 0.1),
               list(hidden_units = c(128, 64, 32), dropout = 0.2)),
    cnn = list(list(cnn_filters = c(16, 8, 4)), list(cnn_filters = c(32, 16, 8))),
    rnn = list(list(lstm_units = 32), list(lstm_units = 64))
  ), output_dir = "rice-neural-tuned-run")
```

Maize has a genomic map too. Wheat CNN requires explicitly setting
`cnn_allow_unmapped=TRUE` in its control list; it then uses column-order
convolution. RNN remains a one-step LSTM. Neural fits reserve 20% of their
training partition for early stopping and do not refit on the complete
partition. Nested tuning is more expensive than the published fixed-setting
experiments; it produces new results, not replacements for those archived scores.

## Other datasets and predictions

```r
# X: numeric samples x markers, with unique row and column names.
# y: numeric outcomes named by sample ID. Missing genotypes are NA.
# result <- gp_benchmark(X, y, encoding = "dosage012", tune = TRUE)

# One fitted model, retaining the backend object:
# prepared <- gp_prepare(X, y, seed = 123)
# fit <- gp_fit(prepared, "svm", control = list(cost = 10, gamma = 0.001))
# new_predictions <- gp_predict(fit, new_genotypes)
```

For native model persistence, follow backend requirements: Keras models should
be saved with keras3::save_model and XGBoost models with xgboost::xgb.save;
keep the accompanying preprocessing/scaling metadata. Do not assume RDS alone
safely serializes Python or external-pointer objects.

This is GitHub release 0.1.0, not a CRAN release. Model backends retain their own
licenses and citations. Help pages are installed for every exported function.
