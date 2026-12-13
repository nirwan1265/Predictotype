# Run from the repository root in a fresh R session after backend selection.
# source("scripts/use_conda_backend.R")
# source("examples/wheat_neural_tuning.R")
# 3 models x 5 splits x (2 candidates x 3 tuning folds + 1 final fit) = 105 fits.
# No full-training neural refit: each fit reserves 20% for early stopping.
source("R/preprocessing.R")
source("R/models.R")
source("R/experiments.R")

run_wheat_neural_tuning <- function(baseline_dir = Sys.getenv("WHEAT_BASELINE_DIR",
    "wheat-ml-five-splits-154985db99316")) {
  .gp_require("BGLR")
  .gp_require("keras3")
  seeds <- 123:127
  controls <- list(
    dnn = list(epochs = 100L, patience = 15L, batch_size = 32L),
    cnn = list(epochs = 100L, patience = 15L, batch_size = 32L,
               cnn_allow_unmapped = TRUE),
    rnn = list(epochs = 100L, patience = 15L, batch_size = 32L)
  )
  grids <- list(
    dnn = list(
      list(hidden_units = c(64L, 32L), learning_rate = 0.001, dropout = 0.1, l2 = 0.001),
      list(hidden_units = c(128L, 64L, 32L), learning_rate = 0.0003, dropout = 0.3, l2 = 0.001)),
    cnn = list(
      list(cnn_filters = c(16L, 8L, 4L), learning_rate = 0.001),
      list(cnn_filters = c(32L, 16L, 8L), learning_rate = 0.0003)),
    rnn = list(
      list(lstm_units = 32L, learning_rate = 0.001),
      list(lstm_units = 64L, learning_rate = 0.0003))
  )
  wheat <- gp_load_wheat(1L)
  # Check actual matrices and outcomes, not merely equal random seeds.
  for (i in seq_along(seeds)) {
    file <- file.path(baseline_dir, sprintf("split_%02d_seed_%d", i, seeds[i]), "all_prepared.rds")
    if (!file.exists(file)) stop("Missing baseline: ", file, ". Set WHEAT_BASELINE_DIR.")
    old <- readRDS(file)
    now <- gp_prepare(wheat$X, wheat$y, encoding = wheat$encoding, seed = seeds[i])
    for (field in c("X_train", "X_test", "y_train", "y_test", "markers"))
      if (!identical(old[[field]], now[[field]])) stop("Baseline mismatch: split ", i, ", ", field)
  }
  out <- tempfile("wheat-neural-tuned-", tmpdir = getwd())
  message("Starting up to 105 neural fits. Output: ", out)
  result <- gp_benchmark(wheat$X, wheat$y, encoding = wheat$encoding,
    models = c("dnn", "cnn", "rnn"), seeds = seeds,
    controls = controls, tune = TRUE, grids = grids, folds = 3L,
    output_dir = out)
  # Portable candidate/fold scores supplement the detailed tuning.rds checkpoint.
  scores <- lapply(names(result$tuning), function(key) {
    t <- result$tuning[[key]]
    cbind(outer_split_model = key, selected_candidate = t$best_candidate, t$scores)
  })
  if (length(scores)) utils::write.csv(do.call(rbind, scores),
    file.path(out, "tuning_scores.csv"), row.names = FALSE)
  file.copy(c("R/preprocessing.R", "R/models.R", "R/experiments.R",
    "examples/wheat_neural_tuning.R"), out)
  result$output_dir <- out
  # Descriptive ordering only; test scores do not choose candidate settings.
  print(result$summary[order(result$summary$rmse_mean), ], row.names = FALSE)
  message("Saved results to ", out)
  invisible(result)
}

wheat_neural_tuned <- run_wheat_neural_tuning()
