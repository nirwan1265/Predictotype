# Run at the start of a fresh R session, before using Keras or Python.
# No packages are installed and no models are trained by this script.
if (!requireNamespace("reticulate", quietly = TRUE) ||
    !requireNamespace("keras3", quietly = TRUE))
  stop('Install R packages first: install.packages(c("reticulate", "keras3"))')
if (reticulate::py_available(initialize = FALSE))
  stop("Python is already initialized. Restart R, then source this script first.")
if (nzchar(Sys.getenv("RETICULATE_PYTHON")))
  stop("RETICULATE_PYTHON overrides environment selection. In a fresh R session, ",
       "unset it with Sys.unsetenv('RETICULATE_PYTHON') if you intend to use Conda.")
reticulate::use_condaenv(Sys.getenv("PREDICTOTYPE_CONDAENV", "predictotype"), required = TRUE)
Sys.setenv(KERAS_BACKEND = "tensorflow")
keras3::use_backend("tensorflow", gpu = FALSE)
print(reticulate::py_config())
message("Keras backend: ", keras3::config_backend())
message("Conda backend ready. No models were fitted.")
