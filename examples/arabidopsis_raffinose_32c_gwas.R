# Run from the repository root after completing prediction. No model retraining.
source("scripts/arabidopsis_raffinose_32c_gwas.R")
raffinose_32c_model_dir <- Sys.getenv("ATPOLY_RAFFINOSE_32C_MODEL_DIR", unset="")
if (!nzchar(raffinose_32c_model_dir)) {
  if (!exists("raffinose_32c_models") || is.null(raffinose_32c_models$output_dir))
    stop("Set ATPOLY_RAFFINOSE_32C_MODEL_DIR to the saved prediction run, or use the existing raffinose_32c_models object.")
  raffinose_32c_model_dir <- raffinose_32c_models$output_dir
}
raffinose_32c_gwas <- run_raffinose_32c_gwas(raffinose_32c_model_dir)
print(raffinose_32c_gwas$summary)
cat("Saved GWAS results:", raffinose_32c_gwas$output_dir, "\n")
