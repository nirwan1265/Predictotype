# Run from the prediction repository root. No prediction models are retrained.
source("scripts/maize_regional_gwas.R")

# Explicit completed regional plant-height run; change this for a different run.
model_dir <- path.expand("~/Documents/Research/data/Maize/Ames_Goodman/maize-regional-transfer-15498c727032")
maize_regional_gwas <- run_maize_regional_gwas(model_dir, window_bp=25000L)
maize_regional_gwas$summary
maize_regional_gwas$output_dir
