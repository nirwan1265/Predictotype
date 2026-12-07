# Run from this repository's root. This file DOES train models when sourced.
# Install BGLR and rrBLUP first; glmnet is optional for LASSO.
source("R/preprocessing.R")
source("R/models.R")

wheat <- gp_load_wheat(environment = 1)
prepared <- gp_prepare(wheat$X, wheat$y, encoding = wheat$encoding,
                        selection = "all", seed = 123, min_maf = 0)
comparison <- gp_compare(prepared, c("rrblup", "lasso"))
print(comparison$metrics)
# Optional: gp_fit(prepared, "dnn", control = list(learning_rate = 0.001))
# Wheat is already imputed. No invented marker map or SNP-GWAS is used here.
out <- tempfile("wheat-run-", tmpdir = getwd())
dir.create(out)
saveRDS(list(prepared = prepared, comparison = comparison), file.path(out, "results.rds"))
utils::write.csv(comparison$metrics, file.path(out, "metrics.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
message("Saved results to ", out)
