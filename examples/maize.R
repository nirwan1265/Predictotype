# Run from this repository's root. This file DOES train models when sourced.
# Install rrBLUP first; glmnet is optional for the second model.
source("R/preprocessing.R")
source("R/models.R")

data_dir <- Sys.getenv("MAIZE_DATA_DIR", unset = "../bioana-testdata/maize_tassel")
maize <- gp_read_hapmap(file.path(data_dir, "mdp_genotype.hmp.txt"),
                        invalid_calls = "drop_marker")
print(table(maize$import_qc$reason))
y <- gp_read_tassel_traits(file.path(data_dir, "mdp_traits.txt"), trait = "dpoll")

# Same seed and eligible sample IDs => identical outer split in both comparisons.
all_snps <- gp_prepare(maize$X, y, map = maize$map, selection = "all",
                       encoding = maize$encoding, seed = 123, min_maf = 0.05)
print(table(all_snps$preprocessor$qc$reason))
print(all_snps$split[c("train_ids", "test_ids")])
baseline <- gp_compare(all_snps, models = c("rrblup", "lasso"))
print(baseline$metrics)

# GWAS runs ONLY on the outer training samples; test outcomes never enter it.
# This stops if no marker passes. Do not loosen the threshold based on test accuracy.
gwas_snps <- gp_prepare(maize$X, y, map = maize$map, selection = "gwas",
                        encoding = maize$encoding, seed = 123, min_maf = 0.05,
                        p_threshold = 0.05, n_pcs = 3)
stopifnot(identical(all_snps$split, gwas_snps$split))
filtered <- gp_compare(gwas_snps, models = c("rrblup", "lasso"))
print(filtered$metrics)

# Optional, after installing/configuring keras3:
# neural <- gp_compare(gwas_snps, c("dnn", "cnn", "rnn", "dnn_rnn"),
#   controls = list(dnn = list(epochs = 50L, learning_rate = 0.001),
#                   cnn = list(epochs = 50L, learning_rate = 0.001)))
# print(neural$metrics)

# Use a new directory per experiment; do not overwrite prior results.
out <- tempfile("maize-run-", tmpdir = getwd())
dir.create(out)
utils::write.csv(maize$import_qc, file.path(out, "hapmap_import_qc.csv"), row.names = FALSE)
saveRDS(list(all = all_snps, selected = gwas_snps), file.path(out, "preprocessing.rds"))
saveRDS(list(all = baseline, selected = filtered), file.path(out, "classical_models.rds"))
utils::write.csv(rbind(cbind(selection = "all", baseline$metrics),
                       cbind(selection = "gwas", filtered$metrics)),
                 file.path(out, "metrics.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
message("Saved results to ", out)
