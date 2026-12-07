# User-run checks only: no model fitting, GWAS, or optional packages required.
# From repository root: Rscript tests/check_preprocessing.R
source("R/preprocessing.R")
source("R/models.R")

X <- cbind(variable = c(0, 0, 2, -9), constant = c(2, 2, 2, 2),
           absent = c(-9, -9, -9, -9))
rownames(X) <- paste0("s", 1:4)
p <- gp_fit_preprocessor(X, max_missing = 0.5)
stopifnot(identical(p$markers, "variable"), isTRUE(all.equal(unname(p$means), 2/3)))
test <- matrix(c(-9, 2), ncol = 1, dimnames = list(c("t1", "t2"), "variable"))
imputed <- gp_apply_preprocessor(test, p)
stopifnot(imputed[1, 1] == 2/3, imputed[2, 1] == 2)
stopifnot(all(gp_apply_preprocessor(X, p)[1:3, 1] == c(0, 0, 2)))
# A test genotype must not influence the fitted mean or rescue a constant marker.
stopifnot(!"constant" %in% p$markers, !"absent" %in% p$markers)
bad <- try(gp_apply_preprocessor(test[, FALSE, drop = FALSE], p), silent = TRUE)
stopifnot(inherits(bad, "try-error"))

X2 <- matrix(rep(c(0, 1, 2), 20), nrow = 20,
              dimnames = list(paste0("s", 1:20), paste0("m", 1:3)))
y <- stats::setNames(seq_len(20), rev(rownames(X2)))
y["s1"] <- NA
set.seed(987); before <- .Random.seed
s <- gp_split(X2, y, seed = 42)
stopifnot(identical(before, .Random.seed), !length(intersect(s$train_ids, s$test_ids)),
          !"s1" %in% c(s$train_ids, s$test_ids),
          identical(s$y_train, y[s$train_ids]),
          identical(s$train_ids, gp_split(X2, y, seed = 42)$train_ids))
groups <- stats::setNames(rep(letters[1:5], each = 4), rownames(X2))
g <- gp_split(X2, y, seed = 42, groups = groups)
stopifnot(!length(intersect(groups[g$train_ids], groups[g$test_ids])))

# Minimal HapMap fixture verifies allele orientation, IUPAC, and missing calls.
h <- tempfile(fileext = ".hmp.txt")
writeLines(c(paste(c("rs#", "alleles", "chrom", "pos", "strand", "assembly#",
  "center", "protLSID", "assayLSID", "panel", "QCcode", "a", "b", "c", "d"), collapse = "\t"),
  paste(c("m1", "A/C", "1", "10", "+", rep("NA", 6), "AA", "M", "CC", "NN"), collapse = "\t")), h)
hm <- gp_read_hapmap(h)
stopifnot(identical(as.numeric(hm$X[, 1]), c(0, 1, 2, NA_real_)))
# Inconsistent metadata must not be silently recoded to reference or missing.
cat(paste(c("m2", "G/T", "1", "20", "+", rep("NA", 6), "GG", "CC", "GG", "NN"),
          collapse = "\t"), "\n", file = h, append = TRUE, sep = "")
strict <- try(gp_read_hapmap(h), silent = TRUE)
stopifnot(inherits(strict, "try-error"))
filtered <- suppressWarnings(gp_read_hapmap(h, invalid_calls = "drop_marker"))
stopifnot(identical(colnames(filtered$X), "m1"), identical(filtered$map$marker, "m1"),
          identical(filtered$dropped_markers, "m2"),
          filtered$import_qc$invalid_calls == 1L,
          filtered$import_qc$examples == "CC",
          identical(filtered$X, hm$X))
unlink(h)
cat("Preprocessing checks passed. No models were fitted.\n")
