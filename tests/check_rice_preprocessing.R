# No models or GWAS. Synthetic orientation checks plus local workbook validation.
source("R/preprocessing.R")
source("R/rice.R")

local({
  h <- data.frame(rs = c("Height", "direct", "complement", "palindrome", "empty"),
    alleles = c(NA, "A/G", "T/C", "A/T", "A/G"), chrom = c(NA, 1, 1, 1, 1),
    pos = c(NA, 10, 20, 30, 40), strand = NA, assembly = NA, center = NA,
    protLSID = NA, assayLSID = NA, panelLSID = NA, QCcode = NA,
    s1 = c("50", "AA", "AA", "AA", "--"),
    s2 = c("70", "AG", "AG", "AT", "--"),
    s3 = c("90", "GG", "GG", "TT", "--"),
    s4 = c("NA", "--", "--", "--", "--"), check.names = FALSE)
  r <- .gp_decode_rice(h)
  stopifnot(identical(unname(r$y), c(50, 70, 90, NA_real_)),
    identical(as.numeric(r$X[, "direct"]), c(0, 1, 2, NA_real_)),
    identical(r$X[, "direct"], r$X[, "complement"]),
    identical(r$X[, "direct"], r$X[, "palindrome"]),
    all(is.na(r$X[, "empty"])),
    identical(r$import_qc$orientation,
      c("direct", "complement", "strand_ambiguous_use_listed", "all_missing")))
  bad <- h; bad$s1[2] <- "CC"
  stopifnot(inherits(try(.gp_decode_rice(bad), silent = TRUE), "try-error"))
  bad <- h; bad$s1[1] <- "oops"
  stopifnot(inherits(try(.gp_decode_rice(bad), silent = TRUE), "try-error"))
  bad <- h; names(bad)[13] <- "s1"
  stopifnot(inherits(try(.gp_decode_rice(bad), silent = TRUE), "try-error"))

  file <- Sys.getenv("RICE_C7AIR_FILE",
    "data/Rice_diversity/Rice_diversity_S4 Table.  SNP Genotype Data Matrix .xlsx")
  if (file.exists(file)) {
    rice <- gp_read_rice_c7air(file)
    stopifnot(identical(dim(rice$X), c(544L, 7098L)),
      sum(is.finite(rice$y)) == 189L,
      sum(rice$import_qc$orientation == "complement") == 3070L,
      sum(rice$import_qc$orientation == "all_missing") == 673L,
      all(rice$X[!is.na(rice$X)] %in% 0:2))
    for (seed in 123:127) {
      p <- gp_prepare(rice$X, rice$y, map = rice$map, seed = seed,
        max_missing = 0.2, min_maf = 0.05)
      stopifnot(nrow(p$X_train) == 151L, nrow(p$X_test) == 38L,
        !length(intersect(p$split$train_ids, p$split$test_ids)),
        all(is.finite(p$X_train)), all(is.finite(p$X_test)),
        identical(colnames(p$X_train), colnames(p$X_test)),
        identical(colnames(p$X_train), p$map$marker),
        identical(names(p$y_test), rownames(p$X_test)))
      raw_train <- rice$X[p$split$train_ids, p$preprocessor$markers, drop = FALSE]
      stopifnot(isTRUE(all.equal(colMeans(raw_train, na.rm = TRUE), p$preprocessor$means)))
      cat(sprintf("Seed %d: %d train / %d test; %d usable SNPs\n",
        seed, nrow(p$X_train), nrow(p$X_test), ncol(p$X_train)))
    }
  } else message("Local S4 workbook absent: synthetic checks only.")
})
cat("Rice preprocessing checks passed. No models were fitted.\n")
