# C7AIR S4 workbook adapter. Source preprocessing.R first; no fitting on source.
# The published genotype letters may be on the complement of the listed alleles.
.gp_decode_rice <- function(h) {
  if (ncol(h) < 12L || !identical(names(h)[1:4], c("rs", "alleles", "chrom", "pos")) ||
      nrow(h) < 2L || is.na(h[[1]][1]) || h[[1]][1] != "Height")
    stop("Expected C7AIR S4 headers and a Height row before the SNP rows.")
  ids <- names(h)[12:ncol(h)]
  raw_y <- trimws(as.character(unlist(h[1, 12:ncol(h)])))
  missing_y <- is.na(raw_y) | raw_y %in% c("", "NA")
  y <- suppressWarnings(as.numeric(raw_y))
  if (any(!missing_y & !is.finite(y))) stop("Unexpected plant-height value.")
  y[missing_y] <- NA_real_
  names(y) <- ids
  h <- h[-1, , drop = FALSE]
  calls <- as.matrix(h[, 12:ncol(h), drop = FALSE])
  X <- matrix(NA_real_, length(ids), nrow(h), dimnames = list(ids, h[[1]]))
  qc <- data.frame(marker = h[[1]], orientation = "", missing_fraction = NA_real_)
  counted <- character(nrow(h))
  for (j in seq_len(nrow(h))) {
    alleles <- strsplit(toupper(h$alleles[j]), "/", fixed = TRUE)[[1]]
    if (length(alleles) != 2L || anyNA(alleles) ||
        !all(alleles %in% c("A", "C", "G", "T")) || alleles[1] == alleles[2])
      stop("Invalid allele metadata at marker ", h[[1]][j])
    z <- toupper(trimws(calls[j, ]))
    missing <- is.na(z) | z %in% c("", "NA", "--")
    observed <- z[!missing]
    if (any(!grepl("^[ACGT]{2}$", observed)))
      stop("Unsupported genotype call at marker ", h[[1]][j])
    bases <- unique(unlist(strsplit(observed, "", fixed = TRUE)))
    direct <- all(bases %in% alleles)
    complement <- all(bases %in% chartr("ACGT", "TGCA", alleles))
    if (!direct && !complement)
      stop("Neither direct nor complementary alleles explain marker ", h[[1]][j])
    qc$orientation[j] <- if (!length(observed)) "all_missing" else if (direct && complement)
      "strand_ambiguous_use_listed" else if (direct) "direct" else "complement"
    # Palindromic A/T and C/G markers have ambiguous physical strand. A fixed
    # listed-allele convention suffices for prediction within this workbook;
    # these dosages must not be merged with external panels without harmonization.
    if (!direct && complement) z <- chartr("ACGT", "TGCA", z)
    X[!missing, j] <- (substr(z[!missing], 1, 1) == alleles[2]) +
      (substr(z[!missing], 2, 2) == alleles[2])
    counted[j] <- alleles[2]
    qc$missing_fraction[j] <- mean(missing)
  }
  X <- .gp_matrix(X, missing_codes = numeric())
  map <- data.frame(marker = h[[1]], chromosome = as.character(h$chrom),
    position = suppressWarnings(as.numeric(h$pos)), counted_allele = counted)
  if (anyNA(map$chromosome) || any(!map$chromosome %in% as.character(1:12)) ||
      any(!is.finite(map$position) | map$position <= 0)) stop("Invalid rice marker map.")
  list(X = X, y = y, map = map, encoding = "dosage012", import_qc = qc,
    trait = "plant_height", units = "cm", already_imputed = FALSE)
}

gp_read_rice_c7air <- function(path) {
  .gp_require("readxl")
  h <- as.data.frame(readxl::read_excel(path, sheet = 1, skip = 1,
    col_types = "text", .name_repair = "minimal"), check.names = FALSE)
  result <- .gp_decode_rice(h)
  result$source_file <- normalizePath(path, mustWork = TRUE)
  result$source_md5 <- unname(tools::md5sum(path))
  result
}
