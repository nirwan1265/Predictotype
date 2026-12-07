# Source-only functions: loading this file never runs analysis.

.gp_require <- function(package) {
  if (!requireNamespace(package, quietly = TRUE))
    stop("Install the optional package '", package, "' first.")
}

.gp_seed <- function(seed, code) {
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (had) assign(".Random.seed", old, envir = .GlobalEnv) else
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv))
  set.seed(seed)
  force(code)
}

.gp_matrix <- function(X, missing_codes = -9) {
  X <- as.matrix(X)
  if (!is.numeric(X) || !nrow(X) || !ncol(X))
    stop("X must be a nonempty numeric sample-by-marker matrix.")
  for (ids in list(rownames(X), colnames(X))) {
    if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
      stop("Unique, nonempty sample row names and marker column names are required.")
  }
  X[X %in% missing_codes] <- NA_real_
  if (any(is.infinite(X))) stop("Infinite genotype values are invalid.")
  X
}

# Read biallelic nucleotide HapMap, including two-letter and IUPAC calls.
# Dosage counts the SECOND listed allele; this is not necessarily a reference allele.
gp_read_hapmap <- function(path, invalid_calls = c("error", "drop_marker")) {
  invalid_calls <- match.arg(invalid_calls)
  h <- utils::read.delim(path, check.names = FALSE, colClasses = "character",
                        quote = "", comment.char = "")
  if (ncol(h) < 12L || !all(c("alleles", "chrom", "pos") %in% names(h)))
    stop("Expected HapMap metadata followed by sample columns.")
  alleles <- strsplit(toupper(h$alleles), "/", fixed = TRUE)
  keep <- vapply(alleles, function(a) length(a) == 2L &&
    all(a %in% c("A", "C", "G", "T")) && a[1] != a[2], logical(1))
  dropped <- h[[1]][!keep]
  import_qc <- data.frame(marker = dropped, reason = rep("unsupported_allele_metadata", length(dropped)),
                         invalid_calls = rep(NA_integer_, length(dropped)),
                         examples = rep("", length(dropped)), stringsAsFactors = FALSE)
  h <- h[keep, , drop = FALSE]; alleles <- alleles[keep]
  if (!nrow(h)) stop("No biallelic nucleotide markers remain.")
  calls <- as.matrix(h[, -(1:11), drop = FALSE])
  X <- matrix(NA_real_, ncol(calls), nrow(calls),
              dimnames = list(colnames(calls), h[[1]]))
  iupac <- c(A = "AA", C = "CC", G = "GG", T = "TT", R = "AG",
             Y = "CT", S = "CG", W = "AT", K = "GT", M = "AC")
  valid_marker <- rep(TRUE, nrow(calls))
  for (j in seq_len(nrow(calls))) {
    z <- toupper(calls[j, ])
    one <- !is.na(z) & z %in% names(iupac)
    z[one] <- unname(iupac[z[one]])
    missing <- is.na(z) | z %in% c("", "N", "NN", "NA", "?", "??", "-", "--", "./.")
    a <- substr(z, 1, 1); b <- substr(z, 2, 2)
    valid <- !missing & nchar(z) == 2L & a %in% alleles[[j]] & b %in% alleles[[j]]
    bad <- !missing & !valid
    if (any(bad)) {
      examples <- paste(unique(calls[j, bad]), collapse = ", ")
      if (invalid_calls == "error") stop("Unsupported genotype call at marker ", h[[1]][j],
        " (declared alleles ", h$alleles[j], "; observed ", examples,
        "). Use invalid_calls='drop_marker' to exclude and audit this marker.")
      valid_marker[j] <- FALSE
      import_qc <- rbind(import_qc, data.frame(marker = h[[1]][j],
        reason = "call_inconsistent_with_declared_alleles", invalid_calls = sum(bad),
        examples = examples, stringsAsFactors = FALSE))
      next
    }
    X[valid, j] <- (a[valid] == alleles[[j]][2]) + (b[valid] == alleles[[j]][2])
  }
  if (!any(valid_marker)) stop("No valid markers remain after HapMap import checks.")
  X <- .gp_matrix(X[, valid_marker, drop = FALSE], numeric())
  dropped <- c(dropped, h[[1]][!valid_marker])
  map <- data.frame(marker = h[[1]], chromosome = h$chrom,
                    position = suppressWarnings(as.numeric(h$pos)),
                    counted_allele = vapply(alleles, `[`, "", 2))
  map <- map[valid_marker, , drop = FALSE]
  if (any(!is.finite(map$position))) stop("Invalid marker positions.")
  if (nrow(import_qc)) warning(nrow(import_qc),
    " HapMap markers excluded; inspect $import_qc for reasons.", call. = FALSE)
  list(X = X, map = map, dropped_markers = dropped, import_qc = import_qc,
       encoding = "dosage012")
}

gp_read_tassel_traits <- function(path, trait, missing_codes = -999) {
  d <- utils::read.delim(path, check.names = FALSE, quote = "", comment.char = "")
  if (!trait %in% names(d)) stop("Unknown trait: ", trait)
  ids <- as.character(d[[1]])
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("Invalid phenotype IDs.")
  y <- suppressWarnings(as.numeric(d[[trait]]))
  if (any(is.na(y) & !is.na(d[[trait]]))) stop("Trait contains nonnumeric values.")
  y[y %in% missing_codes] <- NA_real_
  stats::setNames(y, ids)
}

gp_load_wheat <- function(environment = 1L) {
  .gp_require("BGLR")
  if (length(environment) != 1L || !environment %in% 1:4)
    stop("environment must be 1, 2, 3 or 4.")
  e <- new.env(parent = baseenv())
  utils::data("wheat", package = "BGLR", envir = e)
  X <- as.matrix(e$wheat.X)
  ids <- rownames(X)
  if (is.null(ids)) ids <- paste0("wheat_", seq_len(nrow(X)))
  rownames(X) <- ids
  if (is.null(colnames(X))) colnames(X) <- paste0("DArT_", seq_len(ncol(X)))
  list(X = X, y = stats::setNames(as.numeric(e$wheat.Y[, environment]), ids),
       map = NULL, encoding = "binary01", already_imputed = TRUE)
}

# Split SAMPLES before learning imputation, QC, GWAS, or scaling parameters.
# groups optionally holds named family/location labels for a grouped holdout.
gp_split <- function(X, y, train_fraction = 0.8, seed = 123L,
                     groups = NULL, missing_codes = -9) {
  X <- .gp_matrix(X, missing_codes)
  if (!is.numeric(y) || is.null(names(y)) || anyNA(names(y)) ||
      any(!nzchar(names(y))) || anyDuplicated(names(y)))
    stop("y must be a numeric vector with unique sample names.")
  if (length(train_fraction) != 1L || !is.finite(train_fraction) ||
      train_fraction <= 0 || train_fraction >= 1) stop("Invalid train_fraction.")
  ids <- rownames(X)[rownames(X) %in% names(y)]
  ids <- ids[is.finite(y[ids])]
  if (length(ids) < 5L) stop("At least five aligned, observed samples are required.")
  train <- .gp_seed(seed, {
    if (is.null(groups)) {
      n <- max(2L, min(length(ids) - 2L, floor(train_fraction * length(ids))))
      sample(ids, n)
    } else {
      if (is.null(names(groups)) || anyDuplicated(names(groups)) ||
          anyNA(groups[ids])) stop("groups must have one nonmissing label per sample.")
      g <- unique(as.character(groups[ids]))
      if (length(g) < 2L) stop("At least two groups are required.")
      chosen <- sample(g, max(1L, min(length(g) - 1L, floor(length(g) * train_fraction))))
      ids[as.character(groups[ids]) %in% chosen]
    }
  })
  test <- setdiff(ids, train)
  if (length(train) < 3L || length(test) < 2L) stop("Split is too small for evaluation.")
  list(X_train = X[train, , drop = FALSE], X_test = X[test, , drop = FALSE],
       y_train = y[train], y_test = y[test], train_ids = train, test_ids = test,
       excluded_genotype_ids = setdiff(rownames(X), ids),
       phenotype_only_ids = setdiff(names(y), rownames(X)), seed = seed)
}

# Fit QC and marker means only on training genotypes. Encoding is explicit.
gp_fit_preprocessor <- function(X_train, encoding = c("dosage012", "additive101", "binary01"),
                                missing_codes = -9, max_missing = 0.2, min_maf = 0) {
  encoding <- match.arg(encoding)
  X <- .gp_matrix(X_train, missing_codes)
  allowed <- switch(encoding, dosage012 = c(0, 2), additive101 = c(-1, 1), binary01 = c(0, 1))
  if (any(X < allowed[1] | X > allowed[2], na.rm = TRUE)) stop("Values outside declared encoding.")
  if (length(max_missing) != 1L || !is.finite(max_missing) || max_missing < 0 || max_missing > 1 ||
      length(min_maf) != 1L || !is.finite(min_maf) || min_maf < 0 || min_maf >= 0.5)
    stop("Invalid QC thresholds.")
  if (encoding == "binary01" && min_maf > 0)
    stop("MAF filtering is not defined here for DArT presence/absence markers; use min_maf=0.")
  missing <- colMeans(is.na(X))
  means <- colMeans(X, na.rm = TRUE)
  variance <- apply(X, 2, stats::var, na.rm = TRUE)
  freq <- switch(encoding, dosage012 = means / 2, additive101 = (means + 1) / 2,
                 binary01 = rep(NA_real_, ncol(X)))
  maf <- pmin(freq, 1 - freq)
  reason <- rep("kept", ncol(X))
  reason[!is.finite(means)] <- "all_missing"
  reason[reason == "kept" & (!is.finite(variance) | variance <= 0)] <- "constant_or_insufficient"
  reason[reason == "kept" & missing > max_missing] <- "excess_missing"
  if (encoding != "binary01") reason[reason == "kept" & maf < min_maf] <- "low_maf"
  keep <- reason == "kept"
  if (!any(keep)) stop("No usable training markers remain.")
  list(markers = colnames(X)[keep], means = means[keep], encoding = encoding,
       missing_codes = missing_codes, range = allowed,
       qc = data.frame(marker = colnames(X), missing_fraction = missing,
                       mean = means, maf = maf, reason = reason, row.names = NULL))
}

gp_apply_preprocessor <- function(X, preprocessor) {
  X <- .gp_matrix(X, preprocessor$missing_codes)
  if (any(!preprocessor$markers %in% colnames(X))) stop("Required marker columns are missing.")
  X <- X[, preprocessor$markers, drop = FALSE]
  if (any(X < preprocessor$range[1] | X > preprocessor$range[2], na.rm = TRUE))
    stop("Values outside fitted encoding.")
  for (j in seq_len(ncol(X))) X[is.na(X[, j]), j] <- preprocessor$means[j]
  X
}

# Training-only rrBLUP mixed-model scan; map must have genuine marker positions.
gp_select_gwas <- function(X_train, y_train, map, encoding = "dosage012",
                           p_threshold = 0.05, n_pcs = 3L) {
  .gp_require("rrBLUP")
  if (!encoding %in% c("dosage012", "additive101"))
    stop("This GWAS adapter requires diploid SNP encoding, not DArT markers.")
  if (length(p_threshold) != 1L || !is.finite(p_threshold) || p_threshold <= 0 || p_threshold > 1)
    stop("p_threshold must be in (0,1].")
  if (nrow(X_train) < 10L || n_pcs < 0 || n_pcs >= nrow(X_train) - 2L)
    stop("Too few training samples or invalid n_pcs.")
  if (is.null(map) || !all(c("marker", "chromosome", "position") %in% names(map)) ||
      anyDuplicated(map$marker)) stop("Supply a unique marker map.")
  m <- map[match(colnames(X_train), map$marker), , drop = FALSE]
  if (anyNA(m$marker) || anyNA(m$chromosome) || any(!is.finite(m$position))) stop("Incomplete map.")
  if (is.null(names(y_train)) || anyDuplicated(names(y_train))) stop("Name training phenotypes by sample.")
  y <- y_train[rownames(X_train)]
  if (any(!is.finite(X_train)) || any(!is.finite(y))) stop("GWAS requires preprocessed training data.")
  Z <- if (encoding == "dosage012") X_train - 1 else X_train
  K <- rrBLUP::A.mat(Z)
  geno <- data.frame(marker = m$marker, chrom = m$chromosome, pos = m$position,
                     t(Z), check.names = FALSE)
  pheno <- data.frame(line = rownames(Z), outcome = as.numeric(y))
  scores <- rrBLUP::GWAS(pheno, geno, K = K, n.PC = as.integer(n_pcs),
                         min.MAF = 0, P3D = TRUE, plot = FALSE)
  scores$p_value <- 10^(-scores$outcome)
  selected <- as.character(scores$marker[is.finite(scores$p_value) & scores$p_value < p_threshold])
  if (!length(selected)) stop("No SNPs passed training GWAS. Report this; do not select using test outcomes.")
  list(markers = selected, scores = scores, p_threshold = p_threshold,
       n_pcs = n_pcs, training_ids = rownames(Z), backend = "rrBLUP::GWAS")
}

gp_prepare <- function(X, y, map = NULL, selection = c("all", "gwas"),
                       encoding = "dosage012", train_fraction = 0.8, seed = 123L,
                       groups = NULL, missing_codes = -9, max_missing = 0.2,
                       min_maf = 0, p_threshold = 0.05, n_pcs = 3L) {
  selection <- match.arg(selection)
  split <- gp_split(X, y, train_fraction, seed, groups, missing_codes)
  prep <- gp_fit_preprocessor(split$X_train, encoding, missing_codes, max_missing, min_maf)
  train <- gp_apply_preprocessor(split$X_train, prep)
  test <- gp_apply_preprocessor(split$X_test, prep)
  scan <- if (selection == "gwas") gp_select_gwas(train, split$y_train, map,
    encoding, p_threshold, n_pcs) else NULL
  markers <- if (is.null(scan)) colnames(train) else scan$markers
  selected_map <- NULL
  if (!is.null(map)) {
    if (!all(c("marker", "chromosome", "position") %in% names(map)) || anyDuplicated(map$marker))
      stop("Invalid marker map.")
    selected_map <- map[match(markers, map$marker), , drop = FALSE]
    if (anyNA(selected_map$marker) || anyNA(selected_map$chromosome) ||
        any(!is.finite(selected_map$position))) stop("Incomplete marker map.")
    # Numeric chromosomes sort numerically; other contigs sort lexically.
    chr_num <- suppressWarnings(as.numeric(as.character(selected_map$chromosome)))
    o <- order(is.na(chr_num), chr_num, as.character(selected_map$chromosome), selected_map$position)
    markers <- markers[o]; selected_map <- selected_map[o, , drop = FALSE]
  }
  list(X_train = train[, markers, drop = FALSE], X_test = test[, markers, drop = FALSE],
       y_train = split$y_train, y_test = split$y_test, preprocessor = prep,
       markers = markers, map = selected_map, gwas = scan,
       split = split[c("train_ids", "test_ids", "excluded_genotype_ids", "phenotype_only_ids", "seed")],
       selection = selection)
}
