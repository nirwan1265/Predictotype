# Optional USER-RUN adapter check. Unlike check_preprocessing.R, this fits two
# tiny rrBLUP models. Run after installing rrBLUP: Rscript tests/check_rrblup.R
source("R/preprocessing.R")
source("R/models.R")
.gp_require("rrBLUP")
set.seed(12)
X <- matrix(sample(0:2, 120, replace = TRUE), 30, 4,
              dimnames = list(paste0("s", 1:30), paste0("m", 1:4)))
y <- stats::setNames(2 + X[, 1] - 0.5 * X[, 2] + rnorm(30), rownames(X))
p <- gp_prepare(X, y, seed = 123)
wrapped <- gp_fit(p, "rrblup")
mu <- colMeans(p$X_train)
direct <- rrBLUP::mixed.solve(as.numeric(p$y_train),
                              Z = sweep(p$X_train, 2, mu, "-"))
expected <- as.numeric(direct$beta) + as.numeric(sweep(p$X_test, 2, mu, "-") %*% direct$u)
stopifnot(isTRUE(all.equal(wrapped$val_predicted, expected, tolerance = 1e-10)))
cat("rrBLUP wrapper agrees with the direct package call.\n")
