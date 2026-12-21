# Only inner-training genotypes and labels enter BGLR. Return intercepts and
# posterior marker means so Python can score held-out source rows.
args <- commandArgs(TRUE)
n <- as.integer(args[2])
p <- as.integer(args[3])
v <- readBin(args[1],double(),n=n*(p+1),size=8,endian="little")
stopifnot(length(v)==n*(p+1),all(is.finite(v)))
y <- v[seq_len(n)]
x <- matrix(v[-seq_len(n)],n,byrow=TRUE)
models <- c("BayesA","BayesB","BayesC","BL")
coef <- vapply(seq_along(models), function(i) {
  set.seed(as.integer(args[5])+1000L*i)
  eta <- list(model=models[i], X=x)
  # BGLR updates the inclusion probability for both mixture models.
  if(i %in% 2:3) eta <- c(eta,list(probIn=0.05,counts=10))
  fit <- BGLR::BGLR(y=y, ETA=list(eta), nIter=1500L, burnIn=500L,
                    thin=5L, verbose=FALSE, saveAt=paste0(args[4],i,"_"))
  c(fit$mu,fit$ETA[[1]]$b)
}, numeric(p+1))
stopifnot(all(is.finite(coef)))
writeBin(as.double(coef),args[4],size=8,endian="little")
