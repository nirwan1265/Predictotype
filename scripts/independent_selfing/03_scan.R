source("frozen/arabidopsis_rrblup_gwas.R")
source("frozen/maize_locus_evaluation.R")
args <- commandArgs(TRUE)
pair <- args[1]; trait <- args[2]; b <- as.integer(args[3])
d <- file.path("data",pair)
out <- file.path("results",pair,paste(trait,b,sep="_"))
map <- read.csv(file.path(d,"map.csv"))
y <- read.csv(file.path(d,paste0(trait,"_phenotype.csv")))$y
g <- matrix(readBin(file.path(d,"genotypes.bin"),integer(),n=length(y)*nrow(map),size=1),
            nrow=length(y),byrow=TRUE,dimnames=list(NULL,map$marker))
n <- length(y)/2
src <- seq_len(n)+b*n
dst <- seq_len(n)+(1-b)*n
fit <- function(indices) {
  G <- g[indices,,drop=FALSE]
  frequency <- colMeans(G)/2
  keep <- which(pmin(frequency,1-frequency)>=.01-1e-12)
  G <- G[,keep,drop=FALSE]
  z <- center_observed(G)
  K <- tcrossprod(z$Z)/sum(2*z$p*(1-z$p))
  cov <- cbind(1,eigen(K,symmetric=TRUE)$vectors[,1:3])
  function(values) {
    s <- scan_block(G,null_projection(as.numeric(scale(values)),cov,K))
    data.frame(marker=map$marker[keep], p=s$p_value, beta=s$beta)
  }
}
p <- read.csv(file.path(out,"predictions.csv"))
stopifnot(identical(p$id,as.integer(dst)))
source_scan <- fit(src)(y[src])
target_fit <- fit(dst)
truth <- read.csv(file.path(d,paste0(trait,"_truth.csv")))
cutoffs <- read.csv("cutoffs.csv")
rows <- list()
for (model in names(p)[-1]) {
  z <- target_fit(p[[model]])
  j <- match(z$marker,source_scan$marker)
  supported <- !is.na(j) & z$beta*source_scan$beta[j]>0
  score <- rep(1,nrow(z))
  score[supported] <- pmax(z$p[supported],source_scan$p[j[supported]])
  mm <- map[match(z$marker,map$marker),]
  for (rate in c(.05,.10)) {
    method <- if (model=="NoMajor") "Predictotype" else model
    threshold <- cutoffs$cut[cutoffs$model==method & cutoffs$rate==rate]
    stopifnot(length(threshold)==1)
    hits <- leads(mm,score,cutoff=threshold)
    remaining <- seq_len(nrow(truth))
    recovered <- 0L
    for (k in hits) {
      distance <- abs(truth$position[remaining]-mm$position[k])
      candidates <- which(truth$chromosome[remaining]==mm$chromosome[k] & distance<=radius)
      if (length(candidates)) {
        remaining <- remaining[-candidates[which.min(distance[candidates])]]
        recovered <- recovered+1L
      }
    }
    rows[[length(rows)+1L]] <- data.frame(pair,trait,source=b,n,model,rate,
      r=cor(y[dst],p[[model]]),recovered,unmatched=length(hits)-recovered,calls=length(hits),
      exact=sum(mm$marker[hits] %in% truth$marker),FDP=(length(hits)-recovered)/max(1,length(hits)))
  }
}
write.csv(do.call(rbind,rows),file.path(out,"metrics.csv"),row.names=FALSE)
