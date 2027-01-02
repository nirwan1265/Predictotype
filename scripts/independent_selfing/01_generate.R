library(AlphaSimR)
args <- commandArgs(TRUE)
job <- as.integer(args[1])
stopifnot(job >= 0L, job < 30L, packageVersion("AlphaSimR") == "1.6.1")
set.seed(47201900L + job)
n <- if (job %% 2L == 0L) 200L else 1000L
sites <- if ((job %/% 2L) %% 2L == 0L) 500L else 1500L
out <- file.path("data", sprintf("%02d", job))
dir.create(out, recursive=TRUE, showWarnings=FALSE)
# Generic coalescent history, two populations split 35 generations ago.
# Repeated selfing creates highly inbred descendants, without simulating a
# species-specific history.
founder <- runMacs(2L*n, nChr=5L, segSites=sites, inbred=FALSE,
                   species="GENERIC", split=35L, nThreads=1L)
sp <- SimParam$new(founder)
sp$nThreads <- 1L
map <- getGenMap(founder)
map <- data.frame(marker=map$id, chromosome=map$chr,
                  position=1L+round(map$pos*1e8))
pop <- newPop(founder, simParam=sp)
for (generation in 1:6) pop <- self(pop, simParam=sp)
geno <- pullSegSiteGeno(pop, simParam=sp)
p <- colMeans(geno[seq_len(n),,drop=FALSE])/2
q <- colMeans(geno[n+seq_len(n),,drop=FALSE])/2
allowed <- pmin(p,1-p,q,1-q)>=0.05
stopifnot(sum(allowed)>=200, nrow(geno)==2*n)
sp$resetPed()
sp$restrSegSites(excludeQtl=as.character(map$marker[!allowed]), overlap=TRUE)
for (num in c(10L,50L)) sp$addTraitA(num/5L,name=paste0("A",num))
# Recreate descendants with traits assigned, preserving their haplotypes.
pop <- newPop(pop, simParam=sp)
for (i in 1:2) {
  name <- c("A10","A50")[i]
  qi <- match(getQtlMap(i,simParam=sp)$id,map$marker)
  stopifnot(length(qi)==c(10L,50L)[i],!anyNA(qi))
  write.csv(map[qi,],file.path(out,paste0(name,"_truth.csv")),row.names=FALSE)
  gv <- pop@gv[,i]
  y <- gv+rnorm(length(gv))*sqrt(var(gv)*(1/.6-1))
  write.csv(data.frame(id=seq_along(y),y=y),file.path(out,paste0(name,"_phenotype.csv")),row.names=FALSE)
}
saveRDS(list(seed=47201900L+job,n=n,sites=sites,species="GENERIC",split=35,selfing_generations=6),file.path(out,"design.rds"))
write.csv(map,file.path(out,"map.csv"),row.names=FALSE)
writeBin(as.integer(t(geno)),file.path(out,"genotypes.bin"),size=1)
writeLines("complete",file.path(out,"ready"))
