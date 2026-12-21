library(AlphaSimR)
a <- commandArgs(TRUE)
job <- as.integer(a[1])
stopifnot(job>=0,job<90,packageVersion("AlphaSimR")=="1.6.1")
d <- file.path("data",job)
stopifnot(!dir.exists(d), dir.create(d,recursive=TRUE))
seed <- 8713000L+job
split <- c(10,35,100)[1+job%/%30]
set.seed(seed)
f <- if(length(a)>1) readRDS(a[2]) else runMacs(800,10,segSites=1000,inbred=TRUE,species="MAIZE",split=split,nThreads=1)
sp <- SimParam$new(f)
sp$nThreads <- 1L
g <- getGenMap(f)
map <- data.frame(marker=g$id,chromosome=g$chr,position=1+round(g$pos*1e8))
x <- pullSegSiteGeno(f,simParam=sp)
stopifnot(identical(colnames(x),as.character(map$marker)),nrow(x)==800,ncol(x)==10000)
# Eligibility is a simulation design constraint. Never passed as a predictor.
p <- colMeans(x[1:400,])/2
u <- colMeans(x[401:800,])/2
allowed <- pmin(p,1-p,u,1-u)>=.1
sp$restrSegSites(excludeQtl=as.character(map$marker[!allowed]),overlap=TRUE)
design <- expand.grid(q=c(10,50,200,500),arch=c("A","AD","AE"),stringsAsFactors=FALSE)
design$name <- paste0(design$arch,design$q)
for(i in seq_len(nrow(design))){
 n <- design$q[i]/10
 nm <- design$name[i]
 switch(design$arch[i], A=sp$addTraitA(n,name=nm),
  AD=sp$addTraitAD(n,meanDD=.5,varDD=.2,useVarA=FALSE,name=nm),
  AE=sp$addTraitAE(n,relAA=.5,useVarA=FALSE,name=nm))
}
base <- newPop(f,simParam=sp)
pairs <- do.call(rbind,lapply(c(0,400),function(offset){
  perm <- sample.int(400)+offset
  cbind(perm,c(perm[-1],perm[1]))
}))
hyb <- makeCross(base,pairs,simParam=sp)
stopifnot(all((pairs[,1]<=400)==(pairs[,2]<=400)))
write.csv(pairs,file.path(d,"parents.csv"),row.names=FALSE)
write.csv(map,file.path(d,"map.csv"),row.names=FALSE)
geno <- list(I=x,H=pullSegSiteGeno(hyb,simParam=sp))
stopifnot(all(geno$H==(x[pairs[,1],]+x[pairs[,2],])/2))
for(k in names(geno))for(b in 0:1){
 idx <- 1:400+400*b
 writeBin(as.integer(t(geno[[k]][idx,])),file.path(d,paste0(k,b,".bin")),size=1)
}
for(i in seq_len(nrow(design))){
 t <- design$name[i]
 k <- if(design$arch[i]=="AD")"H" else "I"
 pop <- if(k=="H")hyb else base
 j <- match(getQtlMap(i,simParam=sp)$id,map$marker)
 obj <- sp$traits[[i]]
 stopifnot(length(j)==design$q[i],all(allowed[j]),!anyDuplicated(j))
 truth <- data.frame(map[j,],add=obj@addEff,dom=if(k=="H")obj@domEff else 0)
 if(design$arch[i]=="AE"){
  e <- obj@epiEff
  write.csv(data.frame(left=truth$marker[e[,1]],right=truth$marker[e[,2]],effect=e[,3]),
    file.path(d,paste0(t,"_pairs.csv")),row.names=FALSE)
 }
 write.csv(truth,file.path(d,paste0(t,"_truth.csv")),row.names=FALSE)
 writeLines(as.character(j-1),file.path(d,paste0(t,"_mask.txt")))
 gv <- pop@gv[,i]
 # Requested pooled broad-sense H2. Independent null, matched residuals across nonzero H2.
 noise <- rnorm(length(gv))
 ys <- data.frame(h0=rnorm(length(gv)))
 for(h in c(2,4,6,8))ys[[paste0("h",h)]] <- gv+noise*sqrt(var(gv)*(10/h-1))
 for(b in 0:1){
  idx <- 1:400+400*b
  write.csv(data.frame(id=paste0(k,b,"_",idx),ys[idx,]),file.path(d,paste0(t,b,".csv")),row.names=FALSE)
 }
}
saveRDS(list(seed=seed,split=split,design=design,traits=sp$traits),file.path(d,"design.rds"))
writeLines(as.character(seed),file.path(d,"ready"))
