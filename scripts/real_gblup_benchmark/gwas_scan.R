source("R/preprocessing.R")
source("scripts/arabidopsis_rrblup_gwas.R")
source("scripts/maize_locus_evaluation.R")
args <- commandArgs(TRUE)
id <- as.integer(args[1])
tmp <- Sys.getenv("GWAS_TMP")
out <- args[2]
pred <- read.csv(file.path(tmp,"score.csv"),colClasses=c(sample="character"),row.names=1)
y <- pred[c("measured","WeightedGBLUP","FixedSnpGBLUP")]
if (id<234) {
  map <- read.csv(file.path(tmp,"map.csv"),colClasses=c(marker="character"))
  g <- matrix(readBin(file.path(tmp,"target.bin"),numeric(),n=nrow(y)*nrow(map),size=4,endian="little"),
              nrow=nrow(y),byrow=TRUE,dimnames=list(rownames(y),map$marker))
  g[g<0] <- NA
  archived <- read.csv(file.path("results",id,"associations.csv.gz"),colClasses=c(marker="character"))
  maf <- if(id<204) .05 else .01-1e-12
  missing <- if(id<204) .2 else .05
} else {
  name <- paste0("panel",id-233L)
  d <- readRDS(file.path("../night13",paste0("target_",name,".rds")))
  g <- d$X
  map <- d$map
  rownames(g) <- as.character(rownames(g))
  stopifnot(setequal(rownames(g),rownames(y)))
  y <- y[rownames(g),,drop=FALSE]
  stopifnot(isTRUE(all.equal(unname(y$measured),unname(d$ref$measured[d$ok]))))
  maf <- 0
  missing <- 1
  archive <- read.csv(file.path("../transfer16w/docs/results/transfer17",paste0(name,".csv")),
                      colClasses=c(sample="character"),row.names=1)
  stopifnot(all(rownames(y) %in% rownames(archive)))
  y <- cbind(y,archive[rownames(y),c("rrBLUP","M16")])
}
if (id==224) y[] <- lapply(y,function(v) v-mean(v))
capture <- function(a,name) {
  if(id<234) {
    stopifnot(identical(as.character(a$marker),as.character(archived$marker)))
    old <- archived[setdiff(grep("_p$",names(archived),value=TRUE),"measured_p")]
    cutoff <- .05/nrow(a)
    current <- leads(a,a$measured_p,cutoff)
    reference <- leads(archived,archived$measured_p,cutoff)
    if (!identical(current,reference)) {
      stopifnot(length(current)==length(reference),
                isTRUE(all.equal(a$measured_p,archived$measured_p,
                                tolerance=1e-10)),
                all(a$chromosome[current]==archived$chromosome[reference]),
                all(abs(a$position[current]-archived$position[reference])<=radius))
      message("Equivalent measured GWAS regions. Using archived leads to resolve numerical ties.")
    }
    a$measured_p <- archived$measured_p
    a <- cbind(a,old[setdiff(names(old),names(a))])
  }
  map <- a[c("marker","chromosome","position")]
  cutoff <- .05/nrow(a)
  ref <- leads(map,a$measured_p,cutoff)
  z <- center_observed(g[,a$marker,drop=FALSE])$Z
  z <- sweep(z,2,pmax(sqrt(colSums(z^2)),1e-12),"/")
  summaries <- details <- list()
  for (column in setdiff(grep("_p$",names(a),value=TRUE),"measured_p")) {
    model <- sub("_p$","",column)
    alt <- leads(map,a[[column]],cutoff)
    groups <- lapply(ref,function(i) {
      near <- alt[map$chromosome[alt]==map$chromosome[i] &
                    abs(map$position[alt]-map$position[i])<=radius]
      r2 <- as.numeric(crossprod(z[,i],z[,near,drop=FALSE]))^2
      data.frame(task=id,model=model,chromosome=map$chromosome[i],marker=map$marker[i],
                 position=map$position[i],measured_p=a$measured_p[i],
                 region=length(near)>0,exact=i%in%near,ld=any(r2>=.5),
                 max_r2=if(length(r2)) max(r2) else NA_real_)
    })
    hits <- if(length(groups)) do.call(rbind,groups) else NULL
    details[[model]] <- hits
    summaries[[model]] <- data.frame(task=id,model=model,markers=nrow(a),
      measured=length(ref),called=length(alt),regional=sum(hits$region),
      exact=sum(hits$exact),high_ld=sum(hits$ld))
  }
  write.csv(do.call(rbind,summaries),file.path(out,"summary.csv"),row.names=FALSE)
  write.csv(do.call(rbind,details),file.path(out,"matches.csv"),row.names=FALSE)
}
evaluate_loci(g,rownames(y),map,y,1,capture,min_maf=maf,max_missing=missing)
