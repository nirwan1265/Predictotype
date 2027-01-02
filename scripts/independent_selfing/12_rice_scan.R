source("R/preprocessing.R")
source("scripts/arabidopsis_rrblup_gwas.R")
source("scripts/maize_locus_evaluation.R")
id <- commandArgs(TRUE)[1]
out <- Sys.getenv("TMPDIR")
tmp <- Sys.getenv("TMPDIR")
ys <- read.csv(file.path(tmp,"score.csv"),row.names=1,colClasses=c(sample="character"))
map <- read.csv(file.path(tmp,"map.csv"),colClasses=c(marker="character"))
n <- nrow(ys)
m <- nrow(map)
raw <- readBin(file.path(tmp,"target.bin"),numeric(),n=n*m,size=4,endian="little")
stopifnot(length(raw)==n*m, n>=30, !anyDuplicated(map$marker))
dim(raw) <- c(m,n)
raw <- t(raw)
raw[raw<0] <- NA_real_
dimnames(raw) <- list(rownames(ys),map$marker)
ys <- ys[,vapply(ys,sd,numeric(1))>0,drop=FALSE]
if (id=="224") ys[] <- lapply(ys,function(v) v-mean(v))
capture <- function(a,name){
    con <- gzfile(file.path(out,"associations.csv.gz"),"wt")
    write.csv(a,con,row.names=FALSE)
    close(con)
  stats <<- do.call(rbind,lapply(setdiff(names(ys),"measured"),function(k){
    v <- a[[paste0(k,"_beta")]]
    data.frame(model=k,beta_r=cor(a$measured_beta,v,use="complete.obs"),
               direction=mean(sign(v)==sign(a$measured_beta),na.rm=TRUE))
  }))
}
stopifnot("measured" %in% names(ys),ncol(ys)>1)
rice <- as.integer(id)<204
gw <- evaluate_loci(raw,rownames(ys),map,ys,1,capture,
                    min_maf=if(rice) .05 else .01-1e-12,max_missing=if(rice) .2 else .05)
write.csv(gw$matches,file.path(out,"matches.csv"),row.names=FALSE)
write.csv(merge(gw$summary,stats,by="model"),file.path(out,"gwas.csv"),row.names=FALSE)
