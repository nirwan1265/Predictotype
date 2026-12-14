# NAM P3D mixed-model scans. Shared kinship, three PCs and NAM family effects.
source("scripts/arabidopsis_rrblup_gwas.R")
args <- commandArgs(TRUE)
action <- args[1]
out <- "nam-dta-gwas-v2"
models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn","observed")
path <- "genomewide/nam"
read_G <- function() {
  map <- read.csv(file.path(path,"markers.csv"))
  ids <- as.character(jsonlite::fromJSON(file.path(path,"samples.json")))
  bin <- file.path(path,"matrix.f32")
  stopifnot(file.size(bin)==4*length(ids)*nrow(map))
  con <- file(bin,"rb");on.exit(close(con))
  G <- readBin(con,"numeric",n=as.double(length(ids))*nrow(map),size=4,endian="little")
  dim(G) <- c(length(ids),nrow(map));dimnames(G) <- list(ids,map$marker)
  list(G=G,map=map,ids=ids)
}
if(action=="prepare") {
 stopifnot(dir.create(out))
 a <- read_G();G <- a$G;map <- a$map;ids <- a$ids;rm(a)
 stopifnot(length(ids)==3848,ncol(G)==62544,!anyDuplicated(ids),!anyDuplicated(map$marker))
 ph <- read.csv("audit/nam_samples.csv",colClasses=c(sample="character",family="character"))
 stopifnot(!anyDuplicated(ph$sample),setequal(ids,ph$sample))
 ph <- ph[match(ids,ph$sample),]
 stopifnot(all(is.finite(ph$DTA)),!anyNA(ph$family))
 raw_ids <- ids
 use <- ph$population!="IBM"
 stopifnot(sum(!use)==1L)
 write.csv(ph[!use,],file.path(out,"excluded_non_NAM.csv"),row.names=FALSE)
 row_index <- which(use)
 ids <- ids[use];ph <- ph[use,];G <- G[use,,drop=FALSE]
 stopifnot(length(ids)==3847,length(unique(ph$family))==25)
 p <- colMeans(G,na.rm=TRUE)/2
 miss <- colMeans(is.na(G))
 variance <- apply(G,2,var,na.rm=TRUE)
 keep <- is.finite(p)&is.finite(variance)&variance>1e-12&pmin(p,1-p)>=.01&miss<=.05
 write.csv(data.frame(marker=map$marker,maf=pmin(p,1-p),missing=miss,keep),
   file.path(out,"marker_qc.csv"),row.names=FALSE)
 G <- G[,keep,drop=FALSE];map <- map[keep,]
 map$DR2 <- map$target_DR2
 z <- center_observed(G)
 K <- tcrossprod(z$Z)/sum(2*z$p*(1-z$p))
 rm(z,G);invisible(gc())
 eig <- eigen(K,symmetric=TRUE)
 families <- model.matrix(~factor(ph$family))
 X <- cbind(families,PC1=eig$vectors[,1],PC2=eig$vectors[,2],PC3=eig$vectors[,3])
 rank <- qr(X); X <- X[,sort(rank$pivot[seq_len(rank$rank)]),drop=FALSE]
 rownames(X) <- ids
 pred <- read.csv("predictions/nam/dta_predictions.csv",colClasses=c(sample="character"))
 outcomes <- setNames(lapply(models,function(m) {
   if(m=="observed") return(ph$DTA)
   d <- pred[pred$model==m,]
   stopifnot(!anyDuplicated(d$sample),setequal(d$sample,raw_ids),all(is.na(d$observed)))
   d$predicted[match(ids,d$sample)]
 }),models)
 stopifnot(all(is.finite(as.matrix(as.data.frame(outcomes)))),qr(X)$rank==ncol(X))
 saveRDS(list(ids=ids,raw_ids=raw_ids,row_index=row_index,keep=keep,map=map,K=K,X=X,outcomes=outcomes),
   file.path(out,"shared_design.rds"),compress=FALSE)
 write.csv(data.frame(sample=ids,family=ph$family,DTA=ph$DTA),file.path(out,"sample_design.csv"),row.names=FALSE)
 jsonlite::write_json(list(trait="DTA",genome_build="AGPv4",n=length(ids),markers=nrow(map),
   n_families=length(unique(ph$family)),fixed_effects=colnames(X),predicted_scans=9,
   design="NAM observed DTA and nine predicted scores; family fixed effects, 3 PCs and genomic kinship; P3D GLS F tests",
   interpretation="Genotype-derived score mapping is exploratory. Correction does not establish independent validation.",
   family_correction="Separate observed-scan Bonferroni; primary predicted family is nine times retained markers."),
   file.path(out,"design.json"),auto_unbox=TRUE,pretty=TRUE)
 quit(save="no")
}
shared <- readRDS(file.path(out,"shared_design.rds"))
if(action=="combine") {
 report <- do.call(rbind,lapply(models,function(m) {
   d <- read.csv(file.path(out,paste0(m,"_summary.csv")))
   stopifnot(nrow(d)==1,d$status=="ok")
   d
 }))
 write.csv(report,file.path(out,"summary.csv"),row.names=FALSE)
 print(report)
 quit(save="no")
}
i <- as.integer(action);stopifnot(!is.na(i),i%in%1:10)
m <- models[i]
message("NAM DTA ",m," ",length(shared$ids)," lines / ",nrow(shared$map)," markers")
a <- read_G()
stopifnot(identical(a$ids,shared$raw_ids))
G <- a$G[shared$row_index,shared$keep,drop=FALSE];rm(a);invisible(gc())
null <- null_projection(shared$outcomes[[m]],shared$X,shared$K)
scan <- do.call(rbind,lapply(seq(1,ncol(G),by=1024),function(first)
  scan_block(G[,first:min(ncol(G),first+1023),drop=FALSE],null)))
stopifnot(nrow(scan)==nrow(shared$map),any(is.finite(scan$p_value)))
scan$p_bonferroni_model <- p.adjust(scan$p_value,"bonferroni",n=nrow(scan))
scan$q_bh_model <- p.adjust(scan$p_value,"BH",n=nrow(scan))
scan$p_primary <- pmin(1,scan$p_bonferroni_model*if(m=="observed") 1 else 9)
write.csv(cbind(shared$map,scan),file.path(out,paste0(m,"_associations.csv")),row.names=FALSE)
saveRDS(list(Vu=null$Vu,Ve=null$Ve,df=null$df,session=sessionInfo()),
   file.path(out,paste0(m,"_null.rds")))
report <- data.frame(model=m,n=nrow(G),n_snps=nrow(scan),
 n_testable=sum(is.finite(scan$p_value)),primary_hits=sum(scan$p_primary<.05,na.rm=TRUE),
 within_scan_bonferroni=sum(scan$p_bonferroni_model<.05,na.rm=TRUE),
 within_scan_fdr=sum(scan$q_bh_model<.05,na.rm=TRUE),
 top_marker=shared$map$marker[which.min(scan$p_value)],min_p=min(scan$p_value,na.rm=TRUE),status="ok")
write.csv(report,file.path(out,paste0(m,"_summary.csv")),row.names=FALSE)
print(report)
