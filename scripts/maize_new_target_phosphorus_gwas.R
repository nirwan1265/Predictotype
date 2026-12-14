# Nine phosphorus score scans per target; no measured target phosphorus exists.
source("scripts/arabidopsis_rrblup_gwas.R")
args <- commandArgs(TRUE)
action <- args[1];target <- args[2]
stopifnot(target %in% c("nam","landrace"))
root <- file.path("phosphorus",target);out <- file.path(root,"gwas")
models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
if(action=="prepare") {
 stopifnot(dir.create(out))
 p <- readRDS(file.path(root,"prepared.rds"))
 G <- p$X_test;map <- p$map;ids <- rownames(G);rm(p);invisible(gc())
 stopifnot(nrow(G)==if(target=="nam") 3847 else 3539)
 freq <- colMeans(G,na.rm=TRUE)/2
 variance <- apply(G,2,var,na.rm=TRUE);miss <- colMeans(is.na(G))
 keep <- is.finite(variance)&variance>1e-12&is.finite(freq)&pmin(freq,1-freq)>=.01&miss<=.05
 write.csv(data.frame(marker=map$marker,maf=pmin(freq,1-freq),missing=miss,keep),
   file.path(out,"marker_qc.csv"),row.names=FALSE)
 G <- G[,keep,drop=FALSE];map <- map[keep,]
 z <- center_observed(G);K <- tcrossprod(z$Z)/sum(2*z$p*(1-z$p));rm(z,G);invisible(gc())
 eig <- eigen(K,symmetric=TRUE)
 X <- cbind(intercept=1,PC1=eig$vectors[,1],PC2=eig$vectors[,2],PC3=eig$vectors[,3])
 if(target=="nam") {
  ph <- read.csv("audit/nam_samples.csv",colClasses=c(sample="character",family="character"))
  ph <- ph[match(ids,ph$sample),]
  stopifnot(!anyNA(ph$sample),length(unique(ph$family))==25,all(ph$population!="IBM"))
  X <- cbind(model.matrix(~factor(ph$family)),X[,-1,drop=FALSE])
 }
 q <- qr(X);X <- X[,sort(q$pivot[seq_len(q$rank)]),drop=FALSE];rownames(X) <- ids
 pred <- read.csv(file.path(root,"phosphorus_predictions.csv"),colClasses=c(sample="character"))
 outcomes <- setNames(lapply(models,function(m) {
  d <- pred[pred$model==m,]
  stopifnot(setequal(d$sample,ids),!anyDuplicated(d$sample),all(is.na(d$observed)))
  d$predicted[match(ids,d$sample)]
 }),models)
 stopifnot(all(is.finite(as.matrix(as.data.frame(outcomes)))))
 saveRDS(list(ids=ids,map=map,keep=keep,K=K,X=X,outcomes=outcomes),
  file.path(out,"shared_design.rds"),compress=FALSE)
 jsonlite::write_json(list(trait="grain_P",target=target,genome_build="AGPv4",n=length(ids),
   markers=nrow(map),predicted_scans=9,fixed_effects=colnames(X),
   design="Nine phosphorus predicted scores, P3D GLS with genomic kinship, 3 PCs and NAM-only family effects",
   interpretation="Exploratory genotype-derived scores, not independent phosphorus discoveries",
   multiplicity="Per-panel nine times retained markers for primary Bonferroni; per-model BH also saved"),
   file.path(out,"design.json"),auto_unbox=TRUE,pretty=TRUE)
 quit(save="no")
}
if(action=="combine") {
 d <- do.call(rbind,lapply(models,function(m) {
  a <- read.csv(file.path(out,paste0(m,"_summary.csv")))
  stopifnot(a$status %in% c("ok","skipped_degenerate_outcome"));a
 }))
 write.csv(d,file.path(out,"summary.csv"),row.names=FALSE);print(d)
 quit(save="no")
}
i <- as.integer(action);stopifnot(i%in%1:9);m <- models[i]
s <- readRDS(file.path(out,"shared_design.rds"))
# Constant or entirely covariate-explained scores have no testable outcome.
# Record the skip so one such model does not cancel annotation for the others.
y <- s$outcomes[[m]]
residual <- qr.resid(qr(s$X),y)
degenerate <- sum(residual^2)<=1e-12*max(1,sum((y-mean(y))^2))
skip <- function(reason) {
 r <- data.frame(model=m,n=length(s$ids),n_snps=nrow(s$map),n_testable=0L,
   primary_hits=0L,within_scan_bonferroni=0L,within_scan_fdr=0L,
   top_marker=NA_character_,min_p=NA_real_,status="skipped_degenerate_outcome",reason=reason)
 write.csv(r,file.path(out,paste0(m,"_summary.csv")),row.names=FALSE)
 print(r);quit(save="no")
}
if(degenerate) skip("Constant or fixed-covariate-explained predicted score")
null <- tryCatch(null_projection(y,s$X,s$K),error=function(e) {
 if(identical(conditionMessage(e),"Degenerate phenotype residual variance"))
   skip(conditionMessage(e))
 stop(e)
})
G <- readRDS(file.path(root,"prepared.rds"))$X_test[,s$keep,drop=FALSE]
stopifnot(identical(rownames(G),s$ids),identical(colnames(G),s$map$marker))
a <- do.call(rbind,lapply(seq(1,ncol(G),by=1024),function(first)
  scan_block(G[,first:min(ncol(G),first+1023),drop=FALSE],null)))
a$p_bonferroni_model <- p.adjust(a$p_value,"bonferroni",n=nrow(a))
a$q_bh_model <- p.adjust(a$p_value,"BH",n=nrow(a))
a$p_primary <- pmin(1,a$p_bonferroni_model*9)
stopifnot(any(is.finite(a$p_value)))
write.csv(cbind(s$map,a),file.path(out,paste0(m,"_associations.csv")),row.names=FALSE)
r <- data.frame(model=m,n=nrow(G),n_snps=ncol(G),n_testable=sum(is.finite(a$p_value)),primary_hits=sum(a$p_primary<.05,na.rm=TRUE),
 within_scan_bonferroni=sum(a$p_bonferroni_model<.05,na.rm=TRUE),
 within_scan_fdr=sum(a$q_bh_model<.05,na.rm=TRUE),top_marker=s$map$marker[which.min(a$p_value)],
 min_p=min(a$p_value,na.rm=TRUE),status="ok",reason="")
write.csv(r,file.path(out,paste0(m,"_summary.csv")),row.names=FALSE)
saveRDS(list(Vu=null$Vu,Ve=null$Ve,df=null$df,session=sessionInfo()),
 file.path(out,paste0(m,"_null.rds")))
print(r)
