source("scripts/read_maize_panel.R")
source("scripts/arabidopsis_rrblup_gwas.R")
args <- commandArgs(TRUE)
run <- args[1]
trait <- args[2]
out <- file.path(run,"gwas")
stopifnot(trait %in% c("Zn","Fe","Mg","Mn","PH"))
stopifnot(dir.create(out))
panel <- read_maize_panel("../maize-panel-417")
pred <- read.csv(file.path(run,"target_predictions.csv"),colClasses=c(sample="character"))
ids <- panel$samples$sample[panel$samples$panel=="Goodman"]
ph <- read.csv(file.path(run,"sample_matches.csv"),colClasses=c(sample="character"))
stopifnot(!anyDuplicated(ph$sample),all(ids %in% ph$sample),length(ids)==207,ncol(panel$X)==85891)
ph <- ph[match(ids,ph$sample),]
stopifnot(all(ph$role=="target_test"))
ph$included <- as.logical(ph$included)
stopifnot(!anyDuplicated(ph$workbook_row[ph$included]))
models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
ys <- list(observed=ph$value[ph$included])
for(m in models){
 d <- pred[pred$model==m,]
 stopifnot(!anyDuplicated(d$sample),setequal(d$sample,ids))
 d <- d[match(ids,d$sample),]
 stopifnot(all(is.finite(d$predicted)),isTRUE(all.equal(d$observed[ph$included],ys$observed)))
 ys[[m]] <- d$predicted[ph$included]
}
ids <- ids[ph$included]
stopifnot(length(ids)>100)
qc <- read.csv(file.path(run,"trait_marker_qc.csv"))
stopifnot(identical(qc$marker,panel$markers$marker),sum(qc$kept)>1000)
G <- panel$X[ids,qc$kept,drop=FALSE]
map <- panel$markers[qc$kept,]
map$ames_maf <- qc$maf[qc$kept]
rm(panel); invisible(gc())
p <- colMeans(G,na.rm=TRUE)/2
miss <- colMeans(is.na(G))
v <- apply(G,2,var,na.rm=TRUE)
keep <- is.finite(p)&is.finite(v)&v>1e-12&pmin(p,1-p)>=.01&miss<=.05
write.csv(data.frame(marker=map$marker,maf=pmin(p,1-p),missing=miss,keep),file.path(out,"marker_qc.csv"),row.names=FALSE)
G <- G[,keep,drop=FALSE]; map <- map[keep,]
stopifnot(length(unique(map$chromosome))==10,identical(colnames(G),map$marker))
z <- center_observed(G)
K <- tcrossprod(z$Z)/sum(2*z$p*(1-z$p))
X <- cbind(1,eigen(K,symmetric=TRUE)$vectors[,1:3])
saveRDS(list(ids=ids,K=K,X=X),file.path(out,"design.rds"))
jsonlite::write_json(list(trait=trait,genome_build="AGPv4",n=length(ids),markers=ncol(G),
 design="Goodman observed grain_P and nine exploratory predicted scores; P3D, genomic kinship and three PCs; same measured target lines",predicted_scans=9),file.path(out,"design.json"),auto_unbox=TRUE)
reports <- list()
for(m in names(ys)){
 message(m," ",ncol(G)," SNPs")
 null <- null_projection(ys[[m]],X,K)
 a <- do.call(rbind,lapply(seq(1,ncol(G),by=2048),function(i)
   scan_block(G[,i:min(ncol(G),i+2047),drop=FALSE],null)))
 stopifnot(nrow(a)==nrow(map),any(is.finite(a$p_value)))
 a$p_bonferroni_model <- p.adjust(a$p_value,"bonferroni",n=nrow(a))
 a$q_bh_model <- p.adjust(a$p_value,"BH",n=nrow(a))
 a$p_primary <- pmin(1,a$p_bonferroni_model*(if(m=="observed") 1 else 9))
 write.csv(cbind(map,a),file.path(out,paste0(m,"_associations.csv")),row.names=FALSE)
 reports[[m]] <- data.frame(model=m,n=length(ids),n_snps=nrow(a),primary_hits=sum(a$p_primary<.05,na.rm=TRUE),
  top_marker=map$marker[which.min(a$p_value)],min_p=min(a$p_value,na.rm=TRUE),status="ok")
 write.csv(do.call(rbind,reports),file.path(out,"summary.csv"),row.names=FALSE)
}
