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
saveRDS(list(ids=scan,K=K,X=X),file.path(out,"design.rds"))
jsonlite::write_json(list(trait=if(phosphorus) "grain_P" else "DTA",genome_build="AGPv4",n=length(scan),markers=ncol(G),
 design="Goodman constrained predicted scores only, P3D with genomic kinship and three PCs",predicted_scans=1),file.path(out,"design.json"),auto_unbox=TRUE)
ys <- list(constrained=score[scan]); reports <- list()
for(m in names(ys)){
 message(m," ",ncol(G)," SNPs")
 null <- null_projection(ys[[m]],X,K)
 a <- do.call(rbind,lapply(seq(1,ncol(G),by=2048),function(i)
   scan_block(G[,i:min(ncol(G),i+2047),drop=FALSE],null)))
 stopifnot(nrow(a)==nrow(map),any(is.finite(a$p_value)))
 a$p_bonferroni_model <- p.adjust(a$p_value,"bonferroni",n=nrow(a))
 a$q_bh_model <- p.adjust(a$p_value,"BH",n=nrow(a))
 a$p_primary <- a$p_bonferroni_model
 write.csv(cbind(map,a),file.path(out,paste0(m,"_associations.csv")),row.names=FALSE)
 reports[[m]] <- data.frame(model=m,n=length(scan),n_snps=nrow(a),primary_hits=sum(a$p_primary<.05,na.rm=TRUE),
  top_marker=map$marker[which.min(a$p_value)],min_p=min(a$p_value,na.rm=TRUE),status="ok")
 write.csv(do.call(rbind,reports),file.path(out,"summary.csv"),row.names=FALSE)
}
report <- reports$constrained
if(!phosphorus) csv(cbind(map,a)[map$chromosome==8 & map$position==126885347,],"zcn8_marker")
