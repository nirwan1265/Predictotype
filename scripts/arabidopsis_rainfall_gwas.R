# AtPoly environmental associations. Source this file to define functions only.
# Primary outcome: raster-extracted BIO12. Predicted BIO12 is exploratory only.
source("scripts/arabidopsis_rrblup_gwas.R")

.rainfall_scan <- function(G,y,map,out,coordinates=NULL,n_pcs=3L,min_maf=.01,block_size=2048L) {
  stopifnot(identical(rownames(G),names(y)),identical(colnames(G),map$marker),
    nrow(G)>n_pcs+6L,all(is.finite(G)),all(G>=0 & G<=2),all(is.finite(y)),sd(y)>0)
  freq <- colMeans(G)/2
  keep <- pmin(freq,1-freq)>=min_maf & apply(G,2,var)>1e-12
  write.csv(data.frame(marker=map$marker,maf=pmin(freq,1-freq),kept=keep),
            file.path(out,"target_marker_qc.csv"),row.names=FALSE)
  G <- G[,keep,drop=FALSE];map <- map[keep,,drop=FALSE]
  if(ncol(G)<n_pcs+2L) stop("Too few variable markers")
  z <- center_observed(G);K <- tcrossprod(z$Z)/sum(2*z$p*(1-z$p))
  eig <- eigen(K,symmetric=TRUE)
  if(sum(eig$values>1e-8)<n_pcs) stop("Insufficient genotype rank")
  X <- matrix(1,nrow(G),1,dimnames=list(rownames(G),"intercept"))
  if(!is.null(coordinates)) {
    stopifnot(identical(rownames(coordinates),rownames(G)),all(is.finite(as.matrix(coordinates))))
    # Linear geographic adjustment complements genotype PCs/kinship; not full spatial modelling.
    for(n in names(coordinates)) {
      v <- coordinates[[n]]
      if(sd(v)>1e-10) X <- cbind(X,setNames(data.frame(as.numeric(scale(v))),n))
    }
  }
  X <- cbind(as.matrix(X),eig$vectors[,seq_len(n_pcs),drop=FALSE])
  colnames(X)[(ncol(X)-n_pcs+1L):ncol(X)] <- paste0("PC",seq_len(n_pcs))
  # Remove dependent covariates deterministically, preserving an explicit design audit.
  q <- qr(X,tol=1e-9);X <- X[,sort(q$pivot[seq_len(q$rank)]),drop=FALSE]
  null <- null_projection(y,X,K)
  result <- do.call(rbind,lapply(seq.int(1,ncol(G),by=block_size),function(first) {
    j <- seq.int(first,min(ncol(G),first+block_size-1L))
    scan_block(G[,j,drop=FALSE],null)
  }))
  result$p_bonferroni <- p.adjust(result$p_value,"bonferroni",n=ncol(G))
  result$q_bh <- p.adjust(result$p_value,"BH",n=ncol(G))
  write.csv(cbind(map,result),file.path(out,"associations.csv"),row.names=FALSE)
  saveRDS(list(K=K,X=X,ids=rownames(G),markers=map$marker,Vu=null$Vu,Ve=null$Ve,df=null$df),
          file.path(out,"association_design.rds"))
  report <- data.frame(n=nrow(G),n_snps=ncol(G),bonferroni_marker_hits=sum(result$p_bonferroni<.05,na.rm=TRUE))
  write.csv(report,file.path(out,"summary.csv"),row.names=FALSE)
  report
}

run_rainfall_gwas <- function(model_dir,outcome=c("extracted","predicted"),all_targets=FALSE,block_size=2048L) {
  outcome <- match.arg(outcome)
  for(p in c("data.table","jsonlite","digest","rrBLUP"))
    if(!requireNamespace(p,quietly=TRUE)) stop("Install R package: ",p)
  stopifnot(is.logical(all_targets),length(all_targets)==1L,!is.na(all_targets),
            length(block_size)==1L,is.finite(block_size),block_size>=1L,block_size==as.integer(block_size))
  if(all_targets && outcome!="predicted") stop("All-target mapping is only for exploratory predictions; do not fill missing rainfall")
  model_dir <- normalizePath(model_dir,mustWork=TRUE)
  cfg <- jsonlite::fromJSON(file.path(dirname(model_dir),"settings.json"))
  stopifnot(identical(cfg$trait,"BIO12"),identical(cfg$selection_arms,"ld"))
  cohort <- cfg$cohort
  for(pair in list(c("target_phenotypes","target_sha256"),c("target_geography","target_geography_sha256"))) {
    if(!identical(digest::digest(cohort[[pair[1]]],algo="sha256",file=TRUE),cohort[[pair[2]]]))
      stop("Frozen target rainfall/geography changed")
  }
  geo <- read.csv(cohort$target_geography,colClasses="character",na.strings=c("NA",""))
  actual <- read.csv(cohort$target_phenotypes,colClasses=c("character","numeric"))
  stopifnot(!anyDuplicated(geo$sample),setequal(geo$sample,cfg$target_ids),
            !anyDuplicated(actual$sample),setequal(actual$sample,cohort$evaluation_ids))
  # Sampling is fixed by IDs/cells, without looking at rainfall or prediction magnitudes.
  chosen <- geo[geo$sample %in% cohort$evaluation_ids,,drop=FALSE]
  chosen <- chosen[order(chosen$sample),,drop=FALSE]
  stopifnot(!anyNA(chosen$rainfall_cell),all(tolower(chosen$coordinate_valid)=="true"))
  chosen <- chosen[!duplicated(chosen$rainfall_cell),,drop=FALSE]
  if(all_targets) chosen <- geo[order(geo$sample),,drop=FALSE]
  ids <- chosen$sample
  if(length(ids)<10L) stop("Too few independent target rainfall cells")
  if(outcome=="extracted") {
    y <- actual$BIO12[match(ids,actual$sample)]
  } else {
    # Pre-specified rrBLUP, not whichever model scores best on the target outcomes.
    metrics <- read.csv(file.path(model_dir,"summary.csv"))
    if(sum(metrics$model=="rrblup" & metrics$status=="ok")!=1L) stop("rrBLUP failed")
    predictions <- read.csv(file.path(model_dir,"target_predictions.csv"),colClasses=c("character","character","numeric","numeric"))
    predictions <- predictions[predictions$model=="rrblup",,drop=FALSE]
    stopifnot(!anyDuplicated(predictions$sample),setequal(predictions$sample,cfg$target_ids))
    y <- predictions$predicted[match(ids,predictions$sample)]
    message("Exploratory GWAS of genotype-derived predictions; hits do not independently validate adaptation.")
  }
  names(y) <- ids
  path <- file.path(model_dir,"inputs","genotypes.tsv")
  d <- data.table::fread(path,check.names=FALSE,na.strings="NA",colClasses=list(character=1))
  ix <- match(ids,d[[1]]);stopifnot(!anyNA(ix),!anyDuplicated(d[[1]]))
  G <- as.matrix(d[ix,-1,with=FALSE]);rownames(G) <- ids;rm(d);invisible(gc())
  map <- read.csv(file.path(model_dir,"inputs","map.csv"),colClasses=c("character","character","numeric","character"))
  stopifnot(identical(colnames(G),map$marker))
  prep <- readRDS(file.path(model_dir,"preprocessing.rds"))
  j <- match(prep$markers,colnames(G));stopifnot(!anyNA(j));G <- G[,j,drop=FALSE];map <- map[j,,drop=FALSE]
  coords <- if(all_targets) NULL else data.frame(longitude=as.numeric(chosen$lon),latitude=as.numeric(chosen$lat),row.names=ids)
  out <- tempfile(paste0("rainfall-",outcome,if(all_targets) "-all-targets" else "-one-per-cell","-gwas-"),tmpdir=model_dir)
  dir.create(out)
  on.exit(writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt")),add=TRUE)
  design <- list(trait="BIO12",outcome=outcome,model=if(outcome=="predicted") "rrblup" else NULL,
    units="mm/year",sampling=if(all_targets) "All 194 target predictions; includes unknown locations and repeated sites" else "One target per rainfall cell: lowest lexicographic ID",
    geographic_adjustment=if(all_targets) "None: unknown coordinates retained" else "Linear latitude and longitude plus genotype PCs/kinship",
    n_pcs=3L,marker_scope=cohort$association_policy$marker_scope,
    interpretation=if(outcome=="predicted") cohort$association_policy$predicted_outcome else
      "Association with raster-estimated environment of origin. Population/spatial confounding and imputation uncertainty remain; not causal proof of adaptation.",
    cohort=cohort,target_phenotype_sha256=cohort$target_sha256,block_size=block_size)
  jsonlite::write_json(design,file.path(out,"design.json"),auto_unbox=TRUE,pretty=TRUE)
  write.csv(data.frame(sample=ids,rainfall_cell=chosen$rainfall_cell,rainfall=unname(y)),file.path(out,"outcomes.csv"),row.names=FALSE)
  report <- .rainfall_scan(G,y,map,out,coordinates=coords,block_size=block_size)
  file.copy(c("scripts/arabidopsis_rainfall_gwas.R","scripts/arabidopsis_rrblup_gwas.R"),out)
  result <- list(summary=report,output_dir=out,outcome=outcome)
  saveRDS(result,file.path(out,"results.rds"));print(report,row.names=FALSE)
  message("Saved AtPoly rainfall associations to ",out)
  invisible(result)
}
