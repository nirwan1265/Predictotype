# Exploratory mapping of observed CL and a genetically predicted CL score.
# Sourcing defines functions only. No association analysis starts automatically.
source("scripts/arabidopsis_rrblup_gwas.R")

.cl_gwas_panel <- function(G, outcomes, map, out, n_pcs=3L, min_maf=0.01, block_size=2048L) {
  stopifnot(nrow(G)>n_pcs+3L, identical(rownames(G),rownames(outcomes)),
            identical(colnames(G),map$marker),all(is.finite(G)),all(is.finite(as.matrix(outcomes))),
            all(G>=0 & G<=2))
  # Genotype-only target QC, shared by the measured and predicted scans.
  freq <- colMeans(G)/2
  keep <- pmin(freq,1-freq)>=min_maf & apply(G,2,stats::var)>1e-12
  qc <- data.frame(marker=map$marker,maf=pmin(freq,1-freq),kept=keep)
  write.csv(qc,file.path(out,"target_marker_qc.csv"),row.names=FALSE)
  G <- G[,keep,drop=FALSE];map <- map[keep,,drop=FALSE]
  if(ncol(G)<n_pcs+2L) stop("Too few variable target markers")
  z <- center_observed(G)
  K <- tcrossprod(z$Z)/sum(2*z$p*(1-z$p))
  eig <- eigen(K,symmetric=TRUE)
  if(sum(eig$values>1e-8)<n_pcs) stop("Insufficient kinship rank for target PCs")
  X <- cbind(intercept=1,eig$vectors[,seq_len(n_pcs),drop=FALSE])
  saveRDS(list(K=K,X=X,ids=rownames(G),markers=map$marker),file.path(out,"shared_design.rds"))
  results <- list();nulls <- list()
  for(trait in names(outcomes)) {
    y <- outcomes[[trait]]
    if(stats::sd(y)==0) stop("Constant outcome cannot be mapped: ",trait)
    message("Exploratory GWAS: ",trait,"; ",nrow(G)," samples / ",ncol(G)," SNPs")
    null <- null_projection(y,X,K)
    chunks <- lapply(seq.int(1,ncol(G),by=block_size),function(first) {
      j <- seq.int(first,min(ncol(G),first+block_size-1L))
      scan_block(G[,j,drop=FALSE],null)
    })
    stats <- do.call(rbind,chunks);rownames(stats)<-NULL
    # Adjust across the full genotype-QC marker family, including unusable tests.
    stats$p_bonferroni <- p.adjust(stats$p_value,"bonferroni",n=ncol(G))
    stats$q_bh <- p.adjust(stats$p_value,"BH",n=ncol(G))
    result <- cbind(map,stats)
    write.csv(result,file.path(out,paste0(trait,"_associations.csv")),row.names=FALSE)
    results[[trait]] <- result
    nulls[[trait]] <- list(Vu=null$Vu,Ve=null$Ve,df=null$df)
  }
  saveRDS(nulls,file.path(out,"null_models.rds"))
  if(all(c("observed","predicted") %in% names(results))) {
    a <- results$observed;b <- results$predicted
    stopifnot(identical(a$marker,b$marker))
    valid <- is.finite(a$p_value)&is.finite(b$p_value)
    ah <- !is.na(a$p_bonferroni)&a$p_bonferroni<.05
    bh <- !is.na(b$p_bonferroni)&b$p_bonferroni<.05
    joined <- data.frame(map,observed_beta=a$beta,predicted_beta=b$beta,
      observed_p=a$p_value,predicted_p=b$p_value,
      observed_p_bonferroni=a$p_bonferroni,predicted_p_bonferroni=b$p_bonferroni,
      observed_q_bh=a$q_bh,predicted_q_bh=b$q_bh)
    write.csv(joined,file.path(out,"paired_associations.csv"),row.names=FALSE)
    rank_r <- if(sum(valid)>2L && stats::sd(a$p_value[valid])>0 && stats::sd(b$p_value[valid])>0)
      stats::cor(a$p_value[valid],b$p_value[valid],method="spearman") else NA_real_
    report <- data.frame(n=nrow(G),n_snps=ncol(G),observed_bonferroni_hits=sum(ah),
      predicted_bonferroni_hits=sum(bh),shared_bonferroni_markers=sum(ah&bh),
      p_rank_correlation=rank_r,
      direction_agreement_at_observed_hits=if(any(ah&valid)) mean(sign(a$beta[ah&valid])==sign(b$beta[ah&valid])) else NA_real_)
    write.csv(report,file.path(out,"comparison_summary.csv"),row.names=FALSE)
  } else {
    report <- data.frame(n=nrow(G),n_snps=ncol(G),
      predicted_bonferroni_hits=sum(results$predicted$p_bonferroni<.05,na.rm=TRUE))
    write.csv(report,file.path(out,"predicted_score_summary.csv"),row.names=FALSE)
  }
  report
}

run_cl_gwas <- function(comparison_dir, include_all_targets=FALSE, block_size=2048L) {
  for(pkg in c("data.table","rrBLUP","jsonlite"))
    if(!requireNamespace(pkg,quietly=TRUE)) stop("Install R package: ",pkg)
  stopifnot(length(include_all_targets)==1L,is.logical(include_all_targets),!is.na(include_all_targets),
            block_size>=1L,is.finite(block_size))
  comparison_dir <- normalizePath(comparison_dir,mustWork=TRUE)
  comparison <- readRDS(file.path(comparison_dir,"comparison.rds"))
  selection_dir <- dirname(comparison_dir)
  cfg <- jsonlite::fromJSON(file.path(selection_dir,"settings.json"))
  if(!identical(cfg$trait,"CL")) stop("Expected CL model-comparison directory")
  # Fixed before CL target performance is inspected; no automatic winner selection.
  policy <- cfg$cohort$prespecified_association
  if(!identical(policy$selection,"ld") || !identical(policy$model,"rrblup"))
    stop("Expected the pre-specified LD rrBLUP comparison")
  run <- comparison$runs$ld
  if(is.null(run)) stop("LD model run unavailable")
  metrics <- read.csv(file.path(run,"summary.csv"))
  if(sum(metrics$model=="rrblup" & metrics$status=="ok")!=1L) stop("LD rrBLUP did not finish successfully")
  predictions <- read.csv(file.path(run,"target_predictions.csv"),colClasses=c("character","character","numeric","numeric"))
  predictions <- predictions[predictions$model=="rrblup",,drop=FALSE]
  stopifnot(!anyDuplicated(predictions$sample),setequal(predictions$sample,cfg$target_ids),
            all(is.finite(predictions$predicted)))
  evaluation <- cfg$cohort$evaluation_ids
  stopifnot(setequal(predictions$sample[is.finite(predictions$observed)],evaluation))
  # Confirm observed labels against frozen evaluation data; never replace them with predictions.
  actual <- read.csv(cfg$cohort$target_phenotypes,colClasses=c("character","numeric"))
  iy <- match(evaluation,actual$sample);ip <- match(evaluation,predictions$sample)
  stopifnot(!anyNA(iy),!anyNA(ip),
            isTRUE(all.equal(actual$CL[iy],predictions$observed[ip],tolerance=1e-12)))
  path <- file.path(run,"inputs","genotypes.tsv")
  d <- data.table::fread(path,check.names=FALSE,na.strings="NA",colClasses=list(character=1))
  ids <- d[[1]];ix <- match(predictions$sample,ids)
  if(anyNA(ix) || anyDuplicated(ids)) stop("Target genotype ID mismatch")
  G <- as.matrix(d[ix,-1,with=FALSE]);rownames(G) <- predictions$sample
  rm(d);invisible(gc())
  map <- read.csv(file.path(run,"inputs","map.csv"),colClasses=c("character","character","numeric","character"))
  stopifnot(identical(colnames(G),map$marker))
  # Only the actual prediction model's retained markers, in their original allele orientation.
  prep <- readRDS(file.path(run,"preprocessing.rds"))
  j <- match(prep$markers,colnames(G));stopifnot(!anyNA(j))
  G <- G[,j,drop=FALSE];map <- map[j,,drop=FALSE]
  out <- tempfile("cl-exploratory-gwas-",tmpdir=comparison_dir);dir.create(out)
  on.exit(writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt")),add=TRUE)
  design <- list(selection="ld",model="rrblup",trait="CL",same_measured_samples=length(evaluation),
    marker_scope="Retained source-LD panel, target genotype QC applied; not all 3 million SNPs",
    interpretation="GWAS of a genotype-derived score is exploratory model-signal mapping. Overlap is not independent replication or proof of predictive accuracy.",
    n_pcs=policy$n_pcs,min_maf=policy$min_maf,block_size=block_size,
    low_power="Measured-target GWAS has only the evaluated target accessions; lack of hits is not evidence of absence.",
    include_all_targets=include_all_targets)
  jsonlite::write_json(design,file.path(out,"design.json"),pretty=TRUE,auto_unbox=TRUE)
  paired <- file.path(out,"paired_measured_targets");dir.create(paired)
  y <- data.frame(observed=predictions$observed[ip],predicted=predictions$predicted[ip],row.names=evaluation)
  write.csv(data.frame(sample=evaluation,y),file.path(paired,"outcomes.csv"),row.names=FALSE)
  report <- .cl_gwas_panel(G[evaluation,,drop=FALSE],y,map,paired,
                          policy$n_pcs,policy$min_maf,block_size)
  all_report <- NULL
  if(include_all_targets) {
    all <- file.path(out,"predicted_only_all_targets");dir.create(all)
    yp <- data.frame(predicted=predictions$predicted,row.names=predictions$sample)
    write.csv(data.frame(sample=predictions$sample,yp),file.path(all,"predicted_scores.csv"),row.names=FALSE)
    all_report <- .cl_gwas_panel(G,yp,map,all,policy$n_pcs,policy$min_maf,block_size)
  }
  file.copy(c("scripts/arabidopsis_cl_gwas.R","scripts/arabidopsis_rrblup_gwas.R"),out)
  result <- list(summary=report,predicted_only_summary=all_report,output_dir=out)
  saveRDS(result,file.path(out,"results.rds"));print(report,row.names=FALSE)
  message("Saved exploratory association results: ",out)
  invisible(result)
}
