# Additive-effect discovery, Qx statistics and end-to-end neutral calibration.
# Definitions can be sourced by synthetic tests without running real analyses.
read_num <- function(path,n) {
  con <- file(path,"rb");on.exit(close(con));x <- readBin(con,"numeric",n=n,size=8,endian="little")
  if(length(x)!=n || file.size(path)!=8*n) stop("Truncated numeric input: ",path)
  x
}

hash_file <- function(p) {
  command<-Sys.which("sha256sum")
  answer<-if(nzchar(command))system2(command,shQuote(p),stdout=TRUE) else system2("shasum",c("-a","256",shQuote(p)),stdout=TRUE)
  strsplit(answer," ")[[1]][1]
}

contrast_stats <- function(weights,ordinary,conditional,Iu,Ic,temp,variance_factors,min_loci=5L,environment_names=NULL) {
  if(is.null(dim(weights))) weights <- matrix(weights,ncol=1)
  variance <- drop(crossprod(variance_factors,weights^2))
  loci <- colSums(weights!=0);good <- is.finite(variance)&variance>1e-20&loci>=min_loci
  Zu <- ordinary%*%weights;Zc <- conditional%*%weights
  qu <- colSums(Zu*(Iu%*%Zu))/variance
  qc <- colSums(Zc*(Ic%*%Zc))/variance
  tests <- rbind(ordinary_qx=qu,conditional_qx_extension=qc)
  if(is.null(environment_names))environment_names<-if(ncol(temp)==2L)c("BIO01","BIO06") else paste0("environment_",seq_len(ncol(temp)))
  stopifnot(length(environment_names)==ncol(temp),!anyDuplicated(environment_names))
  slopes <- correlations <- matrix(NA_real_,ncol(temp),ncol(weights))
  for(j in seq_len(ncol(temp))) {
    x <- temp[,j];info <- drop(crossprod(x,Ic%*%x))
    if(!is.finite(info)||info<=0)stop("Environment contrast has no variation")
    numerator <- drop(crossprod(x,Ic%*%Zc))
    tests <- rbind(tests,numerator^2/info/variance)
    slopes[j,] <- numerator/info
    correlations[j,] <- numerator/sqrt(info*colSums(Zc*(Ic%*%Zc)))
  }
  rownames(tests) <- c("ordinary_qx","conditional_qx_extension",environment_names)
  tests[,!good] <- 0
  list(tests=tests,slopes=slopes,correlations=correlations,variance=variance,loci=loci,good=good,
       ordinary_contrasts=Zu,conditional_contrasts=Zc)
}

empirical_p <- function(x,null) (1+sum(null>=x))/(1+length(null))

wilson <- function(k,n) {
  p<-k/n;z<-1.96;mid<-(p+z^2/(2*n))/(1+z^2/n)
  half<-z*sqrt(p*(1-p)/n+z^2/(4*n*n))/(1+z^2/n)
  c(lower=mid-half,upper=mid+half)
}

matched_controls <- function(beta,bucket,replicates) {
  selected<-which(beta!=0);buckets<-split(seq_along(beta),bucket)
  groups<-split(selected,bucket[selected]);unavailable<-character()
  for(b in names(groups)) {
    pool<-setdiff(buckets[[b]],selected)
    if(length(pool)<length(groups[[b]])) unavailable<-c(unavailable,paste0(b,": need ",length(groups[[b]]),", available ",length(pool)))
  }
  if(length(unavailable)) return(list(status="unavailable",reason=paste(unavailable,collapse="; "),weights=NULL))
  result<-matrix(0,length(beta),replicates)
  for(b in names(groups)) {
    at<-groups[[b]];pool<-setdiff(buckets[[b]],selected)
    for(j in seq_len(replicates))result[pool[sample.int(length(pool),length(at),replace=FALSE)],j]<-beta[at]
  }
  list(status="ok",reason="",weights=result)
}

run_adaptation <- function(root,task) {
  root<-normalizePath(root,mustWork=TRUE);js<-function(p)jsonlite::fromJSON(p)
  wj<-function(x,p)jsonlite::write_json(x,p,pretty=TRUE,auto_unbox=TRUE,na="null")
  m<-js(file.path(root,"manifest.json"));ctrl<-m$controls
  tasks<-read.csv(file.path(root,"tasks.csv"));w<-tasks[tasks$task==task,,drop=FALSE];stopifnot(nrow(w)==1L)
  cache<-file.path(root,w$condition);d<-js(file.path(cache,"design.json"))
  for(name in names(d$files))stopifnot(hash_file(file.path(cache,name))==d$files[[name]])
  out<-file.path(root,"outcomes",task)
  if(dir.exists(out))stop("Preserve existing outcome attempt before retrying")
  dir.create(out)
  N<-d$n_source;M<-d$n_markers;r<-d$residual_rank;k<-d$contrasts;nt<-d$n_target
  get<-function(name,nrow,ncol=NULL) {
    v<-read_num(file.path(cache,paste0(name,".f64")),nrow*if(is.null(ncol))1 else ncol)
    if(is.null(ncol))v else matrix(v,nrow,ncol)
  }
  B<-get("B",r,M);basis<-get("basis",N,r);eigenvalues<-get("eigenvalues",r);norms<-get("norms",M)
  K<-get("K",N,N);U<-get("U",N,N);all_eigenvalues<-get("all_eigenvalues",N);X<-get("X",N,4)
  ordinary<-get("ordinary_design",k,M);conditional<-get("conditional_design",k,M)
  Iu<-get("ordinary_inverse",k,k);Ic<-get("conditional_inverse",k,k)
  environment_names<-if(is.null(d$environment_names))c("BIO01","BIO06") else d$environment_names
  environment_units<-if(is.null(d$environment_units))c("degree_C","degree_C") else d$environment_units
  temp<-get(if(is.null(d$environment_names))"contrast_temperature" else "contrast_environment",k,length(environment_names))
  variance_factors<-get("variance_factors",M);frequency<-get("source_frequency",M)
  ph<-read.csv(file.path(cache,"phenotypes.csv"),colClasses=c(sample="character"))
  ids<-js(file.path(cache,"source_ids.json"));stopifnot(identical(ph$sample,ids))
  y<-ph[[w$trait]];stopifnot(length(y)==N,all(is.finite(y)),sd(y)>0)
  source(file.path(root,"code/scripts/sorghum_lipid_gwas.R"),local=TRUE)
  observed_null<-spectral_null(drop(crossprod(basis,y)),eigenvalues)
  covariance<-K+diag(observed_null$delta,N)
  ViX<-solve(covariance,X);beta_fixed<-solve(crossprod(X,ViX),crossprod(ViX,y))
  nnull<-ctrl$null_replicates;nvalidate<-ctrl$validation_replicates
  set.seed(ctrl$seed+task)
  latent<-U%*%(sqrt(observed_null$Vu*all_eigenvalues)*matrix(rnorm(N*(nnull+nvalidate)),N))
  simulated<-latent+sqrt(observed_null$Ve)*matrix(rnorm(N*(nnull+nvalidate)),N)+as.numeric(X%*%beta_fixed)
  Y<-cbind(y,simulated);E<-crossprod(basis,Y)
  nulls<-lapply(seq_len(ncol(E)),function(j)spectral_null(E[,j],eigenvalues))
  W<-do.call(cbind,lapply(nulls,function(z)z$weights));sse<-vapply(nulls,function(z)z$sse,0.)
  message(w$condition," ",w$trait,": scanning measured phenotype + ",nnull," neutral calibration and ",nvalidate," independent validation phenotypes")
  observed<-NULL;weights<-matrix(0,M,ncol(E))
  # Identical source P3D discovery procedure in observed and every simulated trait.
  for(first in seq.int(1L,M,by=2048L)) {
    at<-seq.int(first,min(M,first+2047L))
    result<-spectral_scan(B[,at,drop=FALSE],W,E,sse,norms[at],r-1L)
    keep<-is.finite(result$p)&result$p<ctrl$p_threshold
    beta<-result$beta;beta[!keep]<-0;weights[at,]<-beta
    q<-data.frame(beta=result$beta[,1],se=result$se[,1],p_value=result$p[,1])
    observed<-rbind(observed,q)
  }
  rm(Y,simulated,latent,E,W,B);invisible(gc())
  markers<-read.csv(file.path(cache,"markers.csv"),stringsAsFactors=FALSE)
  stopifnot(nrow(markers)==M)
  assoc<-cbind(markers,observed,selected=weights[,1]!=0,counted_allele=markers$alt)
  con<-gzfile(file.path(out,"source_associations.csv.gz"),"wt")
  write.csv(assoc,con,row.names=FALSE);close(con)
  write.csv(assoc[assoc$selected,,drop=FALSE],file.path(out,"score_loci.csv"),row.names=FALSE)
  stats<-contrast_stats(weights,ordinary,conditional,Iu,Ic,temp,variance_factors,ctrl$min_score_loci,environment_names)
  # Matched-locus null is a separate diagnostic; it does not replace the
  # source-conditioned, effect-estimation-aware pipeline null.
  selected<-which(weights[,1]!=0);bucket<-paste(markers$chromosome,pmin(19L,floor(frequency*20)),sep=":")
  matched<-matched_controls(weights[,1],bucket,ctrl$matched_replicates)
  matched_stats<-if(matched$status=="ok")contrast_stats(matched$weights,ordinary,conditional,Iu,Ic,temp,variance_factors,ctrl$min_score_loci,environment_names) else list(tests=matrix(NA_real_,length(environment_names)+2L,0,dimnames=list(rownames(stats$tests),NULL)))
  calibration<-seq.int(2L,nnull+1L);validation<-seq.int(nnull+2L,nnull+nvalidate+1L)
  tests<-list();null_table<-list()
  for(j in seq_len(nrow(stats$tests))) {
    z<-stats$tests[j,];emp<-empirical_p(z[1],z[calibration]);vps<-vapply(z[validation],empirical_p,0.,null=z[calibration])
    rejected<-sum(vps<=.05);ci<-wilson(rejected,nvalidate)
    usable<-mean(stats$good[calibration]);calibration_pass<-rejected/nvalidate<=.10 && usable>=.8
    status<-if(stats$good[1])"ok" else "insufficient_loci"
    tests[[j]]<-data.frame(condition=w$condition,trait=w$trait,test=rownames(stats$tests)[j],status=status,
      n_source=N,n_target_scored=nt,n_target_analyzed=d$n_target_analyzed,groups=d$groups,n_selected=stats$loci[1],statistic=if(status=="ok")z[1] else NA_real_,
      pipeline_empirical_p=if(status=="ok")emp else NA_real_,matched_locus_empirical_p=if(status=="ok" && matched$status=="ok")empirical_p(z[1],matched_stats$tests[j,]) else NA_real_,
      matched_locus_status=matched$status,matched_locus_reason=matched$reason,
      conditional_gls_slope_per_C=if(j>=3 && status=="ok" && environment_units[j-2]=="degree_C")stats$slopes[j-2,1] else NA_real_,
      conditional_gls_slope_per_unit=if(j>=3 && status=="ok")stats$slopes[j-2,1] else NA_real_,
      environment_unit=if(j>=3)environment_units[j-2] else "not_applicable",
      conditional_gls_correlation=if(j>=3 && status=="ok")stats$correlations[j-2,1] else NA_real_,
      calibration_replicates=nnull,validation_replicates=nvalidate,validation_null_rejection_rate=rejected/nvalidate,
      rejection_rate_ci_low=ci[1],rejection_rate_ci_high=ci[2],usable_null_fraction=usable,calibration_pass=calibration_pass,
      empirical_p_resolution=1/(nnull+1),primary_priority=w$primary_priority)
    null_table[[j]]<-data.frame(test=rownames(stats$tests)[j],replicate=seq_len(nnull+nvalidate),
      role=c(rep("calibration",nnull),rep("validation",nvalidate)),statistic=z[-1],n_selected=stats$loci[-1],
      variance_factor=stats$variance[-1])
  }
  write.csv(do.call(rbind,tests),file.path(out,"tests.csv"),row.names=FALSE)
  write.csv(do.call(rbind,null_table),file.path(out,"neutral_statistics.csv"),row.names=FALSE)
  write.csv(data.frame(replicate=seq_len(ncol(matched_stats$tests)),t(matched_stats$tests)),file.path(out,"matched_statistics.csv"),row.names=FALSE)
  # Preserve reusable score contrasts so future exposures do not require
  # repeating phenotype simulation, effect estimation, or score construction.
  for(name in c("ordinary","conditional")) {
    con<-file(file.path(out,paste0(name,"_draw_contrasts.f64")),"wb")
    writeBin(as.numeric(stats[[paste0(name,"_contrasts")]]),con,size=8,endian="little");close(con)
  }
  write.csv(data.frame(replicate=0:(nnull+nvalidate),role=c("observed",rep("calibration",nnull),rep("validation",nvalidate)),
      n_selected=stats$loci,variance_factor=stats$variance),file.path(out,"contrast_draw_index.csv"),row.names=FALSE)
  wj(list(contrasts=k,draws=nnull+nvalidate+1,layout="little-endian float64; contrast varies fastest within each draw",
      environment_names=environment_names),file.path(out,"contrast_draws.json"))
  Gs<-get("source_dosages",N,M);Gt<-get("target_dosages",nt,M)
  source_score<-drop(Gs%*%weights[,1]);target_score<-drop(Gt%*%weights[,1])
  target_ids<-js(file.path(root,"target_ids.json"));excluded<-js(file.path(root,"genotypes/excluded_target_ids.json"))
  write.csv(data.frame(sample=target_ids,additive_score=target_score,excluded_near_match=target_ids%in%excluded),file.path(out,"target_additive_scores.csv"),row.names=FALSE)
  write.csv(data.frame(sample=ids,additive_score=source_score),file.path(out,"source_additive_scores.csv"),row.names=FALSE)
  groups<-read.csv(if(file.exists(file.path(root,"climate_groups.csv")))file.path(root,"climate_groups.csv") else file.path(root,"genotypes/groups.csv"))
  group_score<-drop(get("group_dosages",d$groups,M)%*%weights[,1])
  write.csv(cbind(groups,additive_score=group_score),file.path(out,"geographic_group_scores.csv"),row.names=FALSE)
  summary<-data.frame(condition=w$condition,trait=w$trait,n_source=N,n_target_scored=nt,n_target_analyzed=d$n_target_analyzed,groups=d$groups,
    source_discovery_markers=M,drift_reference_markers=d$n_reference,n_selected=stats$loci[1],score_variance_factor=stats$variance[1],
    source_Vu=observed_null$Vu,source_Ve=observed_null$Ve,source_delta=observed_null$delta,
    target_score_sd=sd(target_score),source_score_sd=sd(source_score),
    target_accuracy_available=FALSE,status=if(stats$good[1])"ok" else "insufficient_loci")
  write.csv(summary,file.path(out,"summary.csv"),row.names=FALSE)
  wj(list(Vu=observed_null$Vu,Ve=observed_null$Ve,delta=observed_null$delta,fixed_effects=as.numeric(beta_fixed),
      session=capture.output(sessionInfo()),source_null="Fitted additive mixed model with observed source fixed PC effects; independent random genetic/residual draws; REML and source GWAS repeated for every draw",
      interpretation="Exploratory score tests; covariance extension and geographic grouping require caution"),file.path(out,"details.json"))
  files<-list.files(out,full.names=TRUE)
  hashes<-setNames(lapply(files,hash_file),basename(files))
  worker_path<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
  wj(list(complete=TRUE,manifest_sha256=hash_file(file.path(root,"manifest.json")),files=hashes,
      worker_code_sha256=if(!is.na(worker_path) && file.exists(worker_path))hash_file(worker_path) else NA_character_,
      diagnostic_policy="Unavailable matched-locus bins do not invalidate primary pipeline tests; no bin relaxation or replacement sampling"),file.path(out,"complete.json"))
  print(do.call(rbind,tests))
}

if(sys.nframe()==0L) {
  args<-commandArgs(TRUE);stopifnot(length(args)==2L)
  run_adaptation(args[1],as.integer(args[2]))
}
