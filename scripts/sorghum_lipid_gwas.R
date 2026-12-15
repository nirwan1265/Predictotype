# Cached spectral REML/P3D mixed-model scans; target score outcomes only.
# Sourcing defines functions without launching a real scan.

spectral_null <- function(yrot,eigenvalues) {
  stopifnot(length(yrot)==length(eigenvalues),all(is.finite(yrot)),all(eigenvalues>=0))
  r <- length(yrot)
  objective <- function(theta) {
    variance <- eigenvalues+exp(theta)
    sse <- sum(yrot^2/variance)
    if(!is.finite(sse)||sse<=0) return(Inf)
    .5*(sum(log(variance))+r*log(sse/r))
  }
  grid <- seq(log(1e-9),log(1e9),length.out=81)
  values <- vapply(grid,objective,0.);best <- which.min(values)
  interval <- grid[c(max(1L,best-1L),min(length(grid),best+1L))]
  opt <- optimize(objective,interval=interval,tol=1e-9)
  candidates <- c(grid[best],opt$minimum,grid[1],tail(grid,1))
  theta <- candidates[which.min(vapply(candidates,objective,0.))]
  delta <- exp(theta);weights <- 1/(eigenvalues+delta);sse <- sum(yrot^2*weights)
  list(delta=delta,weights=weights,sse=sse,Vu=sse/r,Ve=delta*sse/r,objective=objective(theta))
}

spectral_scan <- function(B,W,E,sse,norms,df) {
  # B: residual-basis coordinates x markers; W/E: coordinates x outcomes.
  stopifnot(nrow(B)==nrow(W),identical(dim(W),dim(E)),ncol(B)==length(norms))
  information <- crossprod(B^2,W);numerator <- crossprod(B,W*E)
  tolerance <- outer(pmax(1,norms),apply(W,2,max))*1e-10
  good <- is.finite(information)&information>tolerance
  residual <- matrix(rep(sse,each=ncol(B)),nrow=ncol(B))-numerator^2/information
  bound <- matrix(rep(sse,each=ncol(B)),nrow=ncol(B))
  if(any(residual[good] < -1e-8*bound[good])) stop("Negative GLS residual sum of squares")
  residual[good] <- pmax(0,residual[good])
  beta <- se <- p <- matrix(NA_real_,nrow=ncol(B),ncol=ncol(W))
  beta[good] <- numerator[good]/information[good]
  se[good] <- sqrt(residual[good]/df/information[good])
  F <- numerator[good]^2/(information[good]*residual[good]/df)
  p[good] <- stats::pf(F,1,df,lower.tail=FALSE)
  list(beta=beta,se=se,p=p)
}

run_batch <- function(root,task) {
  stopifnot(requireNamespace("jsonlite",quietly=TRUE),requireNamespace("data.table",quietly=TRUE))
  stopifnot(nzchar(Sys.which("gzip")))
  root <- normalizePath(root,mustWork=TRUE)
  m <- jsonlite::fromJSON(file.path(root,"manifest.json"));d <- jsonlite::fromJSON(file.path(root,"design.json"))
  tasks <- read.csv(file.path(root,"tasks.csv"),stringsAsFactors=FALSE);w <- tasks[match(task,tasks$task),,drop=FALSE]
  stopifnot(nrow(w)==1L,!anyNA(w));out <- file.path(root,"batches",as.character(task))
  signature <- unname(tools::md5sum(file.path(root,"manifest.json")))
  if(file.exists(file.path(out,"complete.json"))) {
    prior <- jsonlite::fromJSON(file.path(out,"complete.json"))
    stopifnot(identical(prior$manifest_md5,signature),identical(prior$summary_md5,unname(tools::md5sum(file.path(out,"scan_summary.csv")))))
    return(invisible(NULL))
  }
  if(dir.exists(out)) stop("Incomplete batch directory exists; preserve and inspect before retrying")
  dir.create(out,recursive=TRUE)
  write_json <- function(x,p) jsonlite::write_json(x,p,auto_unbox=TRUE,pretty=TRUE,na="null")
  write_gzip <- function(x,path) {
    temporary <- paste0(path,".plain.tmp")
    data.table::fwrite(x,temporary,sep="\t",compress="none",na="NA")
    status <- system2("gzip",c("-1","-n","-f",shQuote(temporary)))
    if(status!=0L||!file.rename(paste0(temporary,".gz"),path))stop("Could not finalize compressed associations")
  }
  tryCatch({
    catalog <- read.csv(file.path(root,"outcomes.csv"),stringsAsFactors=FALSE)
    indices <- seq.int(w$first,w$last);catalog <- catalog[indices,,drop=FALSE]
    read_numeric <- function(path,n) {
      con <- file(path,"rb");on.exit(close(con));v <- readBin(con,"numeric",n=n,size=8,endian="little")
      if(length(v)!=n)stop("Truncated numeric design file");v
    }
    U <- matrix(read_numeric(file.path(root,"basis.f64"),d$n*d$rank),nrow=d$n)
    eig <- read_numeric(file.path(root,"eigenvalues.f64"),d$rank)
    path <- file.path(root,"inputs",paste0(w$condition,"_",w$model,".f64"))
    con <- file(path,"rb");seek(con,where=8*d$n*(w$first-1),origin="start")
    raw <- readBin(con,"numeric",n=d$n*length(indices),size=8,endian="little");close(con)
    if(length(raw)!=d$n*length(indices)) stop("Truncated phenotype file")
    Y <- matrix(raw,nrow=d$n);stopifnot(all(is.finite(Y)))
    count <- ncol(Y);scales <- apply(Y,2,sd);status <- rep("ok",count);reason <- rep("",count)
    R <- matrix(0,nrow=d$rank,ncol=count);nulls <- vector("list",count)
    for(j in seq_len(count)) {
      if(!is.finite(scales[j])||scales[j]<=m$controls$min_sd_relative*max(1,max(abs(Y[,j])))) {
        status[j]<-"skipped_constant";reason[j]<-"Constant or below relative numerical-variation threshold";next
      }
      R[,j] <- drop(crossprod(U,(Y[,j]-mean(Y[,j]))/scales[j]))
      if(sum(R[,j]^2)<=1e-12*(d$n-1)) {
        status[j]<-"skipped_covariate_explained";reason[j]<-"Fixed population covariates explain score variation";next
      }
      nulls[[j]] <- spectral_null(R[,j],eig)
    }
    active <- which(status=="ok")
    markers <- data.table::fread(file.path(root,"markers.csv"),data.table=FALSE,showProgress=FALSE)
    stopifnot(nrow(markers)==d$markers)
    P <- Beta <- SE <- matrix(NA_real_,nrow=d$markers,ncol=count)
    if(length(active)) {
      W <- do.call(cbind,lapply(nulls[active],function(x)x$weights));sse <- vapply(nulls[active],function(x)x$sse,0.)
      offset <- 0L
      for(chromosome in 1:10) {
        folder <- file.path(root,"chromosomes",chromosome);meta <- jsonlite::fromJSON(file.path(folder,"rotation_complete.json"))
        con <- file(file.path(folder,"projected.f64"),"rb");nc <- file(file.path(folder,"norms.f64"),"rb")
        for(first in seq.int(1,meta$n_markers,by=m$controls$block_size)) {
          n <- min(m$controls$block_size,meta$n_markers-first+1)
          v <- readBin(con,"numeric",n=d$rank*n,size=8,endian="little");norms <- readBin(nc,"numeric",n=n,size=8,endian="little")
          if(length(v)!=d$rank*n||length(norms)!=n)stop("Truncated projected marker block")
          result <- spectral_scan(matrix(v,nrow=d$rank),W,R[,active,drop=FALSE],sse,norms,d$rank-1L)
          at <- offset+seq.int(first,length.out=n)
          P[at,active] <- result$p
          Beta[at,active] <- sweep(result$beta,2,scales[active],"*")
          SE[at,active] <- sweep(result$se,2,scales[active],"*")
        }
        close(con);close(nc);offset <- offset+meta$n_markers
      }
      stopifnot(offset==d$markers)
    }
    summaries <- list()
    for(j in seq_len(count)) {
      dest <- file.path(out,catalog$outcome[j]);dir.create(dest)
      p <- P[,j];q <- p.adjust(p,"BH",n=d$markers)
      primary <- pmin(1,p*d$total_planned_tests);within <- pmin(1,p*d$markers)
      result <- data.frame(markers,beta=Beta[,j],se=SE[,j],p_value=p,p_bonferroni_scan=within,q_bh_scan=q,p_bonferroni_batch=primary)
      if(status[j]=="ok"&&!any(is.finite(p)))stop("No testable markers for a nondegenerate score")
      tested <- is.finite(p)
      write_gzip(result[tested,,drop=FALSE],file.path(dest,"associations.tsv.gz"))
      write_gzip(result[which(primary<.05),,drop=FALSE],file.path(dest,"batch_primary_hits.tsv.gz"))
      write_gzip(result[which(q<.05),,drop=FALSE],file.path(dest,"within_scan_fdr_hits.tsv.gz"))
      best <- if(any(tested))which.min(p) else NA_integer_
      summaries[[j]] <- data.frame(condition=w$condition,model=w$model,outcome=catalog$outcome[j],kind=catalog$kind[j],
        numerator=catalog$numerator[j],denominator=catalog$denominator[j],n=d$n,n_markers=d$markers,n_testable=sum(tested),
        sd_input=scales[j],delta=if(status[j]=="ok")nulls[[j]]$delta else NA_real_,
        Vu=if(status[j]=="ok")nulls[[j]]$Vu*scales[j]^2 else NA_real_,Ve=if(status[j]=="ok")nulls[[j]]$Ve*scales[j]^2 else NA_real_,
        batch_primary_hits=sum(primary<.05,na.rm=TRUE),within_scan_bonferroni_hits=sum(within<.05,na.rm=TRUE),within_scan_fdr_hits=sum(q<.05,na.rm=TRUE),
        top_marker=if(is.na(best))NA_character_ else markers$marker[best],min_p=if(is.na(best))NA_real_ else p[best],status=status[j],reason=reason[j])
    }
    summary <- do.call(rbind,summaries);write.csv(summary,file.path(out,"scan_summary.csv"),row.names=FALSE)
    write_json(list(condition=w$condition,model=w$model,batch=w$batch,outcomes=nrow(summary),null_components=lapply(nulls,function(x)if(is.null(x))NULL else x[c("delta","sse","Vu","Ve","objective")]),
      session=capture.output(sessionInfo())),file.path(out,"details.json"))
    files <- list.files(out,recursive=TRUE,full.names=TRUE)
    inventory <- data.frame(file=substring(files,nchar(out)+2),bytes=file.info(files)$size,md5=unname(tools::md5sum(files)))
    write.csv(inventory,file.path(out,"output_inventory.csv"),row.names=FALSE)
    write_json(list(manifest_md5=signature,summary_md5=unname(tools::md5sum(file.path(out,"scan_summary.csv"))),
      inventory_md5=unname(tools::md5sum(file.path(out,"output_inventory.csv")))),file.path(out,"complete.json"))
    print(summary)
  },error=function(e) {
    write_json(list(condition=w$condition,model=w$model,batch=w$batch,error=conditionMessage(e)),file.path(out,"failure.json"));stop(e)
  })
}

if(sys.nframe()==0L) {
  args <- commandArgs(TRUE);stopifnot(length(args)==2L)
  run_batch(args[1],as.integer(args[2]))
}
