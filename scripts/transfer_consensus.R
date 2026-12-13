# One source-trained convex combination, one exploratory target score scan.
source("R/preprocessing.R")
source("R/models.R")
source("R/experiments.R")
source("scripts/read_maize_panel.R")
source("scripts/arabidopsis_d13c_gwas.R")

source("R/stacking.R")

transfer_consensus <- function(trait=c("raffinose","maize","phosphorus"),task="all",
    out=NULL,run=NULL) {
  trait <- match.arg(trait)
  phosphorus <- trait=="phosphorus"
  maize <- trait!="raffinose"
  models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
  if(is.null(out)) out <- file.path(getwd(),paste0(trait,"-consensus-v1"))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  csv <- function(x,name) write.csv(x,file.path(out,paste0(name,".csv")),row.names=FALSE)
  if(maize) {
    run <- if(phosphorus) "../maize-phosphorus-417" else "../maize-dta-85891"
    panel <- read_maize_panel("../maize-panel-417")
    X <- panel$X; map <- panel$markers
    ph <- read.csv(if(phosphorus) file.path(run,"sample_matches.csv") else "../Ames_Goodman/maize-dta-regional-transfer-15498688458a5/phenotype_qc.csv",
                   colClasses=c(sample="character"))
    stopifnot(!anyDuplicated(ph$sample),setequal(ph$sample,rownames(X)))
    ph <- ph[match(rownames(X),ph$sample),]
    stopifnot(identical(ph$role=="source_train",panel$samples$panel=="Ames"),ncol(X)==85891)
    if(phosphorus) {
      ph$included <- ph$status=="matched_provisional"
      stopifnot(!anyDuplicated(ph$workbook_row[ph$included]),all(ph$match_count[ph$included]==1))
      ph$role[ph$role=="source_train" & !ph$included] <- "excluded"
    }
    y <- setNames(if(phosphorus) ph$P else ph$DTA,ph$sample)
    y[!ph$included] <- NA_real_
    controls <- setNames(lapply(models,function(m) if(m %in% c("cnn","dnn","rnn"))
      list(epochs=100L,patience=15L,batch_size=32L,learning_rate=.001,verbose=0L) else list()),models)
    inputs <- c("../maize-panel-417/matrix.f32","../maize-panel-417/markers.csv")
  } else {
    if(is.null(run)) run <- Sys.glob("~/Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-raffinose-32c-ld/atpoly-raffinose-32c-genomewide-ld-external-models-*")
    stopifnot(length(run)==1)
    inputs <- file.path(run,"inputs",c("genotypes.tsv","map.csv"))
    d <- data.table::fread(inputs[1],check.names=FALSE,na.strings="NA",colClasses=list(character=1))
    X <- as.matrix(d[,-1,with=FALSE]);rownames(X) <- d[[1]];rm(d)
    map <- read.csv(inputs[2],colClasses=c("character","character","numeric","character"))
    ph <- read.csv(file.path(run,"inputs/phenotypes.csv"),colClasses=c("character","numeric","character"))
    y <- setNames(ph$RAFFINOSE_32C,ph$sample)
    controls <- readRDS(file.path(run,"settings.rds"))$controls
    prep <- readRDS(file.path(run,"preprocessing.rds"))
    stopifnot(length(prep$markers)==82882)
  }
  ids <- ph$sample[ph$role=="source_train"]
  test <- ph$sample[ph$role=="target_test"]
  Y <- y[ids]
  stopifnot(identical(ph$sample,rownames(X)),!anyDuplicated(ph$sample),identical(colnames(X),map$marker),
    all(is.finite(Y)),length(ids)==if(phosphorus) 1455 else if(maize) 1942 else 207,length(test)==if(maize) 207 else 194,
    sum(is.finite(y[test]))==if(phosphorus) 168 else if(maize) 206 else 43)
  if(!maize) stopifnot(setequal(ids,prep$split$train_ids),setequal(test,prep$split$test_ids))
  set.seed(123)
  fold <- setNames(sample(rep(1:5,length.out=length(ids))),ids)
  sig <- list(fold=fold,Y=Y,controls=controls,md5=tools::md5sum(c(inputs,"R/models.R",
    "R/preprocessing.R","R/experiments.R","scripts/transfer_consensus.R",file.path(run,"target_predictions.csv"))))
  stopifnot(!anyNA(sig$md5))
  path <- function(i) file.path(out,sprintf("fit_%02d.rds",i))
  if(task=="check") return(invisible(list(source=length(ids),target=length(test),measured=sum(is.finite(y[test])),markers=ncol(X))))
  if(task!="combine") {
    tasks <- if(task=="all") 1:45 else as.integer(task)
    stopifnot(all(tasks %in% 1:45))
    last <- 0
    for(i in tasks) {
      k <- (i-1)%/%9+1
      m <- models[(i-1)%%9+1]
      if(file.exists(path(i))) {
        stopifnot(identical(readRDS(path(i))$sig,sig))
        next
      }
      tr <- ids[fold!=k]; va <- ids[fold==k]
      if(last!=k) {
        if(maize) {
          A <- X[tr,,drop=FALSE]
          stopifnot(all(is.finite(A)))
          keep <- apply(A,2,var)>1e-12
          if(phosphorus) {
            freq <- colMeans(A)/2
            keep <- keep & pmin(freq,1-freq)>=.01
          }
          p <- list(X_train=A[,keep,drop=FALSE],X_test=X[va,keep,drop=FALSE],y_train=Y[tr],
            y_test=setNames(rep(NA_real_,length(va)),va),map=map[keep,],markers=map$marker[keep])
          rm(A)
        } else {
          labels <- Y; labels[va] <- NA_real_
          p <- .gp_prepare_ids(X,labels,tr,va,map,"dosage012","all",list(max_missing=.05,min_maf=.01),123L)
        }
        last <- k
      }
      stopifnot(all(is.na(p$y_test)),!length(intersect(tr,c(va,test))))
      message(trait," fold ",k,"/5 ",m)
      pred <- gp_fit(p,m,123L,controls[[m]],score=FALSE)$predictions
      stopifnot(identical(pred$sample,va),all(is.finite(pred$predicted)))
      saveRDS(list(sig=sig,m=m,k=k,pred=pred),paste0(path(i),".tmp"))
      stopifnot(file.rename(paste0(path(i),".tmp"),path(i)))
      if(m %in% c("dnn","cnn","rnn")) keras3::clear_session()
      invisible(gc())
    }
    if(task!="all") return(invisible(NULL))
  }
  O <- matrix(NA_real_,length(ids),9,dimnames=list(ids,models))
  for(i in 1:45) {
    a <- readRDS(path(i))
    stopifnot(identical(a$sig,sig),identical(a$pred$sample,ids[fold==a$k]))
    O[a$pred$sample,a$m] <- a$pred$predicted
  }

  csv(data.frame(sample=ids,fold,observed=Y,O),"oof")

  d <- read.csv(file.path(run,"target_predictions.csv"),colClasses=c(sample="character"))
  Tmat <- sapply(models,function(m) {
    z <- d[d$model==m,]
    stopifnot(!anyDuplicated(z$sample),setequal(z$sample,test))
    z <- z[match(test,z$sample),]
    stopifnot(isTRUE(all.equal(z$observed,unname(y[test]))),all(is.finite(z$predicted)))
    z$predicted
  })
  rownames(Tmat) <- test
  stack <- gp_constrained_stack(O,Y,Tmat)
  w <- stack$weights
  csv(data.frame(model=models,weight=w),"weights")
  print(w)
  score <- stack$predictions
  ok <- is.finite(y[test])
  csv(data.frame(sample=test,observed=y[test],predicted=score),"target_predictions")
  P <- cbind(Tmat,constrained=score)
  metrics <- do.call(rbind,lapply(colnames(P),function(m) data.frame(model=m,
    gp_metrics(y[test][ok],P[ok,m]),bias=mean(P[ok,m]-y[test][ok]))))
  csv(metrics,"metrics"); print(metrics)
  stopifnot(sd(score)>0)
  if(maize) {
    scan <- test[ok]
    G <- X[scan,,drop=FALSE]
    if(phosphorus) {
      qc <- read.csv(file.path(run,"phosphorus_marker_qc.csv"))
      stopifnot(identical(qc$marker,map$marker),sum(qc$kept)==82289)
      G <- G[,qc$kept,drop=FALSE]
      map <- map[qc$kept,]
      map$ames_maf <- qc$maf[qc$kept]
    }
    source("scripts/maize_consensus_scan.R",local=TRUE)
  } else {
    scan <- sort(test)
    j <- match(prep$markers,map$marker)
    stopifnot(!anyNA(j))
    report <- .d13c_score_scans(X[scan,j,drop=FALSE],data.frame(constrained=score[scan],row.names=scan),map[j,],out)
    stopifnot(report$status=="ok")
  }
  print(report)
  invisible(list(weights=w,metrics=metrics,gwas=report,out=out))
}
