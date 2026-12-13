# Run from repository root. Default is a no-training baseline.
ft10_stack <- function(train=FALSE, run=Sys.getenv("FT10_RUN", path.expand(
  "~/Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-ld-gwas-rrblup-comparison/atpoly-genomewide-ld-external-models-15498ef32d30"))) {
  cfg <- readRDS(file.path(run,"settings.rds"))
  models <- cfg$models
  out <- file.path(getwd(),"arabidopsis-ft10-stacking-v1")
  dir.create(out,showWarnings=FALSE)
  save_csv <- function(x,name) write.csv(x,file.path(out,paste0(name,".csv")),row.names=FALSE)
  d <- read.csv(file.path(run,"target_predictions.csv"),colClasses=c("character","character","numeric","numeric"))
  inputs <- file.path(run,"inputs")
  ph <- read.csv(file.path(inputs,"phenotypes.csv"),colClasses=c("character","numeric","character"))
  ids <- ph$sample[ph$role=="source_train"]
  test <- ph$sample[ph$role=="target_test"]
  y <- setNames(ph$FT10,ph$sample)
  stopifnot(length(models)==9,!anyDuplicated(ph$sample),length(ids)==868,length(test)==194,
            all(is.finite(y)),!anyDuplicated(models))
  Tmat <- sapply(models,function(m) {
    z <- d[d$model==m,]
    stopifnot(!anyDuplicated(z$sample),setequal(z$sample,test))
    z <- z[match(test,z$sample),]
    stopifnot(all(abs(z$observed-y[test])<1e-7))
    z$predicted
  })
  rownames(Tmat) <- test
  stopifnot(all(is.finite(Tmat)))
  P <- cbind(Tmat,simple_mean=rowMeans(Tmat))
  evaluate <- function(P) {
    errors <- P-y[test]
    metrics <- data.frame(model=colnames(P),r=drop(cor(P,y[test])),rmse=sqrt(colMeans(errors^2)),
                          mae=colMeans(abs(errors)),bias=colMeans(errors))
    metrics <- metrics[order(metrics$rmse),]
    save_csv(metrics,if(train) "metrics" else "baseline_metrics")
    save_csv(data.frame(sample=test,observed=y[test],P),if(train) "predictions" else "baseline_predictions")
    print(metrics,row.names=FALSE)
    message("Results in ",out)
    invisible(metrics)
  }
  write.csv(cor(Tmat),file.path(out,"prediction_cor.csv"))
  write.csv(cor(Tmat-y[test]),file.path(out,"error_cor.csv"))
  if(!train) return(evaluate(P))
  source("R/preprocessing.R")
  source("R/models.R")
  source("R/experiments.R")
  set.seed(123)
  fold <- setNames(sample(rep(1:5,length.out=length(ids))),ids)
  save_csv(data.frame(sample=ids,fold=fold),"folds")
  map <- read.csv(file.path(inputs,"map.csv"),colClasses=c("character","character","numeric","character"))
  dat <- data.table::fread(file.path(inputs,"genotypes.tsv"),check.names=FALSE,
                           na.strings="NA",colClasses=list(character=1))
  X <- as.matrix(dat[,-1,with=FALSE])
  rownames(X) <- dat[[1]]
  rm(dat)
  stopifnot(identical(rownames(X),ph$sample),identical(colnames(X),map$marker))
  X <- X[ids,,drop=FALSE]
  O <- matrix(NA_real_,length(ids),9,dimnames=list(ids,models))
  signature <- list(fold=fold,y=y[ids],settings=cfg,files=tools::md5sum(c(
    file.path(inputs,c("map.csv","genotypes.tsv")),"R/models.R","R/preprocessing.R","R/experiments.R")))
  for(k in 1:5) {
    valid <- ids[fold==k]
    p <- NULL
    for(m in models) {
      path <- file.path(out,paste0("fold",k,"_",m,".rds"))
      if(!file.exists(path)) {
        if(is.null(p)) {
          p <- .gp_prepare_ids(X,y[ids],ids[fold!=k],valid,map,"dosage012","all",
                               list(max_missing=.05,min_maf=.01),123L)
          p$y_test[] <- NA_real_
        }
        message("Fold ",k,"/5 ",m)
        pred <- gp_fit(p,m,123L,cfg$controls[[m]],score=FALSE)$predictions
        saveRDS(list(signature=signature,pred=pred),paste0(path,".tmp"))
        stopifnot(file.rename(paste0(path,".tmp"),path))
        if(m %in% c("dnn","cnn","rnn")) keras3::clear_session()
        invisible(gc())
      }
      a <- readRDS(path)
      stopifnot(identical(a$signature,signature),setequal(valid,a$pred$sample),!anyDuplicated(a$pred$sample))
      O[valid,m] <- a$pred$predicted[match(valid,a$pred$sample)]
    }
    rm(p); invisible(gc())
  }
  stopifnot(all(is.finite(O)))
  Y <- y[ids]
  save_csv(data.frame(sample=ids,fold=fold,observed=Y,O),"oof")
  write.csv(cor(O-Y),file.path(out,"oof_error_cor.csv"))
  w <- 1/pmax(colMeans((O-Y)^2),1e-12)
  w <- w/sum(w)
  q <- quadprog::solve.QP(crossprod(O)+diag(1e-7,9),drop(crossprod(O,Y)),
                          cbind(1,diag(9)),c(1,rep(0,9)),meq=1)$solution
  stopifnot(abs(sum(q)-1)<1e-6,min(q)>-1e-6)
  Z <- scale(O)
  stopifnot(all(is.finite(Z)))
  U <- scale(Tmat,attr(Z,"scaled:center"),attr(Z,"scaled:scale"))
  # Fixed ridge penalty of 0.01 on standardized predictors, mean squared loss.
  b <- solve(crossprod(Z)+diag(.01*nrow(Z),9),crossprod(Z,Y-mean(Y)))
  save_csv(data.frame(model=models,inverse_mse=w,constrained=q,ridge_standardized=drop(b)),"weights")
  rf <- ranger::ranger(x=as.data.frame(O),y=as.numeric(Y),num.trees=500,
                       min.node.size=10,mtry=3,seed=123)
  nn <- gp_fit(list(X_train=O,X_test=Tmat,y_train=Y,y_test=setNames(rep(NA_real_,length(test)),test)),
    "dnn",123L,list(hidden_units=c(16L,8L),dropout=.15,l2=.001,learning_rate=.001,
    epochs=200L,patience=20L,batch_size=32L),score=FALSE)$predictions
  P <- cbind(P,inverse_mse=drop(Tmat%*%w),constrained=drop(Tmat%*%q),
    ridge=drop(U%*%b)+mean(Y),rf_stack=predict(rf,as.data.frame(Tmat))$predictions,
    dnn_stack=nn$predicted[match(test,nn$sample)])
  stopifnot(all(is.finite(P)))
  evaluate(P)
}
