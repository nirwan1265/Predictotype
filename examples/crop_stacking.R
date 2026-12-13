# Reuse the original eight external predictions per split. Add LASSO for the
# nine-model experiment. No target outcomes are passed to either fitting stage.
source("R/preprocessing.R")
source("R/models.R")
source("R/experiments.R")

crop_stack <- function(crop=c("rice","wheat"), ensemble=FALSE, splits=1:5,
                       root=getwd(), out=file.path(root,paste0(crop[1],"-stacking-v1"))) {
  crop <- match.arg(crop)
  stopifnot(is.logical(ensemble),length(ensemble)==1,!is.na(ensemble),
            length(splits)>0,all(splits %in% 1:5),!anyDuplicated(splits))
  dirs <- sapply(c("ml","dnn","cnn","rnn"),function(m) {
    paths <- Sys.glob(file.path(root,paste0(crop,"-",m,"-five-splits-*")))
    if(length(paths)!=1) stop("Expected one original run for ",crop," ",m)
    paths
  })
  input <- file.path(dirs["ml"],"input_data.rds")
  stopifnot(unname(tools::md5sum(input))==read.csv(file.path(dirs["ml"],"input_checksum.csv"))$md5)
  data <- readRDS(input)
  cfg <- readRDS(file.path(dirs["ml"],"config.rds"))
  for(m in names(dirs)[-1]) {
    cfg$controls[[m]] <- readRDS(file.path(dirs[m],"config.rds"))$controls
    cfg$controls[[m]]$verbose <- 0L
  }
  cfg$controls$lasso <- list(nfolds=5L)
  models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
  saved <- do.call(rbind,lapply(names(dirs),function(m) {
    z <- read.csv(file.path(dirs[m],"test_predictions.csv"),colClasses=c(sample="character"))
    if(m=="ml") z else z[z$model==m,]
  }))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  files <- tools::md5sum(c(input,"R/models.R","R/experiments.R","R/preprocessing.R",
    "examples/crop_stacking.R",file.path(dirs,"test_predictions.csv")))
  one <- function(i) {
    seed <- cfg$seeds[i]
    tag <- sprintf("split_%02d_seed_%d",i,seed)
    folder <- file.path(out,tag)
    dir.create(folder,showWarnings=FALSE)
    save_csv <- function(x,name) write.csv(x,file.path(folder,paste0(name,".csv")),row.names=FALSE)
    split <- read.csv(file.path(dirs["ml"],tag,"sample_split.csv"),colClasses="character")
    ids <- split$sample[split$set=="train"]
    test <- split$sample[split$set=="test"]
    y <- data$y
    stopifnot(!anyDuplicated(split$sample),setequal(c(ids,test),names(y)[is.finite(y)]))
    Tmat <- sapply(setdiff(models,"lasso"),function(m) {
      z <- saved[saved$split==i & saved$seed==seed & saved$model==m,]
      stopifnot(!anyDuplicated(z$sample),setequal(z$sample,test))
      z <- z[match(test,z$sample),]
      stopifnot(all(abs(z$observed-y[test])<1e-6),all(is.finite(z$predicted)))
      z$predicted
    })
    rownames(Tmat) <- test
    evaluate <- function(P) {
      save_csv(data.frame(sample=test,observed=y[test],P),if(ensemble) "predictions" else "preview")
      do.call(rbind,lapply(colnames(P),function(m)
        data.frame(split=i,seed=seed,model=m,gp_metrics(y[test],P[,m]),bias=mean(P[,m]-y[test]))))
    }
    if(!ensemble) return(evaluate(cbind(Tmat,mean_eight=rowMeans(Tmat))))
    set.seed(seed)
    fold <- setNames(sample(rep(1:5,length.out=length(ids))),ids)
    save_csv(data.frame(sample=ids,fold=fold),"folds")
    signature <- list(files=files,cfg=cfg,fold=fold,test=test)
    prepare <- function(tr,va) {
      labels <- y
      labels[setdiff(names(labels),tr)] <- NA_real_
      .gp_prepare_ids(data$X,labels,tr,va,data$map,data$encoding,"all",
                      list(max_missing=cfg$max_missing,min_maf=cfg$min_maf),seed)
    }
    fit <- function(m,k,va,p) {
      path <- file.path(folder,paste0("fold",k,"_",m,".rds"))
      if(!file.exists(path)) {
        message(crop," split ",i," fold ",k," ",m)
        pred <- gp_fit(p,m,seed,cfg$controls[[m]],score=FALSE)$predictions
        stopifnot(all(is.finite(pred$predicted)))
        saveRDS(list(signature=signature,pred=pred),paste0(path,".tmp"))
        stopifnot(file.rename(paste0(path,".tmp"),path))
        if(m %in% c("dnn","cnn","rnn")) keras3::clear_session()
      }
      a <- readRDS(path)
      stopifnot(identical(a$signature,signature),setequal(va,a$pred$sample),!anyDuplicated(a$pred$sample))
      a$pred$predicted[match(va,a$pred$sample)]
    }
    Tmat <- cbind(Tmat,lasso=fit("lasso",0,test,prepare(ids,test)))[,models]
    O <- matrix(NA_real_,length(ids),9,dimnames=list(ids,models))
    for(k in 1:5) {
      valid <- ids[fold==k]
      p <- prepare(ids[fold!=k],valid)
      for(m in models) O[valid,m] <- fit(m,k,valid,p)
      invisible(gc())
    }
    P <- cbind(Tmat,simple_mean=rowMeans(Tmat))
    stopifnot(all(is.finite(O)))
    Y <- y[ids]
    save_csv(data.frame(sample=ids,fold=fold,observed=Y,O),"oof")
    write.csv(cor(O-Y),file.path(folder,"oof_error_cor.csv"))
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
  metrics <- do.call(rbind,lapply(splits,one))
  summary <- do.call(rbind,lapply(split(metrics,metrics$model),function(z)
    data.frame(model=z$model[1],splits=nrow(z),r=mean(z$correlation),r_sd=sd(z$correlation),
               rmse=mean(z$rmse),mae=mean(z$mae),bias=mean(z$bias))))
  summary <- summary[order(-summary$r),]
  prefix <- if(ensemble) "ensemble" else "preview"
  if(!identical(splits,1:5)) prefix <- paste(prefix,paste(splits,collapse="-"),sep="_")
  write.csv(metrics,file.path(out,paste0(prefix,"_metrics.csv")),row.names=FALSE)
  write.csv(summary,file.path(out,paste0(prefix,"_summary.csv")),row.names=FALSE)
  print(summary,row.names=FALSE)
  invisible(list(summary=summary,metrics=metrics,out=out))
}
