# Tiny synthetic rrBLUP fits only. Never reads any project genotype/phenotype files.
source("R/preprocessing.R");source("R/models.R");source("R/experiments.R")
options(predictotype.external_define_only=TRUE)
source("examples/arabidopsis_atpoly_external_models.R")
set.seed(901)
X <- matrix(sample(0:2,32*8,replace=TRUE),32,8,
            dimnames=list(paste0("s",1:32),paste0("v",1:8)))
y <- setNames(2+X[,1]+rnorm(32),rownames(X))
train <- rownames(X)[1:24];target <- rownames(X)[25:32]
p <- .gp_prepare_ids(X,y,train,target,NULL,"dosage012","all",list(),123L)
original <- gp_fit(p,"rrblup")
p$y_test[] <- NA_real_
masked <- gp_fit(p,"rrblup",score=FALSE)
stopifnot(is.null(masked$metrics),all(is.na(masked$predictions$observed)),
          nrow(masked$predictions)==8L,
          isTRUE(all.equal(original$val_predicted,masked$val_predicted,tolerance=1e-12)))
stopifnot(inherits(try(gp_fit(p,"rrblup"),silent=TRUE),"try-error"))
known <- original$predictions$observed;known[5:8] <- NA_real_
m <- .external_metrics(known,masked$val_predicted)
expected <- gp_metrics(known[1:4],masked$val_predicted[1:4])
stopifnot(m$n==4L,m$n_predicted==8L,
          isTRUE(all.equal(m$rmse,expected$rmse)),
          isTRUE(all.equal(m$bias,mean(masked$val_predicted[1:4]-known[1:4]))))
cat("Unmeasured targets remain NA, receive predictions, and are excluded from accuracy metrics.\n")
