# Package checks never fit models, start Python, or load downloaded datasets.
library(predictotype)
X <- matrix(rep(c(0,1,2,NA), 60), nrow=40,
  dimnames=list(paste0('s',1:40),paste0('m',1:6)))
X[,2] <- rep(c(0,2),20)
y <- setNames(seq_len(40),rownames(X))
p <- gp_prepare(X,y,seed=42)
stopifnot(!length(intersect(p$split$train_ids,p$split$test_ids)),
 all(is.finite(p$X_train)),all(is.finite(p$X_test)))
# A deliberately simple test double isolates orchestration and leakage checks.
# All real preprocessing is retained; no prediction backend is invoked.
ns <- asNamespace('predictotype'); e <- new.env(parent=baseenv())
for (name in ls(ns, all.names=TRUE)) {
 obj <- get(name, ns)
 if (is.function(obj) && identical(environment(obj), ns)) environment(obj) <- e
 assign(name,obj,e)
}
e$seen <- list()
e$gp_fit <- function(prepared, model, seed, control) {
 stopifnot(all(is.finite(prepared$X_train)), all(is.finite(prepared$X_test)))
 e$seen[[length(e$seen)+1L]] <- list(train=rownames(prepared$X_train),
   test=rownames(prepared$X_test), means=prepared$preprocessor$means)
 # lambda=1 predicts a training mean; lambda=100 has a deliberate large offset.
 pred <- rep(mean(prepared$y_train) + (control$lambda - 1), nrow(prepared$X_test))
 list(metrics=gp_metrics(prepared$y_test,pred),predictions=data.frame(
 sample=names(prepared$y_test),observed=as.numeric(prepared$y_test),predicted=pred))
}
grid <- list(list(lambda=1),list(lambda=100))
a <- e$gp_benchmark(X,y,models='lasso',seeds=42,tune=TRUE,grids=list(lasso=grid))
stopifnot(a$tuning[['1_lasso']]$best_candidate==1L, a$summary$successful_splits==1L)
outer_test <- a$splits[[1]]$test_ids
for (call in head(e$seen,-1)) stopifnot(!any(c(call$train,call$test) %in% outer_test))
for (call in e$seen) {
 expected <- colMeans(X[call$train,names(call$means),drop=FALSE],na.rm=TRUE)
 stopifnot(isTRUE(all.equal(expected,call$means)))
}
y2 <- y; y2[outer_test] <- y2[outer_test]+10000
b <- e$gp_benchmark(X,y2,models='lasso',seeds=42,tune=TRUE,grids=list(lasso=grid))
stopifnot(identical(a$tuning,b$tuning),identical(a$predictions$predicted,b$predictions$predicted))
groups <- setNames(rep(1:10,each=4),rownames(X))
t <- e$gp_tune(X,y,'lasso',grid=grid,groups=groups)
stopifnot(all(vapply(split(t$foldid,groups),function(x)length(unique(x))==1,logical(1))))
stopifnot(inherits(try(e$.gp_validate_controls('svm',list(depth=3)),silent=TRUE),'try-error'))
stopifnot(inherits(try(e$.gp_validate_controls('dnn',list(hidden_units=0)),silent=TRUE),'try-error'))
# Deployment prediction uses stored training means and selected marker order.
obj <- list(model='rrblup',fit=list(beta=10,u=rep(1,ncol(p$X_train))),
 preprocessing=p$preprocessor, markers=p$markers,center=colMeans(p$X_train),
 scale=apply(p$X_train,2,sd))
pr <- gp_predict(obj,X[p$split$test_ids,,drop=FALSE])
stopifnot(isTRUE(all.equal(unname(pr),unname(10+rowSums(sweep(p$X_test,2,obj$center,'-'))))))
cat('Package API, nested separation and prediction checks passed; no models fitted.\n')
