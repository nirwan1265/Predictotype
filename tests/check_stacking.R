source("R/preprocessing.R")
source("R/models.R")
source("R/experiments.R")
source("R/stacking.R")
x <- cbind(a=3000+1:60,b=3000+60:1)
rownames(x) <- paste0("id",1:60)
y <- .7*x[,1]+.3*x[,2]
z <- gp_constrained_stack(x,rev(y),matrix(c(2,1),1,dimnames=list("new",c("b","a"))))
stopifnot(abs(z$predictions-1.3)<1e-6,all(z$weights>=0),abs(sum(z$weights)-1)<1e-10,
          inherits(try(gp_constrained_stack(x,y,x),silent=TRUE),"try-error"))
set.seed(1)
X <- matrix(sample(0:2,600,TRUE),60,dimnames=list(names(y),letters[1:10]))
b <- gp_benchmark(X,y,models=c("rrblup","svm"),seeds=123L,ensemble=TRUE)
print(b$per_split)
stopifnot(all(b$per_split$status=="ok"),length(b$ensembles)==1,
  !length(intersect(rownames(b$ensembles[[1]]$oof),b$splits[[1]]$test_ids)))
changed <- y
changed[b$splits[[1]]$test_ids] <- -1000
b2 <- gp_benchmark(X,changed,models=c("rrblup","svm"),seeds=123L,ensemble=TRUE)
stopifnot(isTRUE(all.equal(b$ensembles,b2$ensembles)))
