# Spectral REML/P3D parity with independent dense GLS and rrBLUP likelihood.
source("scripts/sorghum_lipid_gwas.R")
stopifnot(requireNamespace("rrBLUP",quietly=TRUE))
set.seed(46)
n<-60L;G<-matrix(sample(0:2,n*90,replace=TRUE),nrow=n)
Z<-sweep(G,2,colMeans(G),"-");K<-tcrossprod(Z)/ncol(Z)
ev<-eigen(K,symmetric=TRUE);X<-cbind(1,ev$vectors[,1:3]);Q<-qr.Q(qr(X),complete=TRUE)[,-(1:4),drop=FALSE]
e<-eigen(crossprod(Q,K%*%Q),symmetric=TRUE);U<-Q%*%e$vectors;lambda<-pmax(e$values,0)
y<-drop(ev$vectors%*%(sqrt(pmax(ev$values,0))*rnorm(n)))+rnorm(n,sd=.6)
ys<-sd(y);yc<-(y-mean(y))/ys;yr<-drop(crossprod(U,yc));null<-spectral_null(yr,lambda)
direct<-rrBLUP::mixed.solve(yc,X=X,K=K)
ratio<-direct$Ve/direct$Vu
objective<-function(delta) .5*(sum(log(lambda+delta))+length(lambda)*log(sum(yr^2/(lambda+delta))/length(lambda)))
stopifnot(objective(null$delta)<=objective(ratio)+1e-5)
H<-K+diag(null$delta,n);Hi<-solve(H);HX<-Hi%*%X
P<-Hi-HX%*%solve(crossprod(X,HX),t(HX));P<-(P+t(P))/2
B<-crossprod(U,Z[,1:12,drop=FALSE]);W<-matrix(null$weights,ncol=1)
result<-spectral_scan(B,W,matrix(yr,ncol=1),null$sse,colSums(Z[,1:12]^2),n-ncol(X)-1)
num<-drop(crossprod(Z[,1:12],P%*%yc));info<-colSums(Z[,1:12]*(P%*%Z[,1:12]))
sse<-drop(crossprod(yc,P%*%yc));df<-n-ncol(X)-1
beta<-num/info;se<-sqrt((sse-num^2/info)/df/info);pv<-pf((beta/se)^2,1,df,lower.tail=FALSE)
stopifnot(max(abs(result$beta[,1]-beta))<1e-8,max(abs(result$se[,1]-se))<1e-8,max(abs(result$p[,1]-pv))<1e-8)
reverse<-spectral_scan(B,W,matrix(-yr,ncol=1),null$sse,colSums(Z[,1:12]^2),df)
stopifnot(max(abs(reverse$p-result$p))<1e-12,max(abs(reverse$beta+result$beta))<1e-12)
multi<-spectral_scan(B,cbind(null$weights,null$weights),cbind(yr,-yr),rep(null$sse,2),colSums(Z[,1:12]^2),df)
stopifnot(max(abs(multi$p[,1]-result$p[,1]))<1e-12,max(abs(multi$p[,2]-reverse$p[,1]))<1e-12)
cat("Cached spectral scan agrees with dense GLS, rrBLUP REML likelihood and reciprocal-log-ratio symmetry; synthetic data only.\n")
