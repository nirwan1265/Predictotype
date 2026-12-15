source('scripts/sorghum_lipid_adaptation.R')
set.seed(9)
D<-matrix(rnorm(3*10),3,10);Dc<-D*.5
I<-diag(3);T<-matrix(rnorm(6),3,2);w<-matrix(rnorm(20),10,2)
f<-rep(.4,10)
a<-contrast_stats(w,D,Dc,I,I,T,f,min_loci=1)
b<-contrast_stats(-w,-D,-Dc,I,I,T,f,min_loci=1)
stopifnot(isTRUE(all.equal(a$tests,b$tests)),isTRUE(all.equal(a$slopes,b$slopes)))
c<-contrast_stats(w*2,D,Dc,I,I,T,f,min_loci=1)
stopifnot(isTRUE(all.equal(a$tests,c$tests)))
stopifnot(empirical_p(5,c(1,2,5,6))==.6)
z<-contrast_stats(matrix(0,10,1),D,Dc,I,I,T,f,min_loci=1)
stopifnot(!z$good,all(z$tests==0))
bad<-matched_controls(c(1,2,0),c("a","a","a"),10)
stopifnot(bad$status=="unavailable",is.null(bad$weights))
# A singleton pool must select its actual index rather than sample 1:index.
one<-matched_controls(c(0,0,1,0),c("a","a","b","b"),20)
stopifnot(one$status=="ok",all(one$weights[4,]==1),all(one$weights[1:3,]==0))
extended<-contrast_stats(w,D,Dc,I,I,cbind(T,matrix(rnorm(9),3,3)),f,min_loci=1,
    environment_names=c("BIO01","BIO06","aridity_index","BIO17","BIO12"))
stopifnot(nrow(extended$tests)==7,isTRUE(all.equal(a$tests,extended$tests[1:4,,drop=FALSE])),
    isTRUE(all.equal(a$slopes,extended$slopes[1:2,,drop=FALSE])))
cat('Allele-flip and score-scale invariance, empirical tails and empty-score handling passed.\n')
