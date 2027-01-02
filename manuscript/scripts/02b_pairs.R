# Paired descriptive bootstrap with the recorded cross-fitted cutoffs held fixed.
pairs_data <- subset(infile("pairs"),level=="5%")
by_model <- function(m){
 v <- pairs_data[pairs_data$model==m,]
 v <- v[order(v$j),]
 check <- cals[cals$model==m,]
 stopifnot(identical(v$j,0:89),all(v$n==192),all(v$null_n==48),
           sum(v$exact)==check$exact,sum(v$recovered)==check$recovered,
           sum(v$unmatched)==check$unmatched,abs(mean(v$FWER)-check$FWER)<1e-9)
 v
}
main <- by_model("M16_AdaptiveMajor_LD_RW_support")
print(aggregate(main$FWER,list(split=c(10,35,100)[1+main$j%/%30]),mean))
set.seed(2026)
ind <- do.call(rbind,lapply(0:2,function(k) matrix(30*k+sample.int(30,30*10000,replace=TRUE),30)))
compare <- function(m) {
 other <- by_model(m)
 do.call(rbind,lapply(c("recovered","unmatched","exact"),function(field){
  delta <- main[[field]]-other[[field]]
  draws <- colSums(matrix(delta[ind],90))
  data.frame(baseline=m,outcome=field,delta=sum(delta),lower=unname(quantile(draws,.025,type=1)),
             upper=unname(quantile(draws,.975,type=1)),positive=sum(delta>0),tie=sum(delta==0),negative=sum(delta<0))
 }))
}
contrast <- rbind(compare("source"),compare("rrBLUP_support"))
print(contrast)
save_table(contrast,"paired_intervals")
delta <- data.frame(generation=rep(c(10,35,100),each=30),gain=main$recovered-by_model("source")$recovered,extra=main$unmatched-by_model("source")$unmatched)
save_table(aggregate(cbind(gain,extra)~generation,delta,sum),"separation")
