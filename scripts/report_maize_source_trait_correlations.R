# Descriptive source-label correlations. No model fitting or feature selection.
args<-commandArgs(TRUE)
base<-if(length(args)) args[1] else "docs/results/maize_new_target_traits_inputs"
catalog<-read.csv(file.path(base,"traits.csv"),stringsAsFactors=FALSE)
labels<-setNames(lapply(catalog$source_file,function(f) {
  d<-read.csv(file.path(base,basename(f)),colClasses=c(sample="character"))
  stopifnot(!anyDuplicated(d$sample),all(is.finite(d$value)))
  setNames(d$value,d$sample)
}),catalog$trait)
pairs<-combn(names(labels),2,simplify=FALSE)
rows<-lapply(pairs,function(pair) {
  a<-labels[[pair[1]]];b<-labels[[pair[2]]];ids<-intersect(names(a),names(b))
  x<-a[ids];y<-b[ids]
  usable<-length(ids)>=3 && sd(x)>0 && sd(y)>0
  data.frame(trait1=pair[1],trait2=pair[2],n=length(ids),
    pearson=if(usable) cor(x,y) else NA_real_,
    spearman=if(usable) cor(x,y,method="spearman") else NA_real_)
})
write.csv(do.call(rbind,rows),file.path(base,"source_trait_correlations.csv"),row.names=FALSE)
cat("Saved",length(rows),"source-trait pairs. No models fitted.\n")
