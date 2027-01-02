d <- read.csv(file.path("data/benchmark/matched_fdr","held_out.csv"))
v <- read.csv(file.path("data/benchmark/matched_fdr","by_pair.csv"))
set.seed(2026)
idx <- do.call(rbind,lapply(0:2,function(k) matrix(k*30+sample.int(30,300000,replace=TRUE),30)))
wide <- reshape(v[c("target","j","model","hits")],idvar=c("target","j"),timevar="model",direction="wide")
out <- do.call(rbind,lapply(split(wide,wide$target),function(a){
  a <- a[order(a$j),]
  stopifnot(identical(a$j,0:89))
  do.call(rbind,lapply(c("LightGBM","XGBoost","rrBLUP"),function(m){
    x <- a$hits.Predictotype-a[[paste0("hits.",m)]]
    ci <- quantile(colSums(matrix(x[idx],90)),c(.025,.975),names=FALSE,type=1)
    data.frame(target=a$target[1],baseline=m,gain=sum(x),lower=ci[1],upper=ci[2],wins=sum(x>0),ties=sum(x==0))
  }))
}))
print(out)
write.csv(out,file.path(dest,"conditional_intervals.csv"),row.names=FALSE)
d$model <- factor(d$model,levels=c("Predictotype","LightGBM","XGBoost","rrBLUP"))
p <- ggplot(d,aes(100*target,colour=model,shape=model)) +
 scale_colour_viridis_d(end=.79) + scale_shape_manual(values=c(16,17,15,18))+
 scale_x_continuous(breaks=c(5,10,15,20),labels=function(x)paste0(x,"%"))+
 labs(x="Target mean FDR per scan") +theme(legend.position="bottom",legend.direction="horizontal",legend.justification="center",legend.background=element_blank())
a <- p+aes(y=recovered)+geom_line(linewidth=1)+geom_point(size=4)+scale_y_continuous(labels=scales::comma,limits=c(0,12500))+labs(y="Causal regions recovered")
b <- p+aes(y=100*pooled_false)+geom_line(linewidth=1)+geom_point(size=4)+scale_y_continuous(labels=function(x)paste0(x,"%"),limits=c(0,75))+labs(y="False leads among all calls")
both <- (a+b+plot_layout(guides="collect")) & theme(legend.position="bottom")
draw(both,"06d_fdr",12,5.9)
