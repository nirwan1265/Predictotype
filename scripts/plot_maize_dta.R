# Plot archived genome-wide DTA prediction metrics only; no training or GWAS.
library(ggplot2)

plot_theme <- theme_minimal(base_size = 24) +
  theme(
    plot.title = element_text(size = 24, face = "bold", hjust = 0.5, margin = margin(b = 10)),
    axis.title.x = element_text(size = 24, face = "bold"),
    axis.title.y = element_text(size = 24, face = "bold"),
    axis.text.x = element_text(size = 24, color = "black"),
    axis.text.y = element_text(size = 24, color = "black"),
    axis.line = element_line(color = "black"),
    panel.grid.major = element_line(color = "grey90", linewidth = 0.4),
    panel.grid.minor = element_line(color = "grey95", linewidth = 0.25),
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 24)
  )
strip_t <- theme(strip.text = element_text(size = 22, face = "bold"),
                 legend.key.width = grid::unit(3.5, "lines"))
NOTITLE <- theme(plot.title = element_blank(), plot.caption = element_blank())
TAG <- theme(plot.tag = element_text(size = 34, face = "bold"))

d <- read.csv("docs/results/maize_dta_gwas/metrics.csv")
stopifnot(nrow(d)==10L, all(d$n_train==1942L), all(d$n==206L), all(d$n_snps==85891L))
labels <- c(rrblup="rrBLUP", xgboost="XGBoost", svm="SVR", random_forest="Random forest",
            elastic_net="Elastic net", lasso="LASSO", rnn="RNN (one-step LSTM)", cnn="CNN", dnn="DNN")
x <- d[d$model!="source_mean", ]
stopifnot(nrow(x)==9L, all(is.finite(x$correlation)), setequal(x$model,names(labels)))
x <- x[order(x$correlation,x$model), ]
x$label <- factor(unname(labels[x$model]), levels=unname(labels[x$model]))
x$family <- factor(ifelse(x$model %in% c("dnn","cnn","rnn"),"DL","ML"), levels=c("ML","DL"))
# One fixed cohort: no between-split SD or invented confidence intervals.
# The constant baseline is preserved in CSVs; its correlation is undefined.
p <- ggplot(x, aes(x=correlation, y=label, color=family)) +
  geom_point(size=4.5) +
  geom_text(aes(x=correlation+0.004,label=sprintf("%.3f",correlation)),
            hjust=0,size=6,show.legend=FALSE) +
  scale_color_manual(values=c(ML="#0072B2",DL="#D55E00")) +
  scale_x_continuous(limits=c(.80,.93),breaks=seq(.80,.92,.02),expand=expansion(mult=c(0.01,0.01))) +
  scale_y_discrete(expand=expansion(add=0.6)) +
  labs(x="Goodman target Pearson correlation (higher is better)",y=NULL) +
  plot_theme + strip_t + NOTITLE + theme(plot.margin=margin(15,25,15,15))
dir.create("docs/figures",recursive=TRUE,showWarnings=FALSE)
for(ext in c("png","pdf"))
  ggsave(file.path("docs/figures",paste0("maize_dta_prediction.",ext)),p,
         width=15,height=9,dpi=180,bg="white")
root <- "docs/results/maize_dta_gwas"
a <- read.csv(gzfile(file.path(root,"scan_pvalues.csv.gz")))
report <- read.csv(file.path(root,"summary.csv"))
labels <- c(observed="Recorded DTA",labels)
models <- c("observed",rev(x$model))
stopifnot(nrow(a)==85798L, setequal(names(a)[-(1:2)],models),!anyDuplicated(a[1:2]))
lengths_bp <- c(307041717,244442276,235667834,246994605,223902240,
                174033170,182381542,181122637,159769782,150982314)
offset <- c(0,head(cumsum(lengths_bp),-1))
pos <- (a$position+offset[a$chromosome])/1e6
z <- a$chromosome==8 & a$position==126885347
stopifnot(sum(z)==1)
cuts <- data.frame(model=models,cut=-log10(.05/(nrow(a)*c(1,rep(9,9)))))
pts <- do.call(rbind,lapply(models,function(m){
  y <- -log10(a[[m]])
  stopifnot(all(is.finite(y)),sum(y>cuts$cut[cuts$model==m])==report$primary_hits[report$model==m])
  data.frame(model=m,pos=pos,y=y,odd=a$chromosome%%2==1,z=z)
}))
pts$model <- factor(pts$model,models)
cuts$model <- factor(cuts$model,models)
labels["rnn"] <- "RNN"
p <- ggplot(pts,aes(pos,y)) +
  geom_point(aes(colour=odd),size=.42,alpha=.62,stroke=0) +
  scale_colour_manual(values=c("#375B83","#4DA7A0"),guide="none") +
  geom_hline(data=cuts,aes(yintercept=cut),linetype=2,linewidth=.55) +
  geom_point(data=pts[pts$y>cuts$cut[match(pts$model,cuts$model)],],colour="#162C53",size=2.7) +
  geom_point(data=pts[pts$z,],shape=23,fill="#E65B19",size=4,stroke=.6) +
  facet_wrap(~model,ncol=2,labeller=labeller(model=labels)) +
  scale_x_continuous(breaks=(offset+lengths_bp/2)/1e6,labels=1:10,expand=expansion(mult=.01)) +
  scale_y_continuous(breaks=seq(0,12,3),limits=c(0,12.5),expand=c(0,0)) +
  labs(x="Chromosome",y=expression(-log[10](italic(P)))) +
  plot_theme + strip_t + NOTITLE + theme(panel.spacing=grid::unit(1,"lines"))
ggsave("docs/figures/maize_dta_manhattan.png",p,width=20,height=24,dpi=150,bg="white")
