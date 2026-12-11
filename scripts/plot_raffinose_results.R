# Render verified saved raffinose results only; no prediction fitting or GWAS.
# Run from repository root: Rscript scripts/plot_raffinose_results.R
if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (locale in c("en_US.UTF-8", "C.UTF-8")) {
    suppressWarnings(Sys.setlocale("LC_CTYPE",locale))
    if (isTRUE(l10n_info()[["UTF-8"]])) break
  }
}
if (!isTRUE(l10n_info()[["UTF-8"]])) stop("A UTF-8 locale is required for phenotype units")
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

library(data.table)
root <- "docs/results/raffinose_32c"
out <- "docs/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
models <- c("rrblup","random_forest","xgboost","svm","dnn","rnn")
labels <- c(rrblup="rrBLUP",lasso="LASSO",elastic_net="Elastic net",random_forest="Random forest",
            xgboost="XGBoost",svm="SVR",dnn="DNN",cnn="CNN",rnn="RNN (one-step LSTM)")
model_colors <- c(rrblup="#0072B2",random_forest="#6B8E23",xgboost="#D55E00",svm="#CC79A7",dnn="#7B3294",rnn="#E69F00")
render <- function(p,name,w,h) {
  ggsave(file.path(out,paste0(name,".png")),p,width=w,height=h,dpi=180,bg="white",device=ragg::agg_png,limitsize=FALSE)
  ggsave(file.path(out,paste0(name,".pdf")),p,width=w,height=h,bg="white",device=cairo_pdf,limitsize=FALSE)
  message("Saved ",name)
}

chr <- read.csv(file.path(root,"chromosomes.csv"))
chr <- chr[order(chr$chromosome),]
chr$offset <- c(0,head(cumsum(chr$length_bp),-1))
chr$midpoint <- chr$offset+chr$length_bp/2

read_scan <- function(name) {
  con <- gzfile(file.path(root,name),"rt")
  on.exit(close(con))
  d <- as.data.table(read.csv(con,colClasses=c(model="character",marker="character",
    chromosome="integer",position="integer",p_value="numeric")))
  stopifnot(!anyNA(d$p_value),all(is.finite(d$p_value)),all(d$p_value>=0 & d$p_value<=1))
  j <- match(d$chromosome,chr$chromosome)
  stopifnot(!anyNA(j),all(d$position>=1 & d$position<=chr$length_bp[j]))
  d[, genome_mb:=(position+chr$offset[j])/1e6]
  d[, logp:=-log10(pmax(p_value,.Machine$double.xmin))]
  d
}

manhattan <- function(d,threshold,panel_labels,colors,ncol) {
  d[, strict:=logp>threshold]
  ggplot(d,aes(genome_mb,logp,color=model)) +
    geom_vline(xintercept=chr$offset[-1]/1e6,color="grey83",linewidth=.35) +
    geom_point(size=.35,alpha=.45,stroke=0) +
    geom_point(data=d[strict==TRUE],size=1.5,alpha=1,stroke=0) +
    geom_hline(yintercept=threshold,linetype="dashed",linewidth=.6,color="black") +
    facet_wrap(~model,ncol=ncol,labeller=labeller(model=panel_labels),drop=FALSE) +
    scale_color_manual(values=colors,guide="none",drop=FALSE) +
    scale_x_continuous(breaks=chr$midpoint/1e6,labels=chr$chromosome,
      limits=c(0,sum(chr$length_bp)/1e6),expand=expansion(mult=.01)) +
    scale_y_continuous(limits=c(0,NA),expand=expansion(mult=c(0,.06))) +
    labs(x="Chromosome (physical genomic position)",y=expression(-log[10](italic(p)))) +
    plot_theme + strip_t + NOTITLE +
    theme(plot.margin=margin(15,20,15,15),panel.spacing=grid::unit(1.2,"lines"))
}

# All six requested genotype-derived scores on the same 194 targets.
report <- read.csv(file.path(root,"gwas_summary.csv"))
d <- read_scan("score_associations.csv.gz")
stopifnot(nrow(report)==6L,setequal(report$model,models),all(report$status=="ok"),
  all(report$n==194L),all(report$n_snps==79919L),nrow(d)==sum(report$n_snps))
threshold <- -log10(.05/sum(report$n_snps))
for(model in models) {
  metric <- report[report$model==model,]
  stopifnot(sum(d$model==model)==metric$n_snps,
    sum(d$model==model & d$logp>threshold)==metric$bonferroni_all_models_hits)
}
d[, model:=factor(model,levels=models)]
panels <- setNames(sprintf("%s | %d strict SNPs",labels[models],
  report$bonferroni_all_models_hits[match(models,report$model)]),models)
render(manhattan(d,threshold,panels,model_colors,3),"raffinose_32c_score_manhattan",24,13)
rm(d);invisible(gc())


# Prediction ranking, with undefined correlations explicitly labelled.
d <- read.csv(file.path(root,"prediction_summary.csv"))
x <- d[d$model!="source_mean",]
stopifnot(nrow(x)==9L,all(x$n==43L),all(x$n_snps==82882L))
x <- x[order(ifelse(is.finite(x$correlation),x$correlation,-Inf),x$model),]
x$label <- factor(unname(labels[x$model]),levels=unname(labels[x$model]))
x$family <- factor(ifelse(x$model %in% c("dnn","cnn","rnn"),"DL","ML"),levels=c("ML","DL"))
p <- ggplot(x,aes(correlation,label,color=family)) +
  geom_point(data=x[is.finite(x$correlation),],size=4.5) +
  geom_text(data=x[is.finite(x$correlation),],aes(x=correlation+.02,label=sprintf("%.3f",correlation)),hjust=0,size=6,show.legend=FALSE) +
  geom_text(data=x[!is.finite(x$correlation),],aes(x=0,label="Undefined (constant prediction)"),hjust=0,size=6,show.legend=FALSE) +
  scale_color_manual(values=c(ML="#0072B2",DL="#D55E00")) +
  scale_x_continuous(limits=c(0,.65),breaks=seq(0,.6,.1),expand=expansion(mult=c(.01,.01))) +
  scale_y_discrete(limits=levels(x$label),drop=FALSE,expand=expansion(add=.6)) +
  labs(x="Held-out test Pearson correlation (higher is better)",y=NULL) +
  plot_theme + strip_t + NOTITLE + theme(plot.margin=margin(15,25,15,15))
render(p,"raffinose_32c_transfer_prediction",16,9)
