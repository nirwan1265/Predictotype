# Render verified saved results only; no prediction fitting or GWAS.
# Run from repository root: Rscript scripts/plot_cl_gwas.R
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
root <- "docs/results/cl_score_review"
out <- "docs/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
labels <- c(rrblup="rrBLUP",lasso="LASSO",elastic_net="Elastic net",random_forest="Random forest",
            xgboost="XGBoost",svm="SVR",dnn="DNN",cnn="CNN",rnn="RNN (one-step LSTM)")
model_colors <- setNames(c("#0072B2","#009E73","#56B4E9","#6B8E23","#D55E00","#CC79A7","#7B3294","#A6761D","#E69F00"),models)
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

# All nine genotype-derived scores on the same 194 targets.
report <- read.csv(file.path(root,"scores_summary.csv"))
d <- read_scan("score_associations.csv.gz")
stopifnot(nrow(report)==9L,setequal(report$model,models),all(report$status=="ok"),
  all(report$n==194L),all(report$n_snps==131873L),nrow(d)==sum(report$n_snps))
threshold <- -log10(.05/sum(report$n_snps))
for(model in models) {
  metric <- report[report$model==model,]
  stopifnot(sum(d$model==model)==metric$n_snps,
    sum(d$model==model & d$logp>threshold)==metric$bonferroni_all_models_hits)
}
d[, model:=factor(model,levels=models)]
panels <- setNames(sprintf("%s | %d strict SNPs",labels[models],
  report$bonferroni_all_models_hits[match(models,report$model)]),models)
render(manhattan(d,threshold,panels,model_colors,3),"cl_score_manhattan",24,19)
rm(d);invisible(gc())

# Measured and rrBLUP-predicted values on exactly the same 86 targets.
paired <- read.csv(file.path(root,"paired_comparison_summary.csv"))
d <- read_scan("paired_associations.csv.gz")
stopifnot(nrow(paired)==1L,paired$n==86L,paired$n_snps==125997L,
  nrow(d)==2*paired$n_snps,setequal(d$model,c("observed","predicted")))
threshold <- -log10(.05/paired$n_snps)
stopifnot(sum(d$model=="observed" & d$logp>threshold)==paired$observed_bonferroni_hits,
  sum(d$model=="predicted" & d$logp>threshold)==paired$predicted_bonferroni_hits)
d[, model:=factor(model,levels=c("observed","predicted"))]
panels <- c(observed=sprintf("Measured CL | %d significant SNPs",paired$observed_bonferroni_hits),
  predicted=sprintf("rrBLUP-predicted CL | %d significant SNPs",paired$predicted_bonferroni_hits))
render(manhattan(d,threshold,panels,c(observed="#333333",predicted=model_colors[["rrblup"]]),1),
  "cl_paired_manhattan",18,13)
message("Saved two CL Manhattan figures as PNG/PDF. No models or GWAS fitted.")
