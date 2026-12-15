# Render verified saved results only; no prediction fitting or GWAS.
# Run from repository root: Rscript scripts/plot_stomatal_transfer.R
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

library(patchwork)

root <- "docs/results/stomatal_transfer"
out <- "manuscript/results/figures"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
traits <- c("d13c","stomatal_density","stomatal_size")
trait_labels <- c(d13c="δ¹³C (‰ VPDB)",stomatal_density="Stomatal density (mm⁻²)",stomatal_size="Stomatal size (µm²)")
models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
labels <- c(rrblup="rrBLUP",lasso="LASSO",elastic_net="Elastic net",random_forest="Random forest",
            xgboost="XGBoost",svm="SVR",dnn="DNN",cnn="CNN",rnn="RNN (one-step LSTM)")
model_colors <- setNames(c("#0072B2","#009E73","#56B4E9","#6B8E23","#D55E00","#CC79A7","#7B3294","#A6761D","#E69F00"),models)
render <- function(p,name,w,h) {
  ggsave(file.path(out,paste0(name,".png")),p,width=w,height=h,dpi=180,bg="white",device=ragg::agg_png,limitsize=FALSE)
  ggsave(file.path(out,paste0(name,".pdf")),p,width=w,height=h,bg="white",device=cairo_pdf,limitsize=FALSE)
  message("Saved ",name)
}

# Exactly the same complete-case individuals for each pair within each cohort.
observed <- read.csv(file.path(root,"measured_phenotypes.csv"),colClasses=c(role="character",sample="character"))
correlations <- read.csv(file.path(root,"measured_correlations.csv"))
complete <- observed[tolower(as.character(observed$complete_case))=="true",]
complete$cohort <- factor(complete$role,levels=c("source","target"),labels=c("1001 source • n = 270","AtPoly targets • n = 40"))
stopifnot(sum(complete$role=="source")==270L,sum(complete$role=="target")==40L)
pairs <- list(c("stomatal_size","stomatal_density"),c("stomatal_size","d13c"),c("stomatal_density","d13c"))
plots <- list()
for(i in seq_along(pairs)) {
  x <- pairs[[i]][1];y <- pairs[[i]][2]
  d <- data.frame(cohort=complete$cohort,role=complete$role,x=complete[[x]],y=complete[[y]])
  anns <- correlations[correlations$x==x & correlations$y==y,]
  for(role in c("source","target")) {
    v <- d[d$role==role,]
    stopifnot(abs(cor(v$x,v$y)-anns$pearson_r[anns$cohort==role])<1e-12,
              abs(cor(v$x,v$y,method="spearman")-anns$spearman_rho[anns$cohort==role])<1e-12)
  }
  anns$cohort <- factor(anns$cohort,levels=c("source","target"),labels=levels(complete$cohort))
  anns$label <- sprintf("Pearson r = %.3f",anns$pearson_r)
  plots[[i]] <- ggplot(d,aes(x,y)) + geom_point(size=2.6,alpha=.65) +
    facet_wrap(~cohort,ncol=1) +
    geom_label(data=anns,aes(x=-Inf,y=Inf,label=label),inherit.aes=FALSE,hjust=-.03,vjust=1.1,size=6,fill="white",linewidth=0) +
    guides(color="none") +
    scale_x_continuous(expand=expansion(mult=c(.05,.08))) +
    scale_y_continuous(expand=expansion(mult=c(.05,.17))) +
    labs(x=trait_labels[x],y=trait_labels[y]) + plot_theme + strip_t + NOTITLE +
    theme(plot.margin=margin(12,20,12,12))
}
p <- (wrap_plots(plots,nrow=1) + plot_annotation(tag_levels="A")) & TAG
render(p,"stomatal_measured_correlations",24,14)

