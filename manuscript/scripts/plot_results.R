# Run from repository root after prepare_figure_data.py. Saved data only.
library(ggplot2)
library(jsonlite)
source('manuscript/scripts/figure_theme.R')
manifest <- fromJSON('manuscript/data/figures/manifest.json')
selected <- Sys.getenv('FIGURE_ONLY','')
if(nzchar(selected)) {
 manifest$correlations <- manifest$correlations[manifest$correlations$name %in% strsplit(selected,',')[[1]],,drop=FALSE]
 manifest$gwas <- manifest$gwas[manifest$gwas$name %in% strsplit(selected,',')[[1]],,drop=FALSE]
}
out <- 'manuscript/results/figures'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
models <- c('rrblup','lasso','elastic_net','random_forest','xgboost','svm','dnn','cnn','rnn','observed','predicted')
labels <- c(rrblup='rrBLUP',lasso='LASSO',elastic_net='Elastic net',random_forest='Random forest',xgboost='XGBoost',svm='SVR',dnn='DNN',cnn='CNN',rnn='RNN (one-step LSTM)',observed='Measured',predicted='rrBLUP-predicted')
colors <- setNames(c('#0072B2','#009E73','#56B4E9','#6B8E23','#D55E00','#CC79A7','#7B3294','#A6761D','#E69F00','#111111','#0072B2'),models)
write.csv(data.frame(model=models,label=labels[models],color=colors[models]),'manuscript/data/figures/model_colors.csv',row.names=FALSE)
saveplot <- function(p,name,w=15,h=9,raster_pdf=FALSE) {
 png <- file.path(out,paste0(name,'.png'))
 ggsave(png,p,width=w,height=h,dpi=200,bg='white',device=ragg::agg_png,limitsize=FALSE)
 pdf <- file.path(out,paste0(name,'.pdf'))
 if(raster_pdf) {
  grDevices::pdf(pdf,width=w,height=h);grid::grid.raster(png::readPNG(png));grDevices::dev.off()
 } else ggsave(pdf,p,width=w,height=h,bg='white',limitsize=FALSE)
 message('Saved ',name)
}
for(i in seq_len(nrow(manifest$correlations))) {
 cfg <- manifest$correlations[i,];d <- read.csv(paste0('manuscript/data/figures/',cfg$name,'.csv'))
 d <- d[order(ifelse(is.finite(d$correlation),d$correlation,-Inf),d$model),]
 d$label <- factor(labels[d$model],levels=labels[d$model]);good <- d[is.finite(d$correlation),]
 p <- ggplot(d,aes(correlation,label))+geom_point(data=good,size=4.8,color='black')
 if(cfg$repeated) p <- p+geom_segment(data=good,aes(x=correlation-sd,xend=correlation+sd,yend=label),linewidth=1,color='black')
 good$at <- good$correlation+if(cfg$repeated)good$sd else 0
 p <- p+geom_text(data=good,aes(x=at+.025,label=sprintf('%.3f',correlation)),hjust=0,size=6)+
  geom_text(data=d[!is.finite(d$correlation),],aes(x=0,label='Undefined (constant prediction)'),hjust=0,size=5)+
  scale_x_continuous(limits=c(min(0,good$correlation,na.rm=TRUE)-.03,1.12),breaks=seq(-1,1,.2))+
  labs(x=if(cfg$repeated)'Test Pearson correlation (mean ± SD)' else 'Measured-target Pearson correlation',y=NULL)+
  plot_theme+NOTITLE+theme(legend.position='none',plot.margin=margin(15,30,15,15))
 saveplot(p,cfg$name)
}
for(i in seq_len(nrow(manifest$gwas))) {
 cfg <- manifest$gwas[i,];a <- read.csv(gzfile(cfg$association),stringsAsFactors=FALSE)
 if(cfg$wide) {
  active <- if(cfg$observed)'observed' else intersect(models[1:9],names(a))
  d <- do.call(rbind,lapply(active,function(m)data.frame(model=m,chromosome=a$chromosome,position=a$position,p_value=a[[m]])))
 } else d <- a
 stopifnot(all(is.finite(d$p_value)),all(d$p_value>=0 & d$p_value<=1))
 if(nzchar(cfg$chromosomes)) {
  chr <- read.csv(cfg$chromosomes);chr <- chr[order(chr$chromosome),];lengths <- chr$length_bp;chrom <- chr$chromosome
 } else {
  lengths <- if('crop' %in% names(cfg) && !is.na(cfg$crop) && cfg$crop=='sorghum') c(80884392,77742459,74386277,68658214,71854669,61277060,65505356,62686529,59416394,61233695) else c(307041717,244442276,235667834,246994605,223902240,174033170,182381542,181122637,159769782,150982314)
  chrom <- 1:10
 }
 offsets <- c(0,head(cumsum(lengths),-1));j <- match(d$chromosome,chrom)
 stopifnot(!anyNA(j),all(d$position>=1 & d$position<=lengths[j]))
 d$x <- (d$position+offsets[j])/1e6;d$logp <- -log10(pmax(d$p_value,.Machine$double.xmin))
 cut <- -log10(.05/cfg$tests);d$significant <- d$p_value<.05/cfg$tests
 d$clipped <- FALSE
 if('cap' %in% names(cfg) && !is.na(cfg$cap) && cfg$cap>0) {
  d$clipped <- d$logp>cfg$cap;d$logp <- pmin(d$logp,cfg$cap)
 }
 active <- models[models %in% d$model];d$model <- factor(d$model,levels=active)
 p <- ggplot(d,aes(x,logp))+
  geom_point(data=d[!d$significant,],color='grey72',size=.85,alpha=.4,stroke=0)+
  geom_point(data=d[d$significant,],aes(color=model,shape=clipped),size=2.2,alpha=.85,stroke=0,show.legend=TRUE)+
  scale_shape_manual(values=c('FALSE'=16,'TRUE'=17),guide='none')+
  geom_hline(yintercept=cut,linetype='dashed',linewidth=.8,color='black')+
  scale_color_manual(values=colors,limits=active,labels=labels[active],drop=FALSE)+
  scale_x_continuous(breaks=(offsets+lengths/2)/1e6,labels=chrom,expand=expansion(mult=.01))+
  labs(x='Chromosome',y=expression(-log[10](italic(p))))+plot_theme+NOTITLE+
  guides(color=guide_legend(override.aes=list(size=4,shape=16),nrow=2))+theme(plot.margin=margin(15,20,15,15))
 if(any(d$clipped)) p <- p+labs(y=expression(-log[10](italic(p))~'(triangles: >50)'))
 saveplot(p,cfg$name,18,10,raster_pdf=TRUE)
 report <- data.frame(model=active,total_points=sapply(active,function(m)sum(d$model==m)),significant_points=sapply(active,function(m)sum(d$model==m & d$significant)),bonferroni_raw_p=.05/cfg$tests)
 write.csv(report,paste0('manuscript/data/figures/',cfg$name,'_counts.csv'),row.names=FALSE)
 rm(a,d);invisible(gc())
}
