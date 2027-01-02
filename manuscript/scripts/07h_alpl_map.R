local({
source("scripts/03_theme.R",local=TRUE)
dest <- "results/overnight301"
r <- read.csv(file.path(dest,"alp_chr4.csv"))
z <- subset(r,source=="B_17829"&target=="H_ALP_M"&abs(offset)<=22&!is.na(bp39))
z$model <- factor(z$model,levels=c("Measured","Predictotype","RF","rrBLUP"))
p <- ggplot(z,aes(bp39/1e6,-log10(p)))+
 annotate("rect",xmin=137.469044,xmax=137.523695,ymin=-Inf,ymax=Inf,fill="grey78")+
 geom_vline(xintercept=137.447706,linewidth=.45)+
 geom_hline(yintercept=-log10(z$threshold[1]),linetype=2)+
 geom_point(shape=21,aes(fill=ld),size=4,stroke=.45)+
 facet_wrap(~model,ncol=1,scales="free_y")+
 scale_fill_viridis_c(option="C",end=.93,limits=c(0,1),guide=guide_colourbar(barwidth=unit(6,"cm"),barheight=unit(.4,"cm")))+
 scale_y_continuous(limits=c(0,NA),expand=expansion(mult=c(.05,.11)),n.breaks=4)+
 labs(x="Chromosome 4 (Mb, GRCm39)",y=expression(-log[10](italic(P))),fill="LD with rs13478006 (r²)",
 title="ALP in 876 HS males after training on 43 chow-fed BXD strains",
 subtitle=sprintf("Grey band = Alpl     |     Vertical line = measured lead     |     %d of 45 markers mapped",nrow(z)/4),
 caption="Dashed lines indicate the genome-wide cutoff. The rrBLUP peak lacks a verified coordinate.")+
 theme(legend.position="bottom",legend.justification="center",legend.direction="horizontal",
 legend.background=element_blank(),legend.title=element_text(size=15),plot.title=element_text(size=17),
 plot.subtitle=element_text(size=14,hjust=.5),plot.caption=element_text(size=13))
draw(p,"alpl_physical",10,10)
})
