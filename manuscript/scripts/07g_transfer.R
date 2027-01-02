# From manuscript/, run Rscript scripts/07g_transfer.R
local({
source("scripts/03_theme.R",local=TRUE)
dest <- "results/benchmark"
read <- function(x) read.csv(file.path("results/overnight301",paste0(x,".csv")),stringsAsFactors=FALSE)
x <- read("alp_chr4")
x$chr4_peak <- as.logical(x$chr4_peak)
mods <- c("Measured","Predictotype","RF","rrBLUP")
x$model <- factor(x$model,mods)
x <- subset(x,abs(offset)<=22)
reg <- function(a,b,file){
 z <- subset(x,(source==a&target==b)|(source==b&target==a))
 stopifnot(nrow(z)==360,all(z$ld[z$offset==0]>.99999))
 z$panel <- factor(paste(z$model,ifelse(z$target==b,"HS","BXD"),sep="  |  "),
   levels=as.vector(outer(c("HS","BXD"),mods,function(t,m) paste(m,t,sep="  |  "))))
 z$y <- -log10(z$p)
 p <- ggplot(z,aes(offset,y))+
   geom_vline(xintercept=0,colour="grey60")+
   geom_hline(data=unique(z[c("panel","threshold")]),aes(yintercept=-log10(threshold)),linetype=2)+
   geom_point(aes(fill=ld),shape=21,colour="grey20",size=2.9,stroke=.3)+
   geom_point(data=subset(z,chr4_peak),shape=1,size=4.4,stroke=.9)+
   scale_fill_viridis_c(option="C",limits=c(0,1),breaks=c(0,.25,.5,.75,1),end=.93,
     guide=guide_colourbar(barwidth=unit(7,"cm"),barheight=unit(.36,"cm"),title.position="left"))+
   scale_y_continuous(limits=c(0,NA),expand=expansion(mult=c(.045,.14)),n.breaks=4)+
   facet_wrap(~panel,ncol=2,scales="free_y")+
   labs(x="Chromosome 4 marker offset from measured lead",y=expression(-log[10](italic(P))),fill=expression("LD with measured lead  "*r^2))+
   theme(legend.position="bottom",legend.justification="center",legend.title=element_text(size=15,margin=margin(r=14)),legend.background=element_blank(),
    legend.direction="horizontal",panel.spacing=unit(.65,"cm"))
 draw(p,file,10,10.3)
}
reg("B_17829","H_ALP_M","07f_alpl")
for(i in c(12824,12894,17830)){
 dest <- "results/overnight301"
 reg(paste0("B_",i),if(i==12824)"H_ALP_F" else "H_ALP_M",paste0("alpl_",i))
}
dest <- "results/benchmark"
d <- read("comparisons")
stopifnot(nrow(d)==828,sum(is.na(d$r))==10)
d$design <- as.character(d$design)
keys <- c("mouse_x1 expanded from HS","mouse_x1 expanded to HS","mouse_ath1 shared from HS","mouse_ath1 shared to HS",
 "within","transfer","DSPR A vs B","DGRP external")
labsx <- c("HS to\nBXD","BXD to\nHS","HS to\nAth","Ath to\nHS","Within\npanel","DSPR\nsubpanels","pA and\npB","DGRP and\nDSPR")
m <- c("Predictotype","rrBLUP","RF","SVR","XGBoost","LightGBM","BayesB","BayesCpi","RKHS")
d <- d[d$design %in% keys,]
d$group <- factor(d$design,keys,labsx)
d$model <- factor(d$model,rev(m))
a <- aggregate(cbind(r,rmse,recovered,possible,predicted_leads)~model+group,d[d$shared=="True",],function(x) sum(x))
n <- aggregate(r~model+group,d[d$shared=="True",],length)
stopifnot(all(a$model==n$model),nrow(a)==72)
a$r <- a$r/n$r
a$rmse <- ifelse(grepl("mouse",keys[as.integer(a$group)]),NA,a$rmse/n$r)
a$n <- n$r
a$species <- ifelse(as.integer(a$group)<5,"A   Mouse","B   Fly")
a$species <- factor(a$species)
tab <- a; tab$group <- keys[as.integer(tab$group)]
write.csv(tab,"results/overnight301/common.csv",row.names=FALSE)
heat <- function(v,lab,ttl,lim){
 a$val <- v;a$txt <- lab
 ggplot(a,aes(group,model))+
  geom_tile(aes(fill=val),colour="white",linewidth=1)+
  geom_text(aes(label=txt,colour=ifelse(is.na(val)|val>mean(lim),"black","white")),size=5.1)+
  scale_colour_identity()+scale_fill_viridis_c(limits=lim,option="D",na.value="grey94",guide="none")+
  facet_grid(.~species,scales="free_x",space="free_x")+
  labs(x=NULL,y=NULL,title=ttl)+theme(axis.line=element_blank(),axis.ticks=element_blank(),panel.grid.major=element_blank(),panel.grid=element_blank(),
  axis.text=element_text(size=15),plot.title=element_text(size=18),plot.margin=margin(8,12,8,12))
}
p <- heat(a$r,sprintf("%.3f",a$r),"Mean prediction correlation",c(-.16,.41))
q <- heat(a$recovered/a$possible,ifelse(a$possible>0,paste0(a$recovered,"/",a$possible),"–"),"Measured leads recovered",c(0,1))
draw(p/q,"07g_animals",12,11.2)
})
