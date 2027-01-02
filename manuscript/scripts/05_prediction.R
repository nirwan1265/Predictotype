s <- within_scores
s$model <- factor(s$model,levels=s$model[order(s$pooled)])
p <- ggplot(s,aes(y=model))+
 geom_segment(aes(x=pooled,xend=fold,yend=model),linewidth=.85,colour="grey45")+
 geom_point(aes(x=fold,shape="Mean of folds"),fill="white",size=4,stroke=1)+
 geom_point(aes(x=pooled,shape="Pooled"),size=3.7)+
 scale_shape_manual(values=c("Mean of folds"=21,"Pooled"=16))+
 labs(x="Mean Pearson correlation across 353 tasks",y=NULL)+clear+
 theme(legend.position="bottom",legend.direction="horizontal",legend.justification="center",
       legend.background=element_blank(),legend.margin=margin(0,0,0,0))+
 scale_x_continuous(breaks=seq(.30,.42,.02))
draw(p,"02_within",8.6,4.95)
d <- do.call(rbind,lapply(mods,function(k)data.frame(name=paste0(org$organism," (",org$n,")"),method=k,r=org[[k]])))
d$method <- factor(d$method,levels=mods)
d$name <- factor(d$name,levels=rev(unique(d$name)))
p <- ggplot(d,aes(method,name,fill=r)) + geom_tile(colour="white",linewidth=.55)+
 scale_fill_viridis_c(limits=c(-.1,.9),oob=scales::squish)+
 geom_text(aes(label=sprintf("%.3f",r),colour=r<.40),size=5.2)+scale_colour_manual(values=c("black","white"))+
 labs(x=NULL,y=NULL)+theme(legend.position="none",axis.line=element_blank(),panel.grid=element_blank(),axis.text.x=element_text(angle=32,hjust=1))
draw(p,"03_species",10.3,7.5)
lab9 <- function(v) sub("BayesCpi","BayesCπ",v,fixed=TRUE)
d <- do.call(rbind,lapply(trm,function(k)data.frame(species=trans$species,model=k,r=trans[[k]])))
d$species <- factor(d$species,c("rice","maize","Arabidopsis","human"),c("Rice (207)","Maize (14)","Arabidopsis (13)","Human (15)"))
d$model <- factor(d$model,rev(c("Predictotype","rrBLUP","RKHS","LightGBM","XGBoost","SVR","RF","BayesB","BayesCpi")))
d$best <- d$r==ave(d$r,d$species,FUN=max)
p <- ggplot(d,aes(species,model,fill=r))+
 geom_tile(colour="white",linewidth=1)+
 geom_text(aes(label=sprintf("%.4f",r),colour=r<.28,fontface=ifelse(best,"bold","plain")),size=5.8)+
 scale_colour_manual(values=c("black","white"))+scale_fill_viridis_c(limits=c(0,.52))+
 scale_y_discrete(labels=lab9)+scale_x_discrete(position="top")+
 labs(x=NULL,y=NULL)+theme(legend.position="none",axis.line=element_blank(),panel.grid=element_blank())
draw(p,"04_transfer",9.2,5.7)
