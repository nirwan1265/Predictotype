make <- function(key,label){
 a <- aggregate(sim$mean_r,sim[c("model",key)],mean)
 data.frame(model=a$model,level=as.character(a[[key]]),r=a$x,setting=label)
}
v <- rbind(make("H2","Target heritability"),make("planned","Causal SNPs"),
           make("split","Generations apart"),make("arch","Gene action"))
v$level <- factor(v$level,levels=c("0.2","0.4","0.6","0.8","10","35","50","100","200","500","A","AD","AE"))
v$setting <- factor(v$setting,unique(v$setting))
save_table(v,"simulation")
p <- ggplot(v,aes(level,r,shape=model,group=model,linetype=model))+
 geom_line(linewidth=.7)+geom_point(size=4.3,stroke=1,fill="white")+
 scale_linetype_manual(values=c("solid","dashed"))+scale_shape_manual(values=c(16,21))+
 facet_wrap(~setting,scales="free_x",ncol=2)+
 scale_y_continuous(limits=c(0,.28),breaks=seq(0,.25,.05))+
 labs(x=NULL,y="Mean target correlation")+
 theme(legend.position="bottom",legend.direction="horizontal",legend.justification="center",
 legend.background=element_blank(),legend.margin=margin(0,0,0,0),legend.key.width=grid::unit(1.7,"cm"))
draw(p,"05_simulation",9,6.6)
v <- rbind(data.frame(label=cals$label,type="Recovered",n=cals$recovered),
           data.frame(label=cals$label,type="Unmatched",n=cals$unmatched))
v$label <- factor(v$label,levels=cals$label)
p <- ggplot(v,aes(n,label)) + geom_col(aes(fill=type),width=.6,color="black",linewidth=.45)+
 scale_fill_manual(values=c("black","white"))+geom_text(aes(label=format(n,big.mark=",",trim=TRUE)),size=5,hjust=-.12)+
 facet_wrap(~type)+scale_x_continuous(limits=c(0,23000),breaks=c(0,10000,20000),labels=c("0","10k","20k"),expand=expansion(0))+
 labs(x="Regional leads across 17,280 signal scans",y=NULL)+clear
draw(p,"06_calibration",10,4.6)
