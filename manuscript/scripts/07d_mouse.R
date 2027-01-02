mouse <- function(f) infile(paste0("mouse/",f))
ms <- mouse("summary")
mm <- mouse("markers")
ml <- mouse("LD_matches")
mg <- mouse("genes")
stopifnot(nrow(ms)==171,all(table(ms$trait,ms$model)==1),
 all(ms$predicted_sig==ms$exact_overlap+ms$unmatched_predicted),
 length(unique(ms$trait[ms$measured_sig>0]))==5)
mt <- aggregate(cbind(measured_sig,exact_overlap,unmatched_predicted,measured_LD_leads,matched_LD_leads)~model,ms,sum)
mt <- mt[order(-mt$exact_overlap,mt$unmatched_predicted),]
stopifnot(all(mt$measured_sig==81),all(mt$measured_LD_leads==14),
 mt$exact_overlap[mt$model=="Predictotype"]==79,
 all(subset(ms,trait=="ALP")$exact_overlap==29),
 setequal(subset(mm,trait=="HDL"&as.logical(measured_sig))$marker,
          subset(mm,trait=="Tot.Cholesterol"&as.logical(measured_sig))$marker))
save_table(mt,"mouse_totals")
mt$model <- factor(mt$model,levels=rev(mt$model))
dot <- function(col,heading,upper,ticks){
 ggplot(mt,aes(.data[[col]],model))+
 geom_segment(aes(x=0,xend=.data[[col]],yend=model),colour="grey72",linewidth=1)+
 geom_point(shape=21,fill="black",size=3)+
 geom_text(aes(label=.data[[col]]),hjust=-.8,size=5.1)+
 scale_x_continuous(limits=c(0,upper),breaks=ticks,expand=expansion(add=c(1,0)))+
 labs(title=heading,x=NULL,y=NULL)+clear+theme(axis.text.y=element_text(size=14))
}
hide_y <- theme(axis.text.y=element_blank(),axis.ticks.y=element_blank())
draw(dot("exact_overlap","Exact matches (of 81)",98,c(0,40,81))+
 (dot("unmatched_predicted","Additional calls",101,c(0,40,80))+hide_y)+
 (dot("matched_LD_leads","LD matches (of 14)",17,c(0,7,14))+hide_y),"07d_mouse",11,5)
locus_mouse <- function(tt,ch,lo,hi,name,title){
 x <- read.csv(gzfile(paste0("data/benchmark/mouse/",tt,".csv.gz")))
 z <- subset(mm,trait==tt & as.logical(measured_sig) & !is.na(GRCm39))
 i <- match(z$marker,x$marker)
 stopifnot(all(z$chr==ch),all(x$measured_p[i]<.05/nrow(x)),
  all(x$Predictotype_p[i]<.05/nrow(x)), nrow(z)==if(tt=="HDL")24 else 25)
 tab <- do.call(rbind,lapply(c("Measured","Predictotype","rrBLUP"),function(m){
  col <- if(m=="Measured")"measured_p" else paste0(m,"_p")
  data.frame(scan=m,bp=z$GRCm39,id=x$rs[i],score=-log10(x[[col]][i]),
    focal=x$rs[i]==if(tt=="HDL")"rs8245216" else "rs13478006")
 }))
 tab$scan <- factor(tab$scan,levels=unique(tab$scan))
 save_table(tab,paste0("mouse_",tt))
 ggplot(tab,aes(bp/1e6,score))+
 annotate("rect",xmin=lo/1e6,xmax=hi/1e6,ymin=-Inf,ymax=Inf,fill="#efb632",alpha=.7)+
 geom_vline(xintercept=(lo+hi)/2e6,colour="#B37700",linewidth=.65)+
 geom_hline(yintercept=-log10(.05/nrow(x)),linetype=2,linewidth=.45)+
 geom_point(shape=21,fill="white",stroke=.75,size=2.5)+
 geom_point(data=subset(tab,focal),shape=21,fill="black",size=3)+
 facet_grid(scan~.)+expand_limits(y=0)+labs(title=title,x=paste0("Chr ",ch," (Mb, GRCm39)"),y=expression(-log[10](italic(P))))+
 theme(strip.text.y=element_text(size=12),panel.spacing.y=grid::unit(.6,"lines"),axis.text=element_text(size=13))
}
stopifnot(any(mg$marker=="rs8245216"&mg$gene=="Apoa2"&mg$distance_bp==14640),
 any(mg$marker=="rs13478006"&mg$gene=="Alpl"&mg$distance_bp==21338),
 any(ml$trait=="ALP"&ml$model=="Predictotype"&round(ml$dosage_r2,3)==.995,na.rm=TRUE))
draw(locus_mouse("HDL",1,171052623,171053948,"Apoa2","HDL cholesterol  ·  Apoa2")+
 locus_mouse("ALP",4,137469044,137523695,"Alpl","Alkaline phosphatase  ·  Alpl"),"07e_mouse_loci",10.8,8)
