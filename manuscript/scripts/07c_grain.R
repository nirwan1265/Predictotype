ld <- plant("tej_ld")
m <- ld[match(c("id5002861","id5002870"),ld$marker),]
m$bp <- plant("reviewed_matches")$measured_pos[match(m$marker,plant("reviewed_matches")$marker)]
stopifnot(all(m$bp==c(5530647,5537852)),all(m$paired_n==87),all(m$r2==1),
          all(m$Predictotype_p<.05/7093),all(m$measured_p<.05/7093))
gene <- subset(plant("genes"),gene=="Os05g0190300")[1,]
ex <- plant("grain_expression")
save_table(ex,"grain_expression")
early <- subset(ex,unit=="unique_exon_reads" & gene=="Os05g0190300")
late <- subset(ex,unit=="FPKM" & gene=="Os05g0190300")
stopifnot(nrow(early)==10,max(early$value)==2,nrow(late)==17,sum(late$value==0)==13)
cis <- infile("cis_leads")
stopifnot(nrow(cis)==4,sum(cis$measured_p<cis$threshold)==1,sum(cis$Predictotype_p<cis$threshold)==3)
a <- ggplot(m,aes(bp/1000,0))+
 annotate("segment",x=min(m$bp)/1000,xend=max(m$bp)/1000,y=0,yend=0,linewidth=.9)+
 annotate("rect",xmin=gene$start/1000,xmax=gene$end/1000,ymin=-.13,ymax=.13,fill="grey35")+
 annotate("text",x=(gene$start+gene$end)/2000,y=.37,label="Os05g0190300",fontface="italic",size=5.4)+
 geom_point(size=4)+geom_text(aes(label=marker),nudge_y=.37,size=5.3)+
 geom_text(aes(label=format(bp,big.mark=",",scientific=FALSE)),nudge_y=-.4,size=5)+
 coord_cartesian(xlim=c(5529,5539.3),ylim=c(-.6,.6))+
 labs(title="Rice chromosome 5   ·   IRGSP-1.0 positions in bp")+
 theme_void()+theme(plot.title=element_text(size=14,hjust=.5,face="bold"))
mk <- function(d,title,ylabel){
 d$sample_id <- seq_len(nrow(d))
 ggplot(d,aes(sample_id,value))+geom_point(size=3.6)+
 scale_x_continuous(breaks=seq(1,nrow(d),by=3))+
 labs(title=title,x="Sample index",y=ylabel)+theme(axis.text=element_text(size=13))
}
b <- mk(early,"Endosperm, 4–5 days after flowering","Unique exon reads")+
 scale_y_continuous(breaks=0:2)
c1 <- mk(late,"Grain-filling study","FPKM")
draw(a/(b+c1)+plot_layout(heights=c(1,2.5)),"07c_grain",10,5.5)
