a <- plant("tps1")
start <- 29552340
end <- 29560912
a$dist <- pmax(0,start-a$position,a$position-end)
cols <- grep("_p$",names(a),value=TRUE)
stopifnot(length(cols)==10,all(table(a$task)==c(413,488)))
detail <- subset(a,dist<=10000)
stopifnot(all(as.matrix(detail[cols])>detail$threshold))
save_table(detail,"tps1_markers")
s <- do.call(rbind,lapply(split(a,a$task),function(x)do.call(rbind,lapply(c(0,10000),function(w){
  z <- subset(x,dist<=w)
  data.frame(task=x$task[1],target_n=x$n[1],flank=w,markers=nrow(z),threshold=x$threshold[1],
    min_measured=min(z$measured_p),min_Predictotype=min(z$M16_p),min_any=min(as.matrix(z[cols])),
    max_r2_to_29340858=max(z$r2_29340858))
}))))
save_table(s,"tps1_scan")
x <- subset(a,task==227)
long <- rbind(transform(x,p=measured_p,scan="Measured"),transform(x,p=M16_p,scan="Predictotype"))
long$scan <- factor(long$scan,c("Measured","Predictotype"))
track <- annotate("rect",xmin=start/1e6,xmax=end/1e6,ymin=-Inf,ymax=Inf,fill="#f5ca46",alpha=.65)
axis <- scale_x_continuous(limits=c(29,30),breaks=seq(29,30,.2),expand=c(0,0))
q <- ggplot(long,aes(position/1e6,-log10(p)))+track+
 geom_hline(yintercept=-log10(x$threshold[1]),linetype=2)+
 geom_point(aes(fill=p<=threshold),shape=21,size=2.1,stroke=.45)+scale_fill_manual(values=c("white","black"))+
 geom_vline(xintercept=29.340858,linetype=3)+axis+facet_grid(scan~.)+
 labs(x=NULL,y=expression(-log[10](italic(P))),title="Raffinose at 32 °C in 207 Ath1001 accessions")+
 theme(legend.position="none",axis.text.x=element_blank(),strip.text.y=element_text(size=13))
r <- ggplot(x,aes(position/1e6,r2_29340858))+track+geom_vline(xintercept=29.340858,linetype=3)+
 geom_point(size=1.7,alpha=.65)+axis+scale_y_continuous(breaks=c(0,.5,1))+
 labs(x="Chromosome 1 (Mb, TAIR10)",y=expression("LD ("*r^2*")"))+
 annotate("text",x=29.57,y=.89,label="TPS1",fontface="italic",size=5,hjust=0)
draw(q/r+plot_layout(heights=c(2,1)),"07b_tps1",9.8,7.6)
