a <- read.csv(gzfile("data/benchmark/loci.csv.gz"))
stopifnot(!anyDuplicated(a[c("task","marker")]),all(table(a$task)==c(15984,141491)))
locus <- function(id,bp,title) {
 x <- subset(a,task==id)
 cut <- .05/nrow(x)
 stopifnot(x$bp[which.min(x$Measured)]==bp || id==110)
 y <- subset(x,chr==5)
 y <- y[abs(y$bp - bp)<=250000,]
 gene <- c(18589418,18591506)
 if(id==110){
   map <- plant("rice_positions")
   ix <- match(y$marker,map$marker)
   stopifnot(all(y$bp==map$MSU6[ix]))
   y$bp <- map$IRGSP[ix]
   bp <- 5343881
   gene <- c(5365122,5366701)
 }
 z <- do.call(rbind,lapply(c("Measured","Predictotype","rrBLUP"),function(k)
  data.frame(pos=y$bp/1e6,p=-log10(y[[k]]),model=k,marker=y$marker)))
 z$model <- factor(z$model,unique(z$model))
 save_table(z,paste0("region_",id))
 ggplot(z,aes(pos,p)) +
 annotate("rect",xmin=gene[1]/1e6,xmax=gene[2]/1e6,ymin=-Inf,ymax=Inf,fill="#f5ca46",alpha=.85)+
 geom_hline(yintercept=-log10(cut),linetype=2,linewidth=.55)+
 geom_vline(xintercept=bp/1e6,colour="grey50",linetype=3,linewidth=.6)+
 geom_point(aes(colour=model),size=1.7,alpha=.80)+
 geom_point(data=z[z$p>=-log10(cut),],shape=21,stroke=.75,size=3.8,aes(fill=model))+
 scale_colour_viridis_d(end=.76,aesthetics=c("colour","fill"))+
 facet_grid(model~.)+scale_y_continuous(limits=c(0,max(9,ceiling(max(z$p)))),breaks=c(0,2,4,6,8))+
 scale_x_continuous(limits=bp/1e6+c(-.25,.25),breaks=round(bp/1e6,1)+c(-.2,0,.2))+
 labs(title=title,x=if(id==110)"Chr 5 (Mb, IRGSP-1.0)" else "Chr 5 (Mb, TAIR10)",y=expression(-log[10](italic(P))))+
 theme(legend.position="none",strip.text.y=element_text(angle=270,size=13),
 panel.spacing.y=grid::unit(.6,"lines"))
}
p1 <- locus(223,18590741,"Arabidopsis flowering time · DOG1")
p2 <- locus(110,5343859,"Rice seed width · GW5")
draw(p1+p2,"07_loci",10,8.6)
