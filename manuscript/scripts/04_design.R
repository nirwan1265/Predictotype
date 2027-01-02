box <- data.frame(x=c(0,0,0,0,1,1,1,1),y=rep(4:1,2),
 head=c("Source population","11 cross-fitted learners","16 features per SNP","Weighted ridge fit",
 "Target population","Predicted phenotypes","Target-only GWAS","Measured-trait GWAS"),
 sub=c("Genotypes and measured trait","Three folds within training data","Shared network, LD and major effects",
 "Refit with selected mixture","Genotypes only at prediction","Apply the source-trained model","Scan the predicted values","Same lines, evaluation only"))
edges <- data.frame(x=c(0,0,0,1,1,1,.35),xend=c(0,0,0,1,1,1,.65),
 y=c(3.65,2.65,1.65,3.65,2.65,1.35,1),yend=c(3.36,2.36,1.36,3.36,2.36,1.64,3))
p <- ggplot(box,aes(x,y))+
 geom_rect(aes(xmin=x-.35,xmax=x+.35,ymin=y-.34,ymax=y+.34,fill=y==4),colour="black",linewidth=.5)+
 scale_fill_manual(values=c("white","black"))+
 geom_text(aes(y=y+.10,label=head,colour=y==4),size=5.6,fontface="bold")+
 geom_text(aes(y=y-.125,label=sub,colour=y==4),size=4.6)+
 scale_colour_manual(values=c("black","white"))+
 geom_segment(data=edges,aes(xend=xend,yend=yend),linewidth=.55,arrow=grid::arrow(length=grid::unit(2.5,"mm"),type="closed"))+
 annotate("text",x=1.06,y=1.5,label="Compare loci",hjust=0,size=4.4)+
 scale_x_continuous(expand=expansion(.01))+scale_y_continuous(expand=expansion(.02))+
 theme_void()+theme(legend.position="none")
draw(p,"01_design",10,6.1)
