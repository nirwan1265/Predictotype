src <- by_model("source")
z <- data.frame(pair=main$j,split=factor(c(10,35,100)[1+main$j%/%30]),
                gain=main$recovered-src$recovered,extra=main$unmatched-src$unmatched)
save_table(z,"source_contrast")
p <- ggplot(z,aes(extra,gain,shape=split,colour=split))+
 geom_hline(yintercept=0,colour="black",linewidth=.5)+
 geom_vline(xintercept=0,colour="black",linewidth=.5)+
 geom_point(size=3.6,alpha=.9)+scale_colour_viridis_d(end=.76,labels=c("10 generations","35 generations","100 generations"))+
 scale_shape_manual(values=c(16,17,15),labels=c("10 generations","35 generations","100 generations"))+
 labs(x="Change in unmatched leads",y="Change in recovered regions")+
 theme(legend.position="bottom",legend.direction="horizontal",legend.justification="center",legend.background=element_blank())
draw(p,"06b_pairs",8.8,5.3)
print(table(z$gain>0,z$extra<0))
