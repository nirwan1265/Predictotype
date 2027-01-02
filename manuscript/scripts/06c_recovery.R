# Preserve method order across facets. Every column is a count with its own scale.
v <- summary9[order(summary9$recovered,summary9$top10),]
f <- c("predicted_leads","recovered","top10")
cols <- c("Significant leads called","Measured leads matched","Top-ten matches")
z <- do.call(rbind,lapply(f,function(j)data.frame(method=v$model,type=j,n=v[[j]])))
z$method <- factor(z$method,v$model)
z$type <- factor(z$type,f,cols)
p <- ggplot(z,aes(n,method))+
 geom_col(aes(fill=type),width=.6)+scale_fill_viridis_d(end=.73)+
 geom_text(aes(label=format(n,big.mark=",",trim=TRUE)),size=5.5,hjust=-.16)+
 scale_x_continuous(expand=expansion(mult=c(0,.37)),breaks=scales::breaks_pretty(n=3))+
 scale_y_discrete(labels=lab9)+facet_grid(.~type,scales="free_x")+
 labs(x="Count across 199 matched plant scans",y=NULL)+clear+
 theme(strip.text=element_text(size=13,face="bold"),panel.spacing.x=grid::unit(.5,"cm"))
draw(p,"06c_recovery",10.2,5.85)
