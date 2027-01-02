library(ggplot2)
library(patchwork)
GRID_COLOUR <- "grey92"
GRID_WIDTH <- 0.35
plot_theme <- theme_minimal(base_size=24) +
 theme(plot.title=element_text(size=14,face="bold",hjust=.5,margin=margin(b=10)),
       axis.title.x=element_text(size=16,face="bold"),
       axis.title.y=element_text(size=16,face="bold"),
       axis.text.x=element_text(size=16,color="black"),
       axis.text.y=element_text(size=16,color="black"),
       axis.line=element_line(color="black"),
       panel.grid.major=element_line(color=GRID_COLOUR,linewidth=GRID_WIDTH),
       panel.grid.minor=element_blank(),
       legend.position="inside",legend.position.inside=c(.95,.95),
       legend.justification=c("right","top"),
       legend.background=element_rect(fill="white",color="grey70",linewidth=.4),
       legend.direction="vertical",legend.spacing.y=grid::unit(.2,"cm"),
       legend.title=element_blank(),legend.text=element_text(size=16),
       strip.text=element_text(size=15,face="bold"),
       plot.margin=margin(15,15,15,15))
theme_set(plot_theme)
draw <- function(p,id,w=9,h=6) {
 ggsave(file.path(dest,paste0(id,".pdf")),p,width=w,height=h,device=cairo_pdf,bg="white")
 ggsave(file.path(dest,paste0(id,".png")),p,width=w,height=h,dpi=180,bg="white")
}
# Use direct labels for crowded panels and open/filled symbols for pairs.
clear <- theme(legend.position="none",panel.grid.major.y=element_blank())
