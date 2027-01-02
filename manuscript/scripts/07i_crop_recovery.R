# Run from manuscript/ after sourcing 03_theme.R.
models <- c("Predictotype","rrBLUP","RF","SVR","XGBoost","LightGBM","RKHS","BayesB","BayesCpi")
folders <- list.dirs("results/expansion3/results", recursive=FALSE)
folders <- folders[grepl("soybean_|barley_.*_HEA_", basename(folders))]
cells <- do.call(rbind, lapply(folders, function(folder) {
  leads <- read.csv(file.path(folder,"leads.csv"))
  leads <- subset(leads, model == "measured" & as.logical(significant))
  matches <- read.csv(file.path(folder,"matches.csv"))
  scores <- read.csv(file.path(folder,"scores.csv"))
  d <- expand.grid(marker=leads$marker, model=models, stringsAsFactors=FALSE)
  d$hit <- paste(d$marker,d$model) %in% paste(matches$measured,matches$model)
  stopifnot(all(tapply(d$hit,d$model,sum)[scores$model] == scores$recovered))
  key <- strsplit(basename(folder),"_")[[1]]
  tag <- if (key[1]=="soybean") key[2] else if (key[2]=="WL") "water-limited" else "well-watered"
  d$label <- paste(tag, tail(key,1), sub("^BOPA2_","",d$marker), sep="   ")
  d$species <- if(key[1]=="soybean") "Soybean" else "Barley heading date"
  d
}))
cells$model <- factor(cells$model,levels=models)
cells$label <- factor(cells$label,levels=rev(unique(cells$label)))
p <- ggplot(cells,aes(model,label,fill=hit)) +
  geom_tile(colour="grey75",linewidth=.35,width=.86,height=.80) +
  scale_fill_manual(values=c("FALSE"="white","TRUE"="black"),
                    breaks=c("TRUE","FALSE"), labels=c("Recovered","Missed")) +
  facet_grid(species~.,scales="free_y",space="free_y") +
  labs(x=NULL,y=NULL) + plot_theme +
  theme(legend.position="bottom",legend.direction="horizontal",
        panel.grid=element_blank(),axis.line=element_blank(),
        axis.text.x=element_text(angle=45,hjust=1),axis.text.y=element_text(size=13),
        strip.text.y=element_text(size=13))
draw(p,"crop_lead_recovery",10.7,7.1)
