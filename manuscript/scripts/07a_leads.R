plant <- function(name) infile(paste0("plant/",name))
hits <- plant("reviewed_matches")
hits <- subset(hits,model=="Predictotype")
pt <- subset(pred,model=="Predictotype")
hits$prediction_r <- pt$r[match(hits$task,pt$task)]
stopifnot(nrow(hits)==20,length(unique(hits$region))==9,sum(hits$region=="L23")==10,
          max(hits$dosage_r2[hits$species=="Arabidopsis"])<.03,sum(hits$marker==hits$predicted_lead)==2)
save_table(hits,"plant_matches")
short <- plant("high_r_genes")
stopifnot(nrow(short)==90,length(unique(short$task))==13,min(short$prediction_r)>=.6)
key <- match(paste(short$task,short$measured_marker),paste(hits$task,hits$marker))
short$interval_candidate <- hits$candidate[key]
short$interval_candidate_id <- hits$gene[key]
short$interval_candidate_distance_bp <- hits$from_measured[key]
short$reference <- hits$literature[key]
short$symbol[short$gene_id=="Zm00001d010752"] <- "ZCN8"
stopifnot(sum(short$interval_candidate=="GW5",na.rm=TRUE)==12)
save_table(short,"gene_shortlist")
hits$group <- ifelse(hits$region=="L23","Rice  •  GW5",ifelse(hits$region=="L24","Rice  •  OsZIP7","Arabidopsis"))
hits$group <- factor(hits$group,c("Rice  •  GW5","Rice  •  OsZIP7","Arabidopsis"))
labels <- c("Seed width","Brown rice length","Brown rice width","Length / width","Brown rice L / W","Flowering time","Raffinose","Precipitation")
names(labels) <- c("Seed_width","Brown_rice_seed_length","Brown_rice_seed_width","Seed_length_width_ratio","Brown_rice_length_width_ratio","FT10","RAFFINOSE_32C","BIO12")
hits$id <- paste(labels[hits$trait],ifelse(hits$species=="rice",hits$hold,paste0("Chr ",hits$chr)),"·",sprintf("%.3f",hits$measured_pos/1e6))
hits$id <- factor(hits$id,levels=hits$id[order(-as.integer(hits$group),hits$dosage_r2)])
long <- rbind(transform(hits,metric="Phenotype correlation",value=prediction_r),transform(hits,metric="Marker LD",value=dosage_r2))
long$metric <- factor(long$metric,c("Phenotype correlation","Marker LD"))
p <- ggplot(long,aes(value,id))+
 geom_segment(aes(x=0,xend=value,yend=id),linewidth=.85,colour="grey70")+
 geom_point(aes(fill=marker==predicted_lead),size=3.2,stroke=.9,shape=21)+scale_fill_manual(values=c("white","black"))+
 geom_text(aes(label=sprintf("%.3f",value)),hjust=-.24,size=4.6)+
 scale_x_continuous(breaks=c(0,.5,1),limits=c(-.04,1.31),expand=c(0,0))+
 facet_grid(group~metric,scales="free_y",space="free_y")+
 labs(x=NULL,y=NULL)+clear+theme(axis.text.y=element_text(size=13),strip.text.y=element_text(size=12),panel.spacing=grid::unit(10,"pt"))
draw(p,"07a_lead_ld",10.6,9.2)
