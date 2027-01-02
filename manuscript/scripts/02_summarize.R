source("scripts/01_validate.R")
within_scores <- data.frame(model=mods,pooled=colMeans(pool[mods]),fold=colMeans(fold[mods]))
save_table(within_scores,"within")
org <- aggregate(pool[mods],pool["organism"],mean)
org$n <- as.integer(table(pool$organism)[org$organism])
save_table(org,"species")
paired <- function(x) {
 d <- x$Predictotype-x$rrBLUP
 c(wins=sum(d>0),ties=sum(d==0),losses=sum(d<0),median=median(d),mean=mean(d))
}
print(within_scores); print(rbind(pooled=paired(pool),fold=paired(fold)))
print(colMeans(org[mods]));print(length(unique(pool$panel)))
trm <- names(tr)[-(1:2)]
trans <- aggregate(tr[trm],tr['species'],mean)
save_table(trans,"transfer")
print(trans); print(tr[tr$task==223,])
g <- subset(gw,rule=="bonferroni")
g$design <- ifelse(g$species=="rice",g$source,g$species)
stopifnot(all(tapply(g$measured_leads,g$task,function(z)length(unique(z))==1)))
hits <- aggregate(cbind(measured_leads,predicted_leads,recovered)~design+model,g,sum)
print(hits);save_table(hits,"matches")
print(aggregate(recovered~model+rule,gw,sum))
print(aggregate(cbind(mean_r,regions,top10)~model,sim,mean))
print(aggregate(mean_r~model+H2,sim,mean))
print(aggregate(mean_r~model+split,sim,mean))
print(aggregate(mean_r~model+planned,sim,mean))
print(aggregate(FWER~model,null,mean))
print(pilot)
cals <- subset(cal,level=="5%" & model %in% c("source","rrBLUP","rrBLUP_support","M16_AdaptiveMajor_LD_RW","M16_AdaptiveMajor_LD_RW_support"))
cals$label <- c("Predictotype","Predictotype + support","rrBLUP","rrBLUP + support","Source GWAS")[match(cals$model,c("M16_AdaptiveMajor_LD_RW","M16_AdaptiveMajor_LD_RW_support","rrBLUP","rrBLUP_support","source"))]
cals <- cals[order(cals$recovered),]
save_table(cals,"calibrated")
print(cals)
wide <- as.data.frame(t(trans[trm]))
names(wide) <- trans$species
wide$model <- rownames(wide)
save_table(merge(summary9,wide,by="model"),"all_models")
matched9 <- subset(pred,task%in%tr$task)
save_table(merge(aggregate(cbind(mean=r)~species+design+model,matched9,mean),
                 aggregate(cbind(count=r)~species+design+model,matched9,length),
                 by=c("species","design","model"))[c("species","design","model","count","mean")],"prediction_matched")

# Count matches in each species on the identical set of tasks for every method.
species_hits <- aggregate(cbind(scans=rep(1,nrow(b)),measured_leads,predicted_leads,recovered)~species+model,b,sum)
species_hits <- merge(species_hits,aggregate(cbind(top10=recovered)~species+model,top,sum),by=c("species","model"))
species_hits$recovery_pct <- 100*species_hits$recovered/species_hits$measured_leads
stopifnot(nrow(species_hits)==27,all(tapply(species_hits$scans,species_hits$model,sum)==199))
save_table(species_hits,"gwas_by_species")
