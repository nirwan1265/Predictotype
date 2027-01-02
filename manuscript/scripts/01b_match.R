# Complete cases for each endpoint, with the same tasks for all nine methods.
pred <- infile("prediction")
raw_scans <- subset(infile("scans"),species!="human")
alg <- c("BayesB","BayesCpi","LightGBM","RF","RKHS","SVR","XGBoost","rrBLUP","Predictotype")
stopifnot(setequal(unique(pred$model),alg),setequal(unique(raw_scans$model),alg),
          all(table(pred$task,pred$model)==1),length(unique(pred$task))==252,
          !anyDuplicated(raw_scans[c("task","rule","model")]),length(unique(raw_scans$task))==202)
tr <- reshape(pred[c("task","species","model","r")],direction="wide",idvar=c("species","task"),timevar="model")
names(tr) <- sub("^r[.]","",names(tr))
tr <- tr[apply(is.finite(as.matrix(tr[alg])) & abs(as.matrix(tr[alg]))<=1,1,all),c("species","task",alg)]
counts <- table(raw_scans$task,raw_scans$model)
matched <- as.integer(rownames(counts)[rowSums(counts==2)==9])
gw <- subset(raw_scans,task%in%matched)
stopifnot(setequal(setdiff(pred$task,tr$task),c(221,231,233)),setequal(setdiff(raw_scans$task,matched),c(221,231,233)),
          all(table(gw$rule,gw$model)==199),all(gw$rule%in%c("top10","bonferroni")),
          all(tapply(gw$markers,gw$task,function(z)length(unique(z))==1)))
b <- subset(gw,rule=="bonferroni")
top <- subset(gw,rule=="top10")
summary9 <- aggregate(cbind(measured_leads,predicted_leads,recovered)~model,b,sum)
summary9 <- merge(summary9,aggregate(cbind(top10=recovered)~model,top,sum),by="model")
summary9 <- merge(summary9,aggregate(cbind(external=recovered)~model,subset(b,design=="external"),sum),by="model")
stopifnot(all(summary9$measured_leads==195),sum(b$recovered[b$model=="Predictotype"])==20)
save_table(summary9,"recovery9")
save_table(tr,"matched_r")
save_table(subset(pred,!is.finite(r)|abs(r)>1),"excluded_correlations")
save_table(subset(raw_scans,!task%in%matched),"incomplete_scans")
save_table(aggregate(r~design+species+model,subset(pred,task%in%tr$task),mean),"prediction_design")
save_table(aggregate(recovered~species+model,top,sum),"top_by_species")
print(summary9)
