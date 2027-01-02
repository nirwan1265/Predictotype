# Run from manuscript/. No individual-level data required.
options(stringsAsFactors=FALSE)
infile <- function(s) read.csv(paste0("data/benchmark/",s,".csv"),check.names=FALSE,fileEncoding="UTF-8")
dest <- "results/benchmark"
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
save_table <- function(x,s) write.csv(x,file.path(dest,paste0(s,".csv")),row.names=FALSE)
pool <- infile("pooled")
fold <- infile("mean_fold")
source("scripts/01b_match.R")
sim <- infile("prediction_signal")
null <- infile("prediction_null")
cal <- infile("calibration")
pilot <- infile("pilot")
keys <- c("organism","panel","trait","n")
mods <- names(pool)[-(1:4)]
stopifnot(nrow(pool)==353,identical(pool[keys],fold[keys]),!anyDuplicated(pool[keys[1:3]]),
  length(mods)==8,length(unique(pool$organism))==14,all(is.finite(as.matrix(pool[mods]))),
  all(is.finite(as.matrix(fold[mods]))),nrow(tr)==249,!anyDuplicated(tr$task),
  all(is.finite(as.matrix(tr[,-(1:2)]))),length(unique(gw$task))==199,
  !anyDuplicated(gw[c('task','model','rule')]),all(table(gw$task)==18),
  all(with(subset(gw,rule=="bonferroni"),recovered<=measured_leads)),all(table(sim$model)==576),
  all(sim$scans==30),all(null$null_scans==30),all(table(null$model)==144),
  all(cal$recovered+cal$unmatched==cal$calls))
print(range(pool$n));print(table(tr$species))
