# Post-build audit, run from manuscript/.
library(pdftools)
doc <- pdf_text("predictotype.pdf")
tex <- c(readLines("predictotype.tex"), readLines("predictotype-supplement.tex"))
panels <- grep("^\\\\panelplot",tex,value=TRUE)
ids <- sub("^\\\\panelplot\\{[^}]*\\}\\{([^}]*)\\}.*","\\1",panels)
fig <- paste0(ifelse(grepl("/",ids), ids, file.path("results/benchmark",ids)),".pdf")
stopifnot(all(file.exists(fig)),
          all(vapply(fig,function(x)pdf_info(x)$pages==1,logical(1))))
log <- readLines("predictotype.log",warn=FALSE)
stopifnot(!any(grepl("undefined|Overfull|^! |multiply defined",log)),!any(grepl("??",doc,fixed=TRUE)))
doc_text <- gsub("[[:space:]]+"," ",paste(doc,collapse=" "))
stopifnot(all(vapply(c("Methods","Results","Starvation","BXD","Ath-HMDP","GluRIIC","DGRP","Apoa2","Alpl","rs8245216","rs13478006","Os05g0190300","GSE326035","COMT","11,259","8,218","7,513","9,119","5,343,859","18,590,741","159 distinct measured regions","fixed-SNP GBLUP recovered 70"),function(key) grepl(key,doc_text,fixed=TRUE),logical(1))))
cat("Checked",length(doc),"pages and",length(fig),"figure PDFs.\n")
