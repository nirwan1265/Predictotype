# Reuse the audited one-to-one accession joins. Preserve raw missing values.
x <- as.data.frame(readxl::read_excel("docs/results/maize_phosphorus_audit/Wu2021_TableS1.xlsx",skip=1))
a <- read.csv("docs/results/maize_phosphorus_audit/sample_matches.csv",colClasses=c(sample="character",accession="character"))
ok <- a$status=="matched_provisional"
stopifnot(max(abs(x$P[a$workbook_row[ok]-2]-a$P[ok]))<1e-8)
counts <- list()
for(trait in c("Zn","Fe","Mg","Mn")) {
  d <- a
  d$value <- NA_real_
  d$value[ok] <- as.numeric(x[[trait]][d$workbook_row[ok]-2])
  d$included <- ok & is.finite(d$value)
  stopifnot(!anyDuplicated(d$workbook_row[d$included]))
  write.csv(d,file.path("docs/results/maize_extension_inputs",paste0(trait,".csv")),row.names=FALSE)
  counts[[trait]] <- data.frame(trait=trait,train=sum(d$included & d$role=="source_train"),
       test=sum(d$included & d$role=="target_test"),units="ug/g")
}
write.csv(do.call(rbind,counts),"docs/results/maize_extension_inputs/counts.csv",row.names=FALSE)
