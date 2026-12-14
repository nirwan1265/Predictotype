# Export the user-supplied published gene tables. No measured FT values inferred.
paths <- c(
  SupplementaryTable2="/Users/nirwantandukar/Downloads/41588_2017_BFng3784_MOESM83_ESM (1).xlsx",
  SupplementaryTable3="/Users/nirwantandukar/Downloads/41588_2017_BFng3784_MOESM84_ESM.xlsx")
out <- "docs/results/romero_navarro_reference"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
for(label in names(paths)) {
 d <- as.data.frame(readxl::read_excel(paths[[label]]))
 stopifnot(all(c("seqnames","start","end","ID")%in%names(d)),!anyNA(d$ID))
 write.csv(d,file.path(out,paste0(label,".csv")),row.names=FALSE)
}
write.csv(data.frame(file=unname(paths),table=names(paths),md5=unname(tools::md5sum(paths))),
          file.path(out,"source_workbooks.csv"),row.names=FALSE)
