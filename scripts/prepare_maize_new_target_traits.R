# Audit source labels for a frozen multi-trait transfer batch. No models fitted.
args <- commandArgs(TRUE)
out <- if(length(args)) args[1] else "docs/results/maize_new_target_traits_inputs"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
norm <- function(x) gsub("[^A-Z0-9]","",toupper(as.character(x)))
audit <- read.csv("docs/results/maize_phosphorus_audit/sample_matches.csv",colClasses=c(sample="character",accession="character"))
stopifnot(!anyDuplicated(audit$sample))
src <- audit[audit$role=="source_train",]
stopifnot(nrow(src)==1942,!anyDuplicated(src$sample))
ion <- as.data.frame(readxl::read_excel("docs/results/maize_phosphorus_audit/Wu2021_TableS1.xlsx",skip=1))
peiffer_path <- if(length(args)>=2) args[2] else "/Users/nirwantandukar/Documents/Research/data/Maize/Ames_Goodman/Peiffer2014Genetics_blupPhenos20150325.xlsx"
ph <- as.data.frame(readxl::read_excel(peiffer_path,sheet=1,na=c("NA",".")))
yield <- read.csv(file.path(out,"Gesteiro2023_TableS1.csv"),colClasses=c(genotype="character"))
manifest <- list(); omitted <- list()
write_trait <- function(trait,label,units,values,index,rule,source_url,group,observed=NULL) {
  status <- ifelse(lengths(index)==0,"unmatched",ifelse(lengths(index)>1,"ambiguous","matched"))
  row <- vapply(index,function(v) if(length(v)==1) v else NA_integer_,integer(1))
  repeated <- duplicated(row)|duplicated(row,fromLast=TRUE)
  status[status=="matched" & repeated & !is.na(row)] <- "ambiguous_reused_row"
  val <- rep(NA_real_,nrow(src));ok <- status=="matched"
  val[ok] <- values[row[ok]]
  status[ok & !is.finite(val)] <- "missing_trait"
  included <- status=="matched" & is.finite(val)
  d <- data.frame(sample=src$sample,accession=src$accession,value=val,
       phenotype_row=row,match_rule=rule,status,included)
  write.csv(d,file.path(out,paste0(trait,"_source_audit.csv")),row.names=FALSE)
  if(sum(included)<50) {
    omitted[[trait]] <<- list(reason="Fewer than 50 unambiguous measured source lines",n=sum(included));return()
  }
  stopifnot(!anyDuplicated(row[included]),sd(val[included])>0)
  write.csv(d[included,c("sample","accession","value","phenotype_row")],
       file.path(out,paste0(trait,"_source.csv")),row.names=FALSE)
  target_file <- ""
  if(!is.null(observed)) {
    target_file <- paste0("trait_inputs/",trait,"_nam_observed.csv")
    write.csv(observed,file.path(out,paste0(trait,"_nam_observed.csv")),row.names=FALSE)
  }
  manifest[[trait]] <<- data.frame(trait,label,units,group,n_train=sum(included),
     source_file=paste0("trait_inputs/",trait,"_source.csv"),source_url,
     nam_observed_file=target_file,stringsAsFactors=FALSE)
}
ok <- src$status=="matched_provisional"
ri <- as.integer(src$workbook_row)-2L
stopifnot(max(abs(ion$P[ri[ok]]-as.numeric(src$P[ok])))<1e-8)
elements <- c("Zn","Fe","Mg","Mn","Ca","K","Cu","B","Mo","Ni")
for(t in elements) {
  stopifnot(t %in% names(ion))
  idx <- lapply(seq_len(nrow(src)),function(i) if(ok[i]) ri[i] else integer())
  write_trait(t,paste("Grain",t),"micrograms per gram",ion[[t]],idx,
    "Previously audited unique accession-to-ionome row","https://doi.org/10.1093/g3journal/jkab059","grain_element")
}
# Yield labels are matched through exact normalized accession or the audited
# accession-to-inbred-name correspondence. No fuzzy names or suffix removal.
idx <- lapply(seq_len(nrow(src)),function(i) {
  aliases <- norm(src$accession[i])
  if(ok[i]) aliases <- c(aliases,norm(src$ionome_name[i]))
  which(norm(yield$genotype) %in% aliases[nzchar(aliases)])
})
for(t in c("GY","SY","SACC")) {
  label <- c(GY="Grain yield",SY="Stover yield",SACC="Saccharification efficiency")[[t]]
  units <- c(GY="g per plant at 14% grain moisture",SY="g dry stover per plant",SACC="nmol glucose per mg material per hour")[[t]]
  write_trait(t,label,units,yield[[t]],idx,"Exact normalized accession or previously audited inbred alias",
    "https://doi.org/10.3390/agronomy13051352","yield_biomass")
}
ames <- ph[ph$Panel=="AMES",]
idx <- lapply(norm(src$accession),function(k) which(norm(ames$Family_Inbred_Name)==k))
nam_meta <- read.csv("docs/results/maize_new_target_predictions/audit/nam_samples.csv",colClasses=c(sample="character",dna_sample="character"))
nam_meta <- nam_meta[nam_meta$population!="IBM",]
nam_ph <- ph[ph$Panel=="NAM",]
stopifnot(!anyDuplicated(nam_ph$Z_Num),nrow(nam_meta)==3847)
for(t in c("PH","EH","DTS","ASI")) {
  units <- if(t %in% c("PH","EH")) "cm" else "days"
  label <- c(PH="Plant height",EH="Ear height",DTS="Days to silking",ASI="Anthesis-silking interval")[[t]]
  obs <- data.frame(sample=nam_meta$sample,value=nam_ph[[t]][match(nam_meta$dna_sample,nam_ph$Z_Num)])
  stopifnot(!anyDuplicated(obs$sample))
  write_trait(t,label,units,ames[[t]],idx,"Exact normalized Ames accession in Peiffer AMES rows",
    "https://doi.org/10.1534/genetics.113.159152","architecture_phenology",obs)
}
catalog <- do.call(rbind,manifest)
catalog <- catalog[match(c("GY","SY","SACC",elements,"PH","EH","DTS","ASI"),catalog$trait,nomatch=0L),]
rownames(catalog)<-NULL
write.csv(catalog,file.path(out,"traits.csv"),row.names=FALSE)
experiments <- do.call(rbind,lapply(catalog$trait,function(t) data.frame(trait=t,target=c("nam","landrace"))))
experiments <- cbind(experiment=seq_len(nrow(experiments)),experiments)
write.csv(experiments,file.path(out,"experiments.csv"),row.names=FALSE)
models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
workers <- do.call(rbind,lapply(seq_len(nrow(experiments)),function(i) cbind(experiments[rep(i,9),],model=models)))
workers <- cbind(worker=seq_len(nrow(workers)),workers)
write.csv(workers,file.path(out,"workers.csv"),row.names=FALSE)
dir.create(file.path(out,"sources"),showWarnings=FALSE)
file.copy(peiffer_path,file.path(out,"sources/Peiffer2014_BLUPs.xlsx"),overwrite=TRUE)
file.copy("docs/results/maize_phosphorus_audit/Wu2021_TableS1.xlsx",file.path(out,"sources/Wu2021_TableS1.xlsx"),overwrite=TRUE)
write.csv(data.frame(path=c("sources/Peiffer2014_BLUPs.xlsx","sources/Wu2021_TableS1.xlsx","Gesteiro2023_TableS1.csv"),
  md5=unname(tools::md5sum(file.path(out,c("sources/Peiffer2014_BLUPs.xlsx","sources/Wu2021_TableS1.xlsx","Gesteiro2023_TableS1.csv"))))),
  file.path(out,"source_checksums.csv"),row.names=FALSE)
jsonlite::write_json(list(traits=nrow(catalog),omitted=omitted,
  nitrogen=list(present=FALSE,checked_sources=c("Wu2021 grain ionome", "Gesteiro2023 Table S1", "Peiffer2014 BLUPs"),
    note="None of these phenotype sources measures nitrogen. No proxy or conversion was substituted."),
  source_identity="Frozen 1942-line Ames genotype cohort; ambiguous/reused phenotype rows excluded",
  target_identity="NAM excludes one IBM-labelled line; existing 3539 landraces retained",
  limitations=c("Exact normalized aliases remain provisional; unresolved genetic relatives/aliases remain possible",
    "Ames genotype harmonization used Goodman as imputation reference",
    "Yield source is a selected, adapted Ames subset evaluated in Pontevedra in 2018 and 2019",
    "Target measurements absent except separate post-prediction NAM PH/EH/DTS/ASI evaluation",
    "Many traits and models create multiple-testing and retrospective interpretation risks")),
  file.path(out,"input_audit.json"),auto_unbox=TRUE,pretty=TRUE)
print(catalog[,c("trait","n_train","units")],row.names=FALSE)
