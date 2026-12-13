# Synthetic saved outputs only. No user genotypes, rainfall or model fitting.
source("scripts/arabidopsis_rainfall_gwas.R")
for(p in c("terra","data.table","jsonlite","digest","rrBLUP"))
  if(!requireNamespace(p,quietly=TRUE)) stop("Install test dependency: ",p)
root <- tempfile("rainfall-synthetic-");dir.create(root)
set.seed(193)
ids <- paste0("s",sprintf("%02d",1:36))
G <- matrix(rbinom(36*60,2,.4),36,60,dimnames=list(ids,paste0("v",1:60)))
map <- data.frame(marker=colnames(G),chromosome=1,position=1:60,counted_allele="A")
y <- 500+G[,1]*100+rnorm(36,sd=30)
model_dir <- file.path(root,"model-run");dir.create(model_dir);dir.create(file.path(model_dir,"inputs"))
geo <- data.frame(sample=ids,lon=seq(-10,20,length.out=36),lat=seq(20,50,length.out=36)+rnorm(36),
  rainfall_cell=c(1,1,3:36),coordinate_valid=TRUE,BIO12=c(y[1:32],rep(NA,4)))
geo$BIO12[2] <- geo$BIO12[1]
gpath <- file.path(root,"target_geography.csv");ypath <- file.path(root,"target_BIO12.csv")
write.csv(geo,gpath,row.names=FALSE)
write.csv(data.frame(sample=ids[1:32],BIO12=geo$BIO12[1:32]),ypath,row.names=FALSE)
cohort <- list(evaluation_ids=ids[1:32],target_phenotypes=ypath,target_geography=gpath,
  target_sha256=digest::digest(ypath,algo="sha256",file=TRUE),
  target_geography_sha256=digest::digest(gpath,algo="sha256",file=TRUE),
  association_policy=list(marker_scope="Synthetic LD panel",predicted_outcome="Exploratory"))
jsonlite::write_json(list(trait="BIO12",selection_arms=c("ld"),target_ids=ids,cohort=cohort),
  file.path(root,"settings.json"),auto_unbox=TRUE)
write.csv(data.frame(model="rrblup",status="ok"),file.path(model_dir,"summary.csv"),row.names=FALSE)
write.csv(data.frame(model="rrblup",sample=ids,observed=geo$BIO12,predicted=y),
  file.path(model_dir,"target_predictions.csv"),row.names=FALSE)
write.table(data.frame(sample=ids,G,check.names=FALSE),file.path(model_dir,"inputs/genotypes.tsv"),
  sep="\t",quote=FALSE,row.names=FALSE)
write.csv(map,file.path(model_dir,"inputs/map.csv"),row.names=FALSE)
saveRDS(list(markers=map$marker),file.path(model_dir,"preprocessing.rds"))
a <- run_rainfall_gwas(model_dir,block_size=11L)
b <- run_rainfall_gwas(model_dir,outcome="predicted",block_size=11L)
c <- run_rainfall_gwas(model_dir,outcome="predicted",all_targets=TRUE,block_size=11L)
stopifnot(a$summary$n==31L,b$summary$n==31L,c$summary$n==36L)
da <- readRDS(file.path(a$output_dir,"association_design.rds"))
db <- readRDS(file.path(b$output_dir,"association_design.rds"))
stopifnot(identical(da$ids,db$ids),identical(da$X,db$X),identical(da$K,db$K),
          all(c("longitude","latitude") %in% colnames(da$X)),!"s02" %in% da$ids)
scores <- read.csv(file.path(a$output_dir,"associations.csv"))
stopifnot(isTRUE(all.equal(scores$p_bonferroni,p.adjust(scores$p_value,"bonferroni",n=60))))
write("changed",gpath)
stopifnot(inherits(try(run_rainfall_gwas(model_dir),silent=TRUE),"try-error"))

# Exercise extraction with a synthetic WorldClim-shaped raster and coordinate flags.
r <- terra::rast(nrows=1080,ncols=2160,xmin=-180,xmax=180,ymin=-90,ymax=90,crs="EPSG:4326")
terra::values(r) <- 500
raster <- file.path(root,"synthetic_rain.tif");terra::writeRaster(r,raster,overwrite=TRUE)
points <- data.frame(species="Arabidopsis thaliana",sample_id=c("valid","zero","missing","centroid"),
  lon=c(10,0,NA,20),lat=c(30,0,NA,40),coord_flag=c("ok","ok","ok","country centroid - exclude"))
g <- file.path(root,"coordinates.csv");e <- file.path(root,"extracted.csv")
write.csv(points,g,row.names=FALSE)
status <- system2(file.path(R.home("bin"),"Rscript"),shQuote(c("--vanilla","scripts/extract_arabidopsis_rainfall.R",g,raster,e,"200")))
stopifnot(status==0L)
extracted <- read.csv(e)
stopifnot(extracted$BIO12[extracted$sample_id=="valid"]==500,
          all(is.na(extracted$BIO12[extracted$sample_id!="valid"])))
unlink(root,recursive=TRUE)
cat("Synthetic extraction and target GWAS passed: one accession/cell, matched designs, explicit all-target option, hash guards.\n")
