# Extract one predeclared layer: SoilGrids total N, 0–5 cm, 1 km.
# Input is the exact-ID environment table already used in the Qx pilot.
args<-commandArgs(TRUE);stopifnot(length(args)==3L)
input<-args[1];raster<-args[2];out<-args[3]
if(dir.exists(out))stop("Preserve existing extraction")
suppressPackageStartupMessages(library(terra))
env<-read.csv(input,check.names=FALSE);stopifnot(!anyDuplicated(env$sample),nrow(env)==1435)
r<-rast(raster);stopifnot(nlyr(r)==1,nzchar(crs(r)),all(scoff(r)==matrix(c(1,0),nrow=1)))
# Raster units are not embedded. The supplied Landadapt extraction script and
# ISRIC SoilGrids units documentation identify nitrogen as cg/kg; no scale
# has already been applied by terra (checked above). Divide once by 100.
coords<-unique(env[,c("longitude","latitude")]);pts<-vect(coords,geom=c("longitude","latitude"),crs="EPSG:4326")
pts<-project(pts,crs(r));raw<-extract(r,pts,method="simple",ID=FALSE)[[1]]
if(any(is.finite(raw)&raw<0))stop("Negative values: inspect nodata metadata")
coords$soil_N_raw_cg_kg<-raw;coords$soil_N_g_kg<-raw/100
key<-function(x)paste(format(x$longitude,digits=16),format(x$latitude,digits=16),sep=":")
at<-match(key(env),key(coords));stopifnot(!anyNA(at))
result<-cbind(env,coords[at,c("soil_N_raw_cg_kg","soil_N_g_kg")])
dir.create(out,recursive=TRUE)
write.csv(result,file.path(out,"environment_soil_n.csv"),row.names=FALSE)
write.csv(coords,file.path(out,"site_extraction.csv"),row.names=FALSE)
jsonlite::write_json(list(layer="total nitrogen",depth_cm=c(0,5),resolution_m=res(r),source=raster,
 stored_units="cg/kg",analysis_units="g/kg",conversion_divisor=100,terra_scale_offset=as.numeric(scoff(r)),
 extraction="Transform WGS84 points to native Homolosine CRS; nearest containing-cell value; no interpolation or gap filling",
 target_accessions=nrow(env),unique_sites=nrow(coords),finite_accessions=sum(is.finite(result$soil_N_g_kg)),
 missing_accessions=sum(!is.finite(result$soil_N_g_kg)),minimum_g_kg=min(raw,na.rm=TRUE)/100,maximum_g_kg=max(raw,na.rm=TRUE)/100,
 unit_evidence=c("Landadapt/scripts/geno_env/08_extract_env_all_species.R labels nitrogen as cg/kg",
 "https://docs.isric.org/globaldata/soilgrids/SoilGrids_faqs_01.html"),
 caveats=c("Predicted total N, not measured available N, fertilizer application or historical trial nutrient exposure",
 "1km aggregation, modern mapped conditions and collection-coordinate uncertainty retained")),file.path(out,"extraction_audit.json"),pretty=TRUE,auto_unbox=TRUE,na="null")
cat("Extracted",sum(is.finite(result$soil_N_g_kg)),"of",nrow(env),"target accessions; missing",sum(!is.finite(result$soil_N_g_kg)),"\n")
