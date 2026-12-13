# Metadata/environment extraction only; no genotype processing or model training.
# Called by arabidopsis_rainfall.py prepare: GEO_CSV RASTER OUTPUT_CSV BLOCK_KM
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=4L) stop("Expected geolocation CSV, BIO12 raster, output CSV, block size (km)")
for(p in c("terra","data.table")) if(!requireNamespace(p,quietly=TRUE)) stop("Install R package: ",p)
geo <- data.table::fread(args[1],colClasses=list(character=c("sample_id","species","coord_flag")))
geo <- geo[geo$species=="Arabidopsis thaliana",]
if(!nrow(geo) || anyDuplicated(geo$sample_id)) stop("Missing/duplicate Arabidopsis geolocation IDs")
block <- as.numeric(args[4])*1000
if(!is.finite(block) || block<=0) stop("Invalid block size")
geo$lon <- as.numeric(geo$lon);geo$lat <- as.numeric(geo$lat)
ok <- is.finite(geo$lon)&is.finite(geo$lat)&abs(geo$lon)<=180&abs(geo$lat)<=90 &
      !(geo$lon==0 & geo$lat==0) & !is.na(geo$coord_flag) &
      geo$coord_flag %in% c("ok","shared site (village/town)")
r <- terra::rast(args[2])
if(terra::nlyr(r)!=1L || !terra::is.lonlat(r) ||
   !isTRUE(all.equal(as.numeric(terra::res(r)),rep(1/6,2),tolerance=1e-7)))
  stop("Expected the WorldClim 2.1 BIO12 10 arc-minute raster")
pts <- terra::vect(as.data.frame(geo[ok,c("lon","lat"),with=FALSE]),geom=c("lon","lat"),crs="EPSG:4326")
rp <- terra::project(pts,terra::crs(r))
value <- terra::extract(r,rp,ID=FALSE)[[1]]
if(any(value<0,na.rm=TRUE)) stop("Negative precipitation: inspect raster nodata/units")
cell <- terra::cellFromXY(r,terra::crds(rp))
# Geographic validation groups on a fixed equal-area grid; not rainfall-value bins.
xy <- terra::crds(terra::project(pts,"EPSG:6933"))
geo$coordinate_valid <- ok
geo$BIO12 <- NA_real_;geo$rainfall_cell <- NA_real_;geo$geo_block <- NA_character_
geo$BIO12[ok] <- value;geo$rainfall_cell[ok] <- cell
geo$geo_block[ok] <- paste(floor(xy[,1]/block),floor(xy[,2]/block),sep=":")
data.table::fwrite(geo[,c("sample_id","lon","lat","coord_flag","coordinate_valid","BIO12","rainfall_cell","geo_block"),with=FALSE],args[3],na="NA")
message("Extracted rainfall metadata for ",sum(ok)," accessions with accepted coordinates.")
