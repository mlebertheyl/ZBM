library(sp)
library(sf)
library(scales)
library(INLA)
library(INLAspacetime)
library(inlabru)
library(patchwork)
library(fmesher)
library(ggplot2)
library(raster)
library(terra)
library(leaflet)
library(leafpop)
library(leaflet.extras)
library(htmltools)
library(tidyverse)
library(rnaturalearth)
library(lattice)
library(htmlwidgets)
library(widgetframe)
library(mapdata)
library(fields)
library(viridisLite)
library(RColorBrewer)
library(magick)
require(devtools)
library(ggmap)
library(stars)
library(fmesher)
library(viridis)

#fp <- file.path("ArticleCode")
#if (!dir.exists(fp)) dir.create(fp, recursive = TRUE)

# https://www.flaticon.com/
# dng_icon <- "dng.data/dugong.png"

bathym_ <- raster("dng.data/RSPbathym100m.tif")
crs_longlat <- CRS("+proj=longlat +datum=WGS84")
crs_km <- CRS("+proj=utm +zone=39 ellps=WGS84 +units=km")
bathym_longlat <- projectRaster(bathym_, crs = crs_longlat)
bathym_km <- projectRaster(bathym_, crs = crs_km)

# Data for all species from helicopter surveys.
Data_allspp <- readRDS("dng.data/RSP_survey_sightings.rds")
# Data Incidental Sightings Dugongs
Data_ISD <- readRDS("dng.data/incidental_sightings_dugongs.rds")
# Data for the 10 different species. 
# The list number corresponds to sppID, e.g. species 7 is spp[[7]]
spp_ <- 10
spp <- list()
for (s in 1:spp_) {
  data <- Data_allspp %>% filter(sp_grp_nam == paste0("spp", as.character(s)))
  spp[[s]] <- data
}

# Dugong = spp7
Data_7spp <- spp[[7]]
Data_ISD_ <- dplyr::select(Data_ISD, c(Lat, Long, geometry)) %>% 
  rename(lat = Lat, long = Long) %>% 
  mutate(method = "ISD")
spp7 <- dplyr::select(Data_7spp, c(lat, long, geometry)) %>% 
  mutate(method = "Survey")
all_dugong <- rbind(Data_ISD_, spp7)
st_crs(Data_ISD_)
Data_ISD <- st_transform(Data_ISD_, crs_km)
cords_Dng.xy <- st_coordinates(Data_ISD)
cords_Dng.sp <- SpatialPoints(cords_Dng.xy, proj4string = crs_km)

# creating polygons with terra
bathym <- terra::rast(bathym_longlat)
plot(bathym)
bathym_poly <- terra::as.polygons(bathym > -Inf)
plot(bathym_poly)
# getting coordinates for all the polygons
cords <- terra::crds(bathym)
# getting bathymetry values for all polygons
vals <- terra::extract(bathym, as.data.frame(cords))
# create df with cords and bathym values.
df_bath <- cbind(as.data.frame(cords), vals) %>% rename(bathymetry = layer)
# filter polygons corresponding to islands and sand patches, select x, y ordinates.
sea_cords <- df_bath %>% dplyr::filter(bathymetry <= -2) %>% dplyr::select(x,y)
island_cords <- df_bath %>% dplyr::filter(bathymetry > -2) %>% dplyr::select(x,y)

# boundary of the study area:
# raster w/o the boundary
raster_study.area <- bathym_longlat
raster_study.area[raster_study.area < -500] <- NA
# opposite
raster_deep.sea<- bathym_longlat
raster_deep.sea[raster_deep.sea>= -500] <- NA
# plot
plot(raster_study.area); plot(raster_deep.sea)

# raster w/o islands
# islands have r = 0.01
raster_no.islands <- raster_study.area
raster_no.islands[raster_no.islands >= 0] <- NA # create raster with NA values for islands.
# opposite
# boundary and islands have range = 0.01
raster_islands <- bathym_longlat
raster_islands[raster_islands < 0 & raster_islands >= -500] <- NA 
# plot
plot(raster_no.islands); plot(raster_islands)
raster_b1 <- raster_islands

# raster w/o islands (b1) and b2 
# 90% between -10 and 0 depth, https://www.nature.com/articles/s41598-021-04412-3
# ratio = 0.1/0.9 ~ 0.11
raster_no.b2 <- raster_no.islands
raster_no.b2[raster_no.b2 < -50] <- NA
# opposite
raster_b2 <- raster_no.islands
raster_b2[raster_b2 >= -50] <- NA
# plot
plot(raster_no.b2); plot(raster_b2)
#-50 effectively filters the barriers and leaves the area in the middle as normal area

# i could, in theory, have a third barrier
raster_no.b3 <- raster_no.b2
raster_no.b3[raster_no.b3 < -30] <- NA
# opposite
raster_b3 <- raster_no.b2
raster_b3[raster_b3 >= -30] <- NA
# plot
plot(raster_no.b3); plot(raster_b3)

# from terra lib
# SpatRaster
spatr_no.island <- terra::rast(raster_no.islands)
# SpatVector
spatvect_no.island <- terra::as.polygons(spatr_no.island > -Inf) # bathym_poly
#SpatialPolygonsDataFrame 
spdf.water <- as(spatvect_no.island, "Spatial") # bathym_sp_df
# for the mesh I need b2 without NA

# There's one observation that is out of the bathymetry map
spdf.water@bbox
Data_ISD <-
  Data_ISD %>% filter(long > spdf.water@bbox[1,1] &long < spdf.water@bbox[1,2] 
                      &lat > spdf.water@bbox[2,1] &lat < spdf.water@bbox[2,2])
# data inside the mesh box                  
cords_Dng.xy <- st_coordinates(Data_ISD)
cords_Dng.sp <- SpatialPoints(cords_Dng.xy, proj4string = crs_km)

sp4msh <- spTransform(spdf.water, crs_km)
spdf.water <- sp4msh

pl.sel <- SpatialPolygons(list(Polygons(list(Polygon(
  cbind(c(-945, -920, -880, -880, -940, -965, -945), 
        c(2880, 2856, 2856, 2900, 2987, 2985, 2880)),
  FALSE)), '0')), proj4string = crs_km)
plot(pl.sel)

spatr_bathym <- terra::rast(bathym_longlat)
# SpatVector
spatvect_bathym <- terra::as.polygons(spatr_bathym > -Inf) # bathym_poly
#SpatialPolygonsDataFrame 
spdf.bathym <- as(spatvect_bathym, "Spatial") # bathym_sp_df

sp4perimeter <- spTransform(spdf.bathym, crs_km)
#ex poly.water.book <- gDifference(pl.sel, sp4perimeter)
pl.sel.sf <- st_as_sf(pl.sel)
perimeter.sf <- st_as_sf(sp4perimeter)
poly.water.book.sf <- st_difference(pl.sel.sf, perimeter.sf)
poly.water.book <- as_Spatial(poly.water.book.sf)

plot(pl.sel, col = alpha("skyblue", 0.5), asp = 1)
plot(sp4perimeter, add = TRUE, col = alpha(gray(0.9), 0.5))
plot(poly.water.book.sf, col = alpha("skyblue", 0.5))

spatr.b1 <- terra::rast(raster_b1)
spatv.b1 <- terra::as.polygons(spatr.b1 > -Inf) # bathym_poly
spdf.b1_ <- as(spatv.b1, "Spatial") 
spdf.b1 <- spTransform(spdf.b1_, crs_km)

sp.b1_ <- geometry(spdf.b1)
n.spb1 <- length(sp.b1_@polygons[[1]]@Polygons)
idx.spb1 <- seq(1:n.spb1)
sea_list = lapply(idx.spb1, function(n) Polygon(sp.b1_@polygons[[1]]@Polygons[[n]]@coords, hole = F)) 
set.seed(17)
sp.b1 <- SpatialPolygons(list(Polygons(sea_list, ID = runif(1)))) #poly1

sp.b1.ex <- SpatialPolygons(c(sp.b1@polygons, poly.water.book@polygons))

# Spatial polygons for barrier 2, between -10 and -500, poly2
spatr.b2 <- terra::rast(raster_b2)
spatv.b2 <- terra::as.polygons(spatr.b2 > -Inf) # bathym_poly
spdf.b2_ <- as(spatv.b2, "Spatial") 
spdf.b2 <- spTransform(spdf.b2_, crs_km)

sp.b2_ <- geometry(spdf.b2)
n.spb2 <- length(sp.b2_@polygons[[1]]@Polygons)
idx.spb2 <- seq(1:n.spb2)
sea_list2 = lapply(idx.spb2, function(n) Polygon(sp.b2_@polygons[[1]]@Polygons[[n]]@coords, hole = F)) 
set.seed(602)
sp.b2 <- SpatialPolygons(list(Polygons(sea_list2, ID = runif(1)))) #poly2

# WITH spb1 <- spb1.ex
sp.b1 <- sp.b1.ex
sp.bars <- SpatialPolygons(c(sp.b1@polygons, sp.b2@polygons)) #poly.original

# SpatRaster
spatr_no.barriers <- terra::rast(raster_no.b2)
# SpatVector
spatvect_no.barriers <- terra::as.polygons(spatr_no.barriers > -Inf) # bathym_poly
#SpatialPolygonsDataFrame 
spdf.no.bars <- as(spatvect_no.barriers, "Spatial") # bathym_sp_df
# for the mesh I need b2 without NA
spdf.no.bars <- spTransform(spdf.no.bars, crs_km)

spdf.no.bars_ <- geometry(spdf.no.bars)
n.spdf.no.bars <- length(spdf.no.bars_@polygons[[1]]@Polygons)
idx.spdf.no.bars <- seq(1:n.spdf.no.bars)
no.bars_list = lapply(idx.spdf.no.bars, function(n) Polygon(spdf.no.bars_@polygons[[1]]@Polygons[[n]]@coords, hole = F)) 
set.seed(880)
sp.no.bars <- SpatialPolygons(list(Polygons(no.bars_list, ID = runif(1)))) 
#####

############################## repeat Elias with my tbm
perimeter <- cbind(c(-945, -920, -880, -880, -940, -965, -945), 
                   c(2880, 2856, 2856, 2900, 2987, 2985, 2880))

sea_list.sf <- lapply(idx.spb1, function(n) st_polygon(list(sp.b1_@polygons[[1]]@Polygons[[n]]@coords))) 

#sea_list.sf[[length(sea_list.sf)+1]] <- st_polygon(list(perimeter))
sea_list.sf[[length(sea_list.sf)]]; length(sea_list.sf)

barriers.sf <- st_sfc(st_multipolygon(sea_list.sf))

bathym_ <- raster("dng.data/RSPbathym100m.tif")
crs_longlat <- CRS("+proj=longlat +datum=WGS84")
crs_km <- CRS("+proj=utm +zone=39 ellps=WGS84 +units=km")
bathym_longlat <- projectRaster(bathym_, crs = crs_longlat)
bathym_km <- projectRaster(bathym_, crs = crs_km)

# I already have bathym_ (RasterLayer) and bathym_longlat (raster in lon/lat)
bathym <- terra::rast(bathym_longlat)

# 1. Make polygons from all non-NA cells
bathym_poly <- terra::as.polygons(bathym > -Inf)   # SpatVector

# 2. Convert SpatVector -> sf
bathym_sf <- sf::st_as_sf(bathym_poly)

# 3. (Optional) Union/dissolve to one polygon if you want a single boundary
bathym_domain <- sf::st_union(bathym_sf)

# 4. Ensure geometry type is polygon and CRS is set
bathym_domain <- sf::st_make_valid(bathym_domain)
sf::st_crs(bathym_domain) <- sf::st_crs(bathym_sf)  # just to be explicit

# Now bathym_domain is like the "domain" object in the tutorial
domain.sf <- bathym_domain
# If you need the mesh in kilometres (like your crs_km), you can reproject:
domain.sf <- sf::st_transform(bathym_domain, crs = crs_km)
#quick check
ggplot() + geom_sf(data = domain.sf)

plot(bathym_km)
str(terra::rast(bathym_km))
str(bathym_poly)

bound.outer <- diff(range(cords_Dng.xy[,1][-c(5, 19)]))/3
bound.outer2 <- diff(range(cords_Dng.xy[,1][-c(5, 19)]))
max.edge.length <- 1 #1
mesh.sf <- fm_mesh_2d(
  loc.domain = domain.sf,
  max.edge = c(1,5)*max.edge.length,
  offset = c(max.edge.length, bound.outer2),
  cutoff   = 0.05
)

#mesh.sf$crs <- crs_km
mesh.dng <- mesh.sf 

# BARRIER TRIANGLES
tl <- length(mesh.dng$graph$tv[,1])
# - the number of triangles in the mesh.pp
posTri <- matrix(0, tl, 2)

for (t in 1:tl){
  temp = mesh.dng$loc[mesh.dng$graph$tv[t, ], ]
  posTri[t,] = colMeans(temp)[c(1,2)] 
}

posTri <- SpatialPoints(posTri)

sea.centers <- over(sp.no.bars, SpatialPoints(posTri), returnList=T)
# - checking which mesh.dng triangles are inside the normal area
sea.centers <- unlist(sea.centers) 
#poly.seas <- inla.barrier.polygon(mesh.dng, barrier.triangles = sea.centers)

# - the number of triangles in the mesh.pp
posTri_ <- matrix(0, tl, 2)

for (t in 1:tl){
  temp = mesh.dng$loc[mesh.dng$graph$tv[t, ], ]
  posTri_[t,] = colMeans(temp)[c(1,2)] 
}

id.tri <- intersect(1:tl, sea.centers) #all triangles in normal area
coord.sea.center <- posTri_[id.tri,]
loc.sea.center.sp <- SpatialPoints(coord.sea.center, proj4string = crs_km)

xlim_ <- c(-943, -941)
ylim_ <- c(2879, 2881)

#coord sea centers I need to move from normal to bars, these I have to move for bar2
csc <- coord.sea.center[which(coord.sea.center[,1] < -941 & coord.sea.center[,1] > -943),]
csc <- csc[which(csc[,2] < 2881 & csc[,2] > 2879),]

# I don't need to be super precise with the coordinates 
# as long as I am getting the triangles of normal area I want ot get rid off
# I also need to find these islands in the middle, 
# but let's see if they are causing problems or not doing the model

id.csc2.list <- list()
bar2.new.list <- list()
bar2.new.id.list <- list()

id.csc <- match(csc[,1], posTri_[,1]) #if I had more than 26 i would have to filter by [,2] too
# id of triangles I need to move
bar2.new <- over(sp.b2, SpatialPoints(posTri), returnList=T)
intersect(bar2.new$'0.0930902801919729', id.csc) #put bar2.new$'0.0930902801919729' the number you get after bar2.new$...
bar2.new$'0.0930902801919729' <- c(bar2.new$'0.0930902801919729', id.csc)
bar2.new.id <- bar2.new$'0.0930902801919729'
bar2.new <- unlist(bar2.new)

#agregar [[1]]
id.csc2.list[[1]] <- id.csc
bar2.new.list[[1]] <- bar2.new
bar2.new.id.list[[1]] <- bar2.new.id





barrier.triangles.list <-  readRDS("lists/barrier.triangles.list.rds")










#check it works
coord.bar2.new <- posTri_[bar2.new.id,]
loc.bar2.new.sp <- SpatialPoints(coord.bar2.new, proj4string = crs_km)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.bar2.new.sp), col = "orange") +
  xlim(xlim_) +
  ylim(ylim_)

xlim_ <- c(-933, -931)
ylim_ <- c(2888.5, 2890)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)

#coord sea centers I need to move from normal to bars, these I have to move for bar1
csc <- coord.sea.center[which(coord.sea.center[,1] < xlim_[2] & coord.sea.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[1], posTri_[,1]) #csc[1] only cuz there's one tri, otherwise csc[,1]
bar1.new <- over(sp.b1, SpatialPoints(posTri), returnList=T)
intersect(bar1.new$'0.155050833243877', id.csc)
bar1.new$'0.155050833243877' <- c(bar1.new$'0.155050833243877', id.csc)
bar1.new.id <- bar1.new$'0.155050833243877'

id.csc1.list <- list()
bar1.new.list <- list()
bar1.new.id.list <- list()
#agregar [[1]]
id.csc1.list[[1]] <- id.csc
bar1.new.list[[1]] <- bar1.new
bar1.new.id.list[[1]] <- bar1.new.id

bar1.new <- unlist(bar1.new)
#check it works
coord.bar1.new <- posTri_[bar1.new.id,]
loc.bar1.new.sp <- SpatialPoints(coord.bar1.new, proj4string = crs_km)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.bar1.new.sp), col = "orange") +
  xlim(xlim_) +
  ylim(ylim_)

xlim_ <- c(-975, -962)
ylim_ <- c(2950, 2962)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)

#coord sea centers I need to move from normal to bars, these I have to move for bar1
csc <- coord.sea.center[which(coord.sea.center[,1] < xlim_[2] & coord.sea.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar2.new <- over(sp.b2, SpatialPoints(posTri), returnList=T)
intersect(bar2.new$'0.0930902801919729', id.csc)
bar2.new$'0.0930902801919729' <- c(bar2.new$'0.0930902801919729', id.csc)
bar2.new.id <- bar2.new$'0.0930902801919729'
bar2.new <- unlist(bar2.new)

id.csc2.list[[2]] <- id.csc
bar2.new.list[[2]] <- bar2.new
bar2.new.id.list[[2]] <- bar2.new.id

#check it works
coord.bar2.new <- posTri_[bar2.new.id,]
loc.bar2.new.sp <- SpatialPoints(coord.bar2.new, proj4string = crs_km)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.bar2.new.sp), col = "orange") +
  xlim(xlim_) +
  ylim(ylim_)

xlim_ <- c(-964.6, -963.8)
ylim_ <- c(2919, 2920.1)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)

#coord sea centers I need to move from normal to bars, these I have to move for bar1
csc <- coord.sea.center[which(coord.sea.center[,1] < xlim_[2] & coord.sea.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar1.new <- over(sp.b1, SpatialPoints(posTri), returnList=T)
intersect(bar1.new$'0.155050833243877', id.csc)
bar1.new$'0.155050833243877' <- c(bar1.new$'0.155050833243877', id.csc)
bar1.new.id <- bar1.new$'0.155050833243877'

id.csc1.list[[2]] <- id.csc
bar1.new.list[[2]] <- bar1.new
bar1.new.id.list[[2]] <- bar1.new.id

bar1.new <- unlist(bar1.new)
#check it works
coord.bar1.new <- posTri_[bar1.new.id,]
loc.bar1.new.sp <- SpatialPoints(coord.bar1.new, proj4string = crs_km)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.bar1.new.sp), col = "orange") +
  xlim(xlim_) +
  ylim(ylim_)

#######
#######
xlim_ <- c(-962.6, -962)
ylim_ <- c(c(2921, 2921.6))
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)

csc <- coord.sea.center[which(coord.sea.center[,1] < xlim_[2] & coord.sea.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar1.new <- over(sp.b1, SpatialPoints(posTri), returnList=T)

intersect(bar1.new$'0.155050833243877', id.csc)
bar1.new$'0.155050833243877' <- c(bar1.new$'0.155050833243877', id.csc)
bar1.new.id <- bar1.new$'0.155050833243877'

id.csc1.list[[3]] <- id.csc
bar1.new.list[[3]] <- bar1.new
bar1.new.id.list[[3]] <- bar1.new.id

bar1.new <- unlist(bar1.new)
#check it works
coord.bar1.new <- posTri_[bar1.new.id,]
loc.bar1.new.sp <- SpatialPoints(coord.bar1.new, proj4string = crs_km)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.bar1.new.sp), col = "orange") +
  xlim(xlim_) +
  ylim(ylim_)

#######
#######
xlim_ <- c(-957, -956.2)
ylim_ <- c(2925, 2927)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)

csc <- coord.sea.center[which(coord.sea.center[,1] < xlim_[2] & coord.sea.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar1.new <- over(sp.b1, SpatialPoints(posTri), returnList=T)

intersect(bar1.new$'0.155050833243877', id.csc)
bar1.new$'0.155050833243877' <- c(bar1.new$'0.155050833243877', id.csc)
bar1.new.id <- bar1.new$'0.155050833243877'

id.csc1.list[[4]] <- id.csc
bar1.new.list[[4]] <- bar1.new
bar1.new.id.list[[4]] <- bar1.new.id

bar1.new <- unlist(bar1.new)
#check it works
coord.bar1.new <- posTri_[bar1.new.id,]
loc.bar1.new.sp <- SpatialPoints(coord.bar1.new, proj4string = crs_km)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.bar1.new.sp), col = "orange") +
  xlim(xlim_) +
  ylim(ylim_)

#######
#######
xlim_ <- c(-959.75, -959.3)
ylim_ <- c(2933.8, 2934.25)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)

csc <- coord.sea.center[which(coord.sea.center[,1] < xlim_[2] & coord.sea.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar1.new <- over(sp.b1, SpatialPoints(posTri), returnList=T)

intersect(bar1.new$'0.155050833243877', id.csc)
bar1.new$'0.155050833243877' <- c(bar1.new$'0.155050833243877', id.csc)
bar1.new.id <- bar1.new$'0.155050833243877'

id.csc1.list[[5]] <- id.csc
bar1.new.list[[5]] <- bar1.new
bar1.new.id.list[[5]] <- bar1.new.id

bar1.new <- unlist(bar1.new)
#check it works
coord.bar1.new <- posTri_[bar1.new.id,]
loc.bar1.new.sp <- SpatialPoints(coord.bar1.new, proj4string = crs_km)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.bar1.new.sp), col = "orange") +
  xlim(xlim_) +
  ylim(ylim_)


#######
#######
xlim_ <- c(-960.1, -959.5)
ylim_ <- c(2932.4, 2933.05)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)

csc <- coord.sea.center[which(coord.sea.center[,1] < xlim_[2] & coord.sea.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar1.new <- over(sp.b1, SpatialPoints(posTri), returnList=T)

intersect(bar1.new$'0.155050833243877', id.csc)
bar1.new$'0.155050833243877' <- c(bar1.new$'0.155050833243877', id.csc)
bar1.new.id <- bar1.new$'0.155050833243877'

id.csc1.list[[6]] <- id.csc
bar1.new.list[[6]] <- bar1.new
bar1.new.id.list[[6]] <- bar1.new.id

bar1.new <- unlist(bar1.new)
#check it works
coord.bar1.new <- posTri_[bar1.new.id,]
loc.bar1.new.sp <- SpatialPoints(coord.bar1.new, proj4string = crs_km)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.bar1.new.sp), col = "orange") +
  xlim(xlim_) +
  ylim(ylim_)

#######
#######
xlim_ <- c(-961.5, -959.2)
ylim_ <- c(2926.6, 2930.8)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)

#coord sea centers I need to move from normal to bars, these I have to move for bar1
csc <- coord.sea.center[which(coord.sea.center[,1] < xlim_[2] & coord.sea.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar2.new <- over(sp.b2, SpatialPoints(posTri), returnList=T)
intersect(bar2.new$'0.0930902801919729', id.csc)
bar2.new$'0.0930902801919729' <- c(bar2.new$'0.0930902801919729', id.csc)
bar2.new.id <- bar2.new$'0.0930902801919729'
bar2.new <- unlist(bar2.new)

id.csc2.list[[3]] <- id.csc
bar2.new.list[[3]] <- bar2.new
bar2.new.id.list[[3]] <- bar2.new.id

#check it works
coord.bar2.new <- posTri_[bar2.new.id,]
loc.bar2.new.sp <- SpatialPoints(coord.bar2.new, proj4string = crs_km)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.bar2.new.sp), col = "orange") +
  xlim(xlim_) +
  ylim(ylim_)

#######
#######
xlim_ <- c(-942.485, -941)
ylim_ <- c(2929.95, 2932)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)
#I need to divided in 2
#first half
xlim_ <- c(-942.485, -941)
ylim_ <- c(2930.45, 2932)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)
csc <- coord.sea.center[which(coord.sea.center[,1] < xlim_[2] & coord.sea.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar1.new <- over(sp.b1, SpatialPoints(posTri), returnList=T)

intersect(bar1.new$'0.155050833243877', id.csc)
bar1.new$'0.155050833243877' <- c(bar1.new$'0.155050833243877', id.csc)
bar1.new.id <- bar1.new$'0.155050833243877'

id.csc1.list[[7]] <- id.csc
bar1.new.list[[7]] <- bar1.new
bar1.new.id.list[[7]] <- bar1.new.id

bar1.new <- unlist(bar1.new)
#check it works
coord.bar1.new <- posTri_[bar1.new.id,]
loc.bar1.new.sp <- SpatialPoints(coord.bar1.new, proj4string = crs_km)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.bar1.new.sp), col = "orange") +
  xlim(xlim_) +
  ylim(ylim_)

#second half
xlim_ <- c(-942.2, -941)
ylim_ <- c(2929.93, 2930.365)

gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)
csc <- coord.sea.center[which(coord.sea.center[,1] < xlim_[2] & coord.sea.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar1.new <- over(sp.b1, SpatialPoints(posTri), returnList=T)

intersect(bar1.new$'0.155050833243877', id.csc)
bar1.new$'0.155050833243877' <- c(bar1.new$'0.155050833243877', id.csc)
bar1.new.id <- bar1.new$'0.155050833243877'

id.csc1.list[[8]] <- id.csc
bar1.new.list[[8]] <- bar1.new
bar1.new.id.list[[8]] <- bar1.new.id

bar1.new <- unlist(bar1.new)
#check it works
coord.bar1.new <- posTri_[bar1.new.id,]
loc.bar1.new.sp <- SpatialPoints(coord.bar1.new, proj4string = crs_km)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.bar1.new.sp), col = "orange") +
  xlim(xlim_) +
  ylim(ylim_)

#######
#######
xlim_ <- c(-941.6, -940.5)
ylim_ <- c(2946, 2947.6)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)
csc <- coord.sea.center[which(coord.sea.center[,1] < xlim_[2] & coord.sea.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar1.new <- over(sp.b1, SpatialPoints(posTri), returnList=T)

intersect(bar1.new$'0.155050833243877', id.csc)
bar1.new$'0.155050833243877' <- c(bar1.new$'0.155050833243877', id.csc)
bar1.new.id <- bar1.new$'0.155050833243877'

id.csc1.list[[9]] <- id.csc
bar1.new.list[[9]] <- bar1.new
bar1.new.id.list[[9]] <- bar1.new.id

bar1.new <- unlist(bar1.new)
#check it works
coord.bar1.new <- posTri_[bar1.new.id,]
loc.bar1.new.sp <- SpatialPoints(coord.bar1.new, proj4string = crs_km)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.bar1.new.sp), col = "orange") +
  xlim(xlim_) +
  ylim(ylim_) #ylim(c(2946, 2948))


###########################################################################################################
####### do the model
#######

#bar 1 total
bar1.new <- over(sp.b1, SpatialPoints(posTri), returnList=T)
id.csc1 <- unlist(id.csc1.list)
intersect(bar1.new$'0.155050833243877', id.csc1)
bar1.new$'0.155050833243877' <- c(bar1.new$'0.155050833243877', id.csc1)
bar1.new.id <- bar1.new$'0.155050833243877'
bar1.new <- unlist(bar1.new)

#bar 2 total
bar2.new <- over(sp.b2, SpatialPoints(posTri), returnList=T)
id.csc2 <- unlist(id.csc2.list)
intersect(bar2.new$'0.0930902801919729', id.csc2)
bar2.new$'0.0930902801919729' <- c(bar2.new$'0.0930902801919729', id.csc2)
bar2.new.id <- bar2.new$'0.0930902801919729'
bar2.new <- unlist(bar2.new)

#######
xlim_ <- c(-964.5, -963.845)
ylim_ <- c(2919.5, 2920.3)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)

csc <- coord.sea.center[which(coord.sea.center[,1] < xlim_[2] & coord.sea.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar1.new <- over(sp.b1, SpatialPoints(posTri), returnList=T)

intersect(bar1.new$'0.155050833243877', id.csc)
bar1.new$'0.155050833243877' <- c(bar1.new$'0.155050833243877', id.csc)
bar1.new.id <- bar1.new$'0.155050833243877'

id.csc1.list[[10]] <- id.csc
bar1.new.list[[10]] <- bar1.new
bar1.new.id.list[[10]] <- bar1.new.id

bar1.new <- unlist(bar1.new)
#check it works
coord.bar1.new <- posTri_[bar1.new.id,]
loc.bar1.new.sp <- SpatialPoints(coord.bar1.new, proj4string = crs_km)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.bar1.new.sp), col = "orange") +
  xlim(xlim_) +
  ylim(ylim_) 

#######
#######
xlim_ <- c(-957, -956.15)
ylim_ <- c(2925, 2927)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)

csc <- coord.sea.center[which(coord.sea.center[,1] < xlim_[2] & coord.sea.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar1.new <- over(sp.b1, SpatialPoints(posTri), returnList=T)

intersect(bar1.new$'0.155050833243877', id.csc)
bar1.new$'0.155050833243877' <- c(bar1.new$'0.155050833243877', id.csc)
bar1.new.id <- bar1.new$'0.155050833243877'

id.csc1.list[[11]] <- id.csc
bar1.new.list[[11]] <- bar1.new
bar1.new.id.list[[11]] <- bar1.new.id

bar1.new <- unlist(bar1.new)
#check it works
coord.bar1.new <- posTri_[bar1.new.id,]
loc.bar1.new.sp <- SpatialPoints(coord.bar1.new, proj4string = crs_km)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.bar1.new.sp), col = "orange") +
  xlim(xlim_) +
  ylim(ylim_) 

#######
#######
par(mfrow=c(2,2))
xlim_ <- c(-942.8, -941)
ylim_ <- c(2929.8, 2932)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)

#I need to divided in 2
#first half
xlim_ <- c(-942.8, -941)
ylim_ <- c(2930.4, 2932)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)
csc <- coord.sea.center[which(coord.sea.center[,1] < xlim_[2] & coord.sea.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar1.new <- over(sp.b1, SpatialPoints(posTri), returnList=T)

intersect(bar1.new$'0.155050833243877', id.csc)
bar1.new$'0.155050833243877' <- c(bar1.new$'0.155050833243877', id.csc)
bar1.new.id <- bar1.new$'0.155050833243877'

id.csc1.list[[12]] <- id.csc
bar1.new.list[[12]] <- bar1.new
bar1.new.id.list[[12]] <- bar1.new.id

bar1.new <- unlist(bar1.new)
#check it works
coord.bar1.new <- posTri_[bar1.new.id,]
loc.bar1.new.sp <- SpatialPoints(coord.bar1.new, proj4string = crs_km)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.bar1.new.sp), col = "orange") +
  xlim(xlim_) +
  ylim(ylim_)
#second half
xlim_ <- c(-942.2, -941)
ylim_ <- c(2929.85, 2930.4)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)
csc <- coord.sea.center[which(coord.sea.center[,1] < xlim_[2] & coord.sea.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar1.new <- over(sp.b1, SpatialPoints(posTri), returnList=T)

intersect(bar1.new$'0.155050833243877', id.csc)
bar1.new$'0.155050833243877' <- c(bar1.new$'0.155050833243877', id.csc)
bar1.new.id <- bar1.new$'0.155050833243877'

id.csc1.list[[13]] <- id.csc
bar1.new.list[[13]] <- bar1.new
bar1.new.id.list[[13]] <- bar1.new.id

bar1.new <- unlist(bar1.new)
#check it works
coord.bar1.new <- posTri_[bar1.new.id,]
loc.bar1.new.sp <- SpatialPoints(coord.bar1.new, proj4string = crs_km)
gg_mesh.bars +
  geom_sf(data = st_as_sf(loc.bar1.new.sp), col = "orange") +
  xlim(xlim_) +
  ylim(ylim_)


###########################################################################################################
####### do the model again

#bar 1 total
bar1.new <- over(sp.b1, SpatialPoints(posTri), returnList=T)
id.csc1 <- unlist(id.csc1.list)
intersect(bar1.new$'0.155050833243877', id.csc1)
bar1.new$'0.155050833243877' <- c(bar1.new$'0.155050833243877', id.csc1)
bar1.new.id <- bar1.new$'0.155050833243877'
bar1.new <- unlist(bar1.new)

#bar 2 total
bar2.new <- over(sp.b2, SpatialPoints(posTri), returnList=T)
id.csc2 <- unlist(id.csc2.list)
intersect(bar2.new$'0.0930902801919729', id.csc2)
bar2.new$'0.0930902801919729' <- c(bar2.new$'0.0930902801919729', id.csc2)
bar2.new.id <- bar2.new$'0.0930902801919729'
bar2.new <- unlist(bar2.new)

##add white
pl.sel2 <- SpatialPolygons(list(Polygons(list(Polygon(
  cbind(c(-990, -945, -880, -880, -880, -940, -990, -990), 
        c(2880, 2840, 2840, 2880, 2900, 2987, 2987, 2880)),
  FALSE)), '0')), proj4string = crs_km)
plot(pl.sel2)
poly.water.book2 <- gDifference(pl.sel2, sp4perimeter)

plot(poly.water.book2, col = alpha("skyblue", 0.5))


###########################################################################################################
#plots for leaflet########
###########################################################################################################

#poly.bar1.new@proj4string <- crs_km #not necessary
###########################################################################################################
#add a third barrier
###########################################################################################################
#run again to make sure i'm using the riht barnew
#bar 1 total
bar1.new <- over(sp.b1, SpatialPoints(posTri), returnList=T)
id.csc1 <- unlist(id.csc1.list)
bar1.new$'0.155050833243877' <- c(bar1.new$'0.155050833243877', id.csc1)
#this '..' is not the same for all
bar1.new.id <- c(bar1.new$'0.155050833243877', bar1.new$'1', bar1.new$'0.155050833243877')
bar1.new <- unlist(bar1.new)

#bar 2 total
bar2.new <- over(sp.b2, SpatialPoints(posTri), returnList=T)
id.csc2 <- unlist(id.csc2.list)
bar2.new$'0.0930902801919729' <- c(bar2.new$'0.0930902801919729', id.csc2)
#this '..' is not the same for all
bar2.new.id <- c(bar2.new$'0.0930902801919729', bar2.new$'0.0930902801919729')
bar2.new <- unlist(bar2.new)

#in principle the third barrier will be between -25 and -50 just to filter according bathymetry, 
#however I will filter later using the holes, etc
raster_no.b3 <- raster_no.b2
raster_no.b3[raster_no.b3 < -25] <- NA
# opposite
raster_b3 <- raster_no.b2
raster_b3[raster_b3 >= -25] <- NA
# plot
plot(raster_no.b3); plot(raster_b3)

# Spatial polygons for barrier 3, between -25 and -50, poly3
spatr.b3 <- terra::rast(raster_b3)
spatv.b3 <- terra::as.polygons(spatr.b3 > -Inf) # bathym_poly
spdf.b3_ <- as(spatv.b3, "Spatial") 
spdf.b3 <- spTransform(spdf.b3_, crs_km)

sp.b3_ <- geometry(spdf.b3)
n.spb3 <- length(sp.b3_@polygons[[1]]@Polygons)
idx.spb3 <- seq(1:n.spb3)
sea_list3 = lapply(idx.spb3, function(n) Polygon(sp.b3_@polygons[[1]]@Polygons[[n]]@coords, hole = F)) 
set.seed(947)
sp.b3 <- SpatialPolygons(list(Polygons(sea_list3, ID = runif(1)))) #poly2

sp.bars3 <- SpatialPolygons(c(sp.b1@polygons, sp.b2@polygons, sp.b3@polygons)) #poly.original

bars.centers3 <- over(sp.bars3, SpatialPoints(posTri), returnList=T)
# - checking which mesh.dng triangles are inside the barrier area
bars.centers3 <- unlist(bars.centers3) #bar.original
poly.bars3 <- inla.barrier.polygon(mesh.dng, barrier.triangles = bars.centers3)

# BARRIER 3
bar3 <- over(sp.b3, SpatialPoints(posTri), returnList=T)
bar3.id <- bar3
bar3.id <- bar3.id$'0.872436952777207'

#i need to use bar1.new so take out the new from bar3 in case they intersect
intersect(bar2.new.id, bar1.new.id)
intersect(bar1.new.id, bar3.id)
intersect(bar2.new.id, bar3.id)
#take out the triangles that are in both barnew and bar3 because bars cannot intersect
sum(setdiff(bar3$'0.872436952777207', bar2.new.id)) + sum(intersect(bar2.new.id, bar3.id)) == sum(bar3$'0.872436952777207')
bar3$'0.872436952777207' <- setdiff(bar3$'0.872436952777207', bar2.new.id)
#bar3 again without the tri in bar2.new
bar3.id <- bar3$'0.872436952777207'
bar3 <- unlist(bar3)
poly.bar3 <- inla.barrier.polygon(mesh.dng, barrier.triangles = bar3)

#color green the normal triangles again
# SpatRaster
spatr_no.barriers <- terra::rast(raster_no.b3)
# SpatVector
spatvect_no.barriers <- terra::as.polygons(spatr_no.barriers > -Inf) # bathym_poly
#SpatialPolygonsDataFrame 
spdf.no.bars <- as(spatvect_no.barriers, "Spatial") # bathym_sp_df
# for the mesh I need b2 without NA
spdf.no.bars <- spTransform(spdf.no.bars, crs_km)

spdf.no.bars_ <- geometry(spdf.no.bars)
n.spdf.no.bars <- length(spdf.no.bars_@polygons[[1]]@Polygons)
idx.spdf.no.bars <- seq(1:n.spdf.no.bars)
no.bars_list = lapply(idx.spdf.no.bars, function(n) Polygon(spdf.no.bars_@polygons[[1]]@Polygons[[n]]@coords, hole = F)) 
set.seed(880)
sp.no.bars <- SpatialPolygons(list(Polygons(no.bars_list, ID = runif(1)))) 
#####
sea.centers <- over(sp.no.bars, SpatialPoints(posTri), returnList=T)
# - checking which mesh.dng triangles are inside the normal area
sea.centers <- unlist(sea.centers) 
#poly.seas <- inla.barrier.polygon(mesh.dng, barrier.triangles = sea.centers)

id.tri <- intersect(1:tl, sea.centers) #all triangles in normal area
#+ the new ones from barnew
id.tri3 <- setdiff(id.tri, bar1.new.id)
id.tri3 <- setdiff(id.tri3, bar2.new.id)
#normal triangle ids, 3 means it includes bar3
coord.sea.center3 <- posTri_[id.tri3,]
loc.sea.center.sp3 <- SpatialPoints(coord.sea.center3, proj4string = crs_km)

#to plot the barriers
# BARRIER 1
poly.bar1.new <- inla.barrier.polygon(mesh.dng, barrier.triangles = bar1.new)
# BARRIER 2
poly.bar2.new <- inla.barrier.polygon(mesh.dng, barrier.triangles = bar2.new)


##gg_mesh with new bar and bar3
poly.bar1_sf.new <- st_as_sf(poly.bar1.new)
poly.bar2_sf.new <- st_as_sf(poly.bar2.new)
poly.bar3_sf <- st_as_sf(poly.bar3)

st_crs(poly.bar1_sf.new) <- crs_km
st_crs(poly.bar2_sf.new) <- crs_km
st_crs(poly.bar3_sf) <- crs_km

# covering barrier 1 + partially covering bar 2
gg_mesh.bars3 <- 
  gg_mesh + 
  geom_sf(data = poly.bar1_sf.new, fill = "wheat") +
  geom_sf(data = poly.bar2_sf.new,
          col='dodgerblue4', fill = "blue", alpha=0.2) +
  geom_sf(data = poly.bar3_sf,
          col='turquoise4', fill = "turquoise1", alpha=0.2)


############################################################################################################
#merge barriers get rid of weird triangles
#use common sense to merge some areas
#identify bar2 centers so I can merge bar3 with bar2
coord.bar2.center <- posTri_[bar2.new.id,]
loc.bar2.center.sp <- SpatialPoints(coord.bar2.center, proj4string = crs_km)
#identify bar3 centers so I can merge bar3 with bar2
coord.bar3.center <- posTri_[bar3.id,]
loc.bar3.center.sp <- SpatialPoints(coord.bar3.center, proj4string = crs_km)

gg_mesh.bars3 +
  geom_sf(data = st_as_sf(loc.bar2.center.sp), col = "blue") +
  xlim(c(-950, -910)) +
  ylim(c(2860,2895))

gg_mesh.bars3 +
  geom_sf(data = st_as_sf(loc.bar3.center.sp), col = "turquoise") +
  xlim(c(-950, -910)) +
  ylim(c(2860,2895))

gg_mesh.bars3 +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(c(-960,-900)) +
  ylim(c(2860,2960))

#merge barriers
par(mfrow=c(2,3))

xlim_ <- c(-936, -924)
ylim_ <- c(2863, 2880)
gg_mesh.bars3 +
  geom_sf(data = st_as_sf(loc.bar2.center.sp), col = "blue") +
  xlim(xlim_) +
  ylim(ylim_)

#normal area and bar3 should now be bar2
#normal area first
csc <- coord.sea.center3[which(coord.sea.center3[,1] < xlim_[2] & coord.sea.center3[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar2.new <- over(sp.b2, SpatialPoints(posTri), returnList=T)
bar2.new$'0.0930902801919729' <- c(bar2.new$'0.0930902801919729', id.csc)
bar2.new.id <- bar2.new$'0.0930902801919729'

id.csc2.list3 <- list()
bar2.new.list3 <- list()
bar2.new.id.list3 <- list()

id.csc2.list3[[1]] <- id.csc
bar2.new.list3[[1]] <- bar2.new
bar2.new.id.list3[[1]] <- bar2.new.id

coord.bar2.new <- posTri_[bar2.new.id,]
loc.bar2.new.sp <- SpatialPoints(coord.bar2.new, proj4string = crs_km)
gg_mesh.bars3 +
  geom_sf(data = st_as_sf(loc.bar2.new.sp), col = "blue") +
  xlim(xlim_) +
  ylim(ylim_)

#bar3 to bar2
csc <- coord.bar3.center[which(coord.bar3.center[,1] < xlim_[2] & coord.bar3.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar2.new <- over(sp.b2, SpatialPoints(posTri), returnList=T)
bar2.new$'0.0930902801919729' <- c(bar2.new$'0.0930902801919729', id.csc)
bar2.new.id <- bar2.new$'0.0930902801919729'
bar2.new <- unlist(bar2.new)

id.csc2.list3[[2]] <- id.csc
bar2.new.list3[[2]] <- bar2.new
bar2.new.id.list3[[2]] <- bar2.new.id

coord.bar2.new <- posTri_[bar2.new.id,]
loc.bar2.new.sp <- SpatialPoints(coord.bar2.new, proj4string = crs_km)
gg_mesh.bars3 +
  geom_sf(data = st_as_sf(loc.bar2.new.sp), col = "blue") +
  xlim(xlim_) +
  ylim(ylim_)


########## [[3]] y [[4]]
xlim_ <- c(-923, -914)
ylim_ <- c(2864, 2872)
gg_mesh.bars3 +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  xlim(xlim_) +
  ylim(ylim_)
#normal area first
csc <- coord.sea.center3[which(coord.sea.center3[,1] < xlim_[2] & coord.sea.center3[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar2.new <- over(sp.b2, SpatialPoints(posTri), returnList=T)
bar2.new$'0.0930902801919729' <- c(bar2.new$'0.0930902801919729', id.csc)
bar2.new.id <- bar2.new$'0.0930902801919729'

id.csc2.list3[[3]] <- id.csc
bar2.new.list3[[3]] <- bar2.new
bar2.new.id.list3[[3]] <- bar2.new.id

coord.bar2.new <- posTri_[bar2.new.id,]
loc.bar2.new.sp <- SpatialPoints(coord.bar2.new, proj4string = crs_km)
gg_mesh.bars3 +
  geom_sf(data = st_as_sf(loc.bar2.new.sp), col = "blue") +
  xlim(xlim_) +
  ylim(ylim_)

#bar3 to bar2
csc <- coord.bar3.center[which(coord.bar3.center[,1] < xlim_[2] & coord.bar3.center[,1] > xlim_[1]),]
csc <- csc[which(csc[,2] < ylim_[2] & csc[,2] > ylim_[1]),]

id.csc <- match(csc[,1], posTri_[,1]) 
bar2.new <- over(sp.b2, SpatialPoints(posTri), returnList=T)
bar2.new$'0.0930902801919729' <- c(bar2.new$'0.0930902801919729', id.csc)
bar2.new.id <- bar2.new$'0.0930902801919729'
bar2.new <- unlist(bar2.new)

id.csc2.list3[[4]] <- id.csc
bar2.new.list3[[4]] <- bar2.new
bar2.new.id.list3[[4]] <- bar2.new.id

coord.bar2.new <- posTri_[bar2.new.id,]
loc.bar2.new.sp <- SpatialPoints(coord.bar2.new, proj4string = crs_km)
gg_mesh.bars3 +
  geom_sf(data = st_as_sf(loc.bar2.new.sp), col = "blue") +
  xlim(xlim_) +
  ylim(ylim_)

####################
#done up
xlim_ <- c(-960, -900)
ylim_ <- c(2840, 2880)
gg_mesh.bars3 +
  geom_sf(data = st_as_sf(loc.bar3.center.sp), col = "turquoise") +
  xlim(xlim_) +
  ylim(ylim_)

########
xlim_ <- c(-980, -900)
ylim_ <- c(2880, 2980)
gg_mesh.bars3 +
  geom_sf(data = st_as_sf(loc.bar3.center.sp), col = "turquoise") +
  xlim(xlim_) +
  ylim(ylim_)

################
gg_mesh.bars3 +
  geom_sf(data = st_as_sf(loc.sea.center.sp), col = "green") +
  ylim(ylim_)
gg_mesh.bars3 +
  geom_sf(data = st_as_sf(loc.bar2.center.sp), col = "blue") +
  ylim(ylim_)
gg_mesh.bars3 +
  geom_sf(data = st_as_sf(loc.bar3.center.sp), col = "turquoise") +
  xlim(xlim_) +
  ylim(ylim_)

###########################################################################################################
####### do the model again

#bar2 total
bar2.new <- over(sp.b2, SpatialPoints(posTri), returnList=T)
id.csc2 <- unlist(id.csc2.list3)
intersect(bar2.new$'0.0930902801919729', id.csc2)
bar2.new$'0.0930902801919729' <- c(bar2.new$'0.0930902801919729', id.csc2)
bar2.new.id <- bar2.new$'0.0930902801919729'
bar2.new <- unlist(bar2.new)

#new bar3 without bar2
bar3.new <- over(sp.b3, SpatialPoints(posTri), returnList=T)
bar3.id <- bar3.new
bar3.id <- bar3.id$'0.872436952777207'
intersect(bar3.id, bar2.new.id)
bar3.new.id <- bar3.id[!bar3.id %in% bar2.new.id] #same as:
bar3.new$'0.872436952777207' <- bar3.new$'0.872436952777207'[!bar3.id %in% bar2.new.id]
intersect(bar3.new.id, bar2.new.id)
bar3.new <- unlist(bar3.new)

#save(id.csc2.list3, file = "plots/dng/lists/id.csc2.list3.RData")
#save(id.csc1.list, file = "plots/dng/lists/id.csc1.list.RData")
#save(id.csc2.list, file = "plots/dng/lists/id.csc2.list.RData")
#save(id.csc3.list, file = "plots/dng/lists/id.csc3.list.RData")

