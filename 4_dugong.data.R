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
library(magick)
require(devtools)
library(stars)
library(fmesher)
library(viridis)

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

barrier.triangles.list <-  readRDS("lists/barrier.triangles.list.rds")
load("lists/mesh.dng.RData")
plot(mesh.dng)

head(barrier.triangles.list[[1]])
str(barrier.triangles.list[[4]])
unlist(barrier.triangles.list[[1]])

# work with your inla.mesh.2d object in the newer fmesher framework:
# option 1
# Convert inla.mesh to fm_mesh_2d
mesh_fm <- fm_as_mesh_2d(mesh.dng)
# Check the result
str(mesh_fm)

#option 2
# Extract key components
loc <- mesh.dng$loc[, 1:2]  # First 2 columns (x, y)
tv <- mesh.dng$graph$tv     # Triangle vertices
# Reconstruct
mesh_fm2 <- fm_mesh_2d(loc = loc, tv = tv)

ggplot() +
  inlabru::gg(mesh_fm) # + geom_sf(data=st_as_sf(coords.dng.obs), col='purple',size=1.7,alpha=0.5)
ggplot() +
  inlabru::gg(mesh_fm2) 

################################################################################
#old code
################################################################################

load("dng.data/w.bath50.dng.RData")
w <- w.bath50
n <- nrow(cords_Dng.xy)
mesh.dng$n; mesh_fm$n; mesh_fm2$n
nv_ <- mesh.dng$n
nv <- mesh_fm$n
xy <- cords_Dng.xy
xy.sp <- cords_Dng.sp

y.pp <- rep(0:1, c(nv, n))
#The exposure vector can be defined as:
e.pp <- c(w, rep(0, n)) 
length(y.pp); length(e.pp)
# The projection matrix is defined in two steps. For the integration points this is just a diagonal matrix because these locations are just the mesh vertices:
imat <- Diagonal(nv, rep(1, nv))
# For the observed points, another projection matrix is defined:
lmat <- inla.spde.make.A(mesh_fm, xy.sp)
# The entire projection matrix is:
A.pp <- rbind(imat, lmat)

# We set up the data stack as follows:
stk.pp <- inla.stack(
  data = list(y = y.pp, e = e.pp), 
  A = list(1, A.pp),
  effects = list(list(b0 = rep(1, nv + n)), list(i = 1:nv)),
  tag = 'pp')


A.pred <- inla.spde.make.A(mesh_fm, mesh_fm$loc[, 1:2])
#Stack for prediction at mesh nodes
stk.pred <- inla.stack(
  data = list(y = NA, e = 0),
  A = list(A.pred, 1),
  effects =list(list(i = 1:mesh.dng$n), list(b0 = rep(1, nrow(A.pred)))), #data = list(y = rep(NA, nrow(coop)), e = rep(0, nrow(coop))),
  tag = 'pred')

joint.stk <- inla.stack(stk.pp, stk.pred)
idx.pred <- inla.stack.index(joint.stk, 'pred')$data

fem <-  inla.barrier.fem.plus(mesh_fm, 
                              list(barrier.triangles.list[[1]], barrier.triangles.list[[2]], barrier.triangles.list[[3]]))
barrier.triangles <- list(barrier.triangles.list[[1]], barrier.triangles.list[[2]], barrier.triangles.list[[3]])

zbm.dng <- inla.barrier.pcmatern.plus(mesh =  mesh_fm, 
                                      fem = fem, 
                                      barrier.triangles = barrier.triangles, 
                                      prior.range = c(21,0.5), #21.0  0.5
                                      prior.sigma = c(1,0.1), #1.0 0.1
                                      range.fraction = c(1,1,1))

formula.zbm <- y ~ 0 + b0 + f(i, model =  zbm.dng)

res.zbm.dng <- inla(formula.zbm,
                        data = inla.stack.data(joint.stk),
                        family = 'poisson', 
                        control.predictor = list(A = inla.stack.A(joint.stk), link = 1), 
                        E = inla.stack.data(joint.stk)$e, 
                        inla.mode = "experimental")


################################################################################
#new code
################################################################################
triBarrier_1 <- as.integer(barrier.triangles.list[[1]])
triBarrier_2 <- as.integer(barrier.triangles.list[[2]])
triBarrier_3 <- as.integer(barrier.triangles.list[[3]])
triBarrier_123 <- list(triBarrier_1, triBarrier_2, triBarrier_3)

bfem_dng <- mesh2fem.barrier(mesh_fm, triBarrier_123)

load("dng.data/w.bath50.dng.RData")
w <- w.bath50
n <- nrow(cords_Dng.xy)
mesh.dng$n; mesh_fm$n; mesh_fm2$n
nv_ <- mesh.dng$n
nv <- mesh_fm$n
xy <- cords_Dng.xy
xy.sp <- cords_Dng.sp

y.pp <- rep(0:1, c(nv, n))
#The exposure vector can be defined as:
e.pp <- c(w, rep(0, n)) 
length(y.pp); length(e.pp)
# The projection matrix is defined in two steps. For the integration points this is just a diagonal matrix because these locations are just the mesh vertices:
imat <- Diagonal(nv, rep(1, nv))
# For the observed points, another projection matrix is defined:
lmat <- inla.spde.make.A(mesh_fm, xy.sp)
# The entire projection matrix is:
A.pp <- rbind(imat, lmat)

# We set up the data stack as follows:
stk.pp <- inla.stack(
  data = list(y = y.pp, e = e.pp), 
  A = list(1, A.pp),
  effects = list(list(b0 = rep(1, nv + n)), list(i = 1:nv)),
  tag = 'pp')


A.pred <- inla.spde.make.A(mesh_fm, mesh_fm$loc[, 1:2])
#Stack for prediction at mesh nodes
stk.pred <- inla.stack(
  data = list(y = NA, e = 0),
  A = list(A.pred, 1),
  effects =list(list(i = 1:mesh.dng$n), list(b0 = rep(1, nrow(A.pred)))), #data = list(y = rep(NA, nrow(coop)), e = rep(0, nrow(coop))),
  tag = 'pred')

joint.stk <- inla.stack(stk.pp, stk.pred)
idx.pred <- inla.stack.index(joint.stk, 'pred')$data

zbm.dng <- INLAspacetime::barrierModel.define(
  mesh = mesh_fm, 
  barrier.triangles = triBarrier_123,
  prior.range = c(21,0.5), 
  prior.sigma = c(1,0.1), 
  range.fraction = c(1,1,1))

formula.zbm <- y ~ 0 + b0 + f(i, model =  zbm.dng)

res.zbm.dng <- inla(formula.zbm,
                    data = inla.stack.data(joint.stk),
                    family = 'poisson', 
                    control.predictor = list(A = inla.stack.A(joint.stk), link = 1), 
                    E = inla.stack.data(joint.stk)$e, 
                    inla.mode = "experimental")


cat("fixed:\n"); print(res.zbm.dng$summary.fixed)
cat("hyper:\n");  print(res.zbm.dng$summary.hyperpar)

#cat("fixed:\n"); print(res.zbm.dng$summary.fixed)
#fixed:
 # mean       sd 0.025quant  0.5quant 0.975quant      mode       kld
#b0 -6.12847 1.351174  -8.026649 -6.312922  -1.797267 -6.403145 0.0113164
#> cat("hyper:\n");  print(res_nu1_eq$summary.hyperpar)
#hyper:
 # mean           sd 0.025quant   0.5quant   0.975quant       mode
#Precision for the Gaussian observations 630.2146529 5385.5540792  3.1592000 62.0311921 4.155393e+03  6.3865702
#Theta1 for s                              0.6620121    0.3966739 -0.1295105  0.6656127 1.432319e+00  0.6808301
#Theta2 for s                             -0.2637886    0.1494134 -0.5471755 -0.2673126 4.083972e-02 -0.2829842

zbm.dng <- INLAspacetime::barrierModel.define(
  mesh = mesh_fm, 
  barrier.triangles = triBarrier_123,
  prior.range = c(21,0.5), 
  prior.sigma = c(1,0.1), 
  range.fraction = c(1,1,1))

formula.zbm <- y ~ 0 + b0 + f(i, model =  zbm.dng)

res.zbm.dng <- inla(formula.zbm,
                    data = inla.stack.data(joint.stk),
                    family = 'poisson', 
                    control.predictor = list(A = inla.stack.A(joint.stk), link = 1), 
                    E = inla.stack.data(joint.stk)$e, 
                    inla.mode = "experimental")


cat("fixed:\n"); print(res.zbm.dng$summary.fixed)
cat("hyper:\n");  print(res.zbm.dng$summary.hyperpar)

#more range fractions
x <- matrix(c(0.01, 0.01, 0.01,
               0.01, 0.1, 0.2,
               0.01, 0.1, 0.8,
               0.01, 0.1, 1,
               0.01, 1, 1,
               1, 1, 1), ncol = 3, byrow = TRUE)

res.zbm.dng <- list()
for (k in 1:nrow(x)) {
  zbm.dng <- INLAspacetime::barrierModel.define(
    mesh = mesh_fm, 
    barrier.triangles = triBarrier_123,
    prior.range = c(21,0.5), 
    prior.sigma = c(1,0.1), 
    range.fraction = c(x[k,1],x[k,2],x[k,3]))
  
  formula.zbm <- y ~ 0 + b0 + f(i, model =  zbm.dng)
  
  res.zbm.dng[[k]] <- inla(formula.zbm,
                      data = inla.stack.data(joint.stk),
                      family = 'poisson', 
                      control.predictor = list(A = inla.stack.A(joint.stk), link = 1), 
                      E = inla.stack.data(joint.stk)$e, 
                      inla.mode = "experimental")
  }

#saveRDS(res.zbm.dng, "lists/res.zbm.dng.rds")
res.zbm.dng.cpo <- list()
for (k in 1:nrow(x)) {
  zbm.dng <- INLAspacetime::barrierModel.define(
    mesh = mesh_fm, 
    barrier.triangles = triBarrier_123,
    prior.range = c(21,0.5), 
    prior.sigma = c(1,0.1), 
    range.fraction = c(x[k,1],x[k,2],x[k,3]))
  
  formula.zbm <- y ~ 0 + b0 + f(i, model =  zbm.dng)
  
  res.zbm.dng.cpo[[k]] <- inla(formula.zbm,
                           data = inla.stack.data(joint.stk),
                           family = 'poisson', 
                           control.predictor = list(A = inla.stack.A(joint.stk), link = 1), 
                           E = inla.stack.data(joint.stk)$e, 
                           control.compute = list(cpo = TRUE),
                           inla.mode = "experimental")
}

#saveRDS(res.zbm.dng.cpo, "lists/res.zbm.dng.cpo.rds")
#to (only) analyze residuals, run:
res.zbm.dng.cpo <- readRDS("lists/res.zbm.dng.cpo.rds")
x <- matrix(c(0.01, 0.01, 0.01,
              0.01, 0.1, 0.2,
              0.01, 0.1, 0.8,
              0.01, 0.1, 1,
              0.01, 1, 1,
              1, 1, 1), ncol = 3, byrow = TRUE)

for (k in 1:nrow(x)) {
  cat(paste("range fractions", x[k,1],x[k,2],x[k,3], cat("fixed:\n"))); print(res.zbm.dng.cpo[[k]]$summary.fixed)
  cat(paste("range fractions", x[k,1],x[k,2],x[k,3], cat("hyper:\n")));  print(res.zbm.dng.cpo[[k]]$summary.hyperpar)
}







