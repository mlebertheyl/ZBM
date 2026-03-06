#SIMULATIONS
library(sp)
library(sf)
library(scales)
library(INLA)
library(INLAspacetime)
library(inlabru)
library(patchwork)
library(fmesher)
library(ggplot2)

install.packages("INLA",repos=c(getOption("repos"),INLA="https://inla.r-inla-download.org/R/stable"), dep=TRUE)
INLA::inla.upgrade()
#R-INLA version ..........: 25.10.19
#Date ....................: 2025-10-19
#Maintainers .............: Havard Rue <hrue@r-inla.org>
#  : Finn Lindgren <finn.lindgren@gmail.com>
#  : Elias Teixeira Krainski <elias@r-inla.org>
#  Main web-page ...........: www.r-inla.org
#Download-page ...........: inla.r-inla-download.org
#Repository ..............: github.com/hrue/r-inla
#Email support ...........: help@r-inla.org
#: r-inla-discussion-group@googlegroups.com

##make polygons for first zonal configuration, two barriers with a canal

#geometry
smalldist <- 1.5
W <- c(3)
width <- c(W,W)
n <- c(30)
set.inla.seed <- 880

x.mid = 10
xlim.big  = c(0,20)
xlim.small = c(3,17)
ylim.big = c(0,20)
ylim.small = c(3,17)
#model parameters
range <- 2
sigma <- 1
max.edge.length <- 0.4
prior.range = c(1, 0.5)
prior.sigma = c(1, 0.1)
sigma.u = 1
sigma.epsilon = 0.2
prior.range.st = prior.range
prior.sigma.st = prior.sigma

zlim.sd <- c(0,1.5)
zlim.mean <- c(-2, 2)
xlim.marginal = c(0,6)

poly1 <- local.square.polygon(xlim=c(xlim.big[1]-1, x.mid-smalldist/2), 
                              ylim=x.mid+width[1]*c(-.5, .5))

poly2 <- local.square.polygon(xlim=c(x.mid+smalldist/2, xlim.big[2]+1), 
                              ylim=x.mid+width[2]*c(-.5, .5))

poly.original <- SpatialPolygons(c(poly1@polygons, poly2@polygons))

loc1 <- matrix(c(xlim.big[1],ylim.big[1], 
                 xlim.big[2],ylim.big[1], 
                 xlim.big[2],ylim.big[2], 
                 xlim.big[1],ylim.big[2]), 4, 2, byrow = T)
loc1.sp <- SpatialPolygons(list(Polygons(list(Polygon(loc1, FALSE)), '0')))

seg <- inla.sp2segment(poly.original)

#your barriers (sf)
barrier1_ <- local_square_sfc(
  xlim = c(xlim.big[1] - 1, x.mid - smalldist/2),
  ylim = x.mid + width[1] * c(-.5, .5)
)

barrier2_ <- local_square_sfc(
  xlim = c(x.mid + smalldist/2, xlim.big[2] + 1),
  ylim = x.mid + width[2] * c(-.5, .5)
)

domain.xy_ <- rbind(loc1, loc1[1, ])   # close ring
domain_ <- st_sfc(st_polygon(list(domain.xy_)))

#multipolygon barriers
barriers_ <- st_sfc(st_multipolygon(list(
  st_polygon(list(st_coordinates(barrier1_[[1]])[, 1:2])),
  st_polygon(list(st_coordinates(barrier2_[[1]])[, 1:2]))
)))

mesh <- fm_mesh_2d(
  loc.domain = domain.xy_, 
  max.edge = max.edge.length,
  offset = 1)

#mesh need all the barriers in one object
barriers_1 <- st_sfc(st_multipolygon(list(
  st_polygon(list(st_coordinates(barrier1_[[1]])[, 1:2]))
)))

barriers_2 <- st_sfc(st_multipolygon(list(
  st_polygon(list(st_coordinates(barrier2_[[1]])[, 1:2]))
)))

triBarrier_1 <- unlist(fm_contains(
  x = barriers_1, 
  y = mesh, 
  type = "centroid"))

triBarrier_2 <- unlist(fm_contains(
  x = barriers_2, 
  y = mesh, 
  type = "centroid"))

triBarrier_1y2 <- list(
  unlist(fm_contains(
    x = barriers_1, 
    y = mesh, 
    type = "centroid")),
  unlist(fm_contains(
    x = barriers_2, 
    y = mesh, 
    type = "centroid")))

bfem_1y2 <- mesh2fem.barrier(mesh, triBarrier_1y2)

rf2 <- c(0.01, 0.1, 0.3, 0.4, 0.5, 0.7, 0.8, 1)
rf1 <- c(0.01)
matrix <- list()
row <- list()

for (u in 1:length(rf1)) {
  row[[u]] <- list()
  for (f in 1:length(rf2)) {
    row[[u]][[f]] <- c(1, rf2[f], rf1[u])
  }
  matrix[[u]] <- matrix(range*unlist(row[[u]]), ncol = 3, byrow = T) 
}

Q <- list()

for (u in 1:length(rf1)) {
  Q[[u]] <- list()
  for (f in 1:length(rf2)) {
    Q[[u]][[f]] <- inla.barrier.q(bfem_1y2, ranges = matrix[[u]][f,], sigma = sigma)
  }
}

#Data simulation
#true (simulated) field
gg0 <- ggplot() + 
  xlab("") + 
  ylab("") +
  theme_minimal() + 
  coord_fixed() 

gg.add <- list(
  scale_fill_viridis_c(
    option = "turbo",
    na.value = "transparent"
  )
)

#projection grids
bb <- st_bbox(domain_)
bb_ <- matrix(c(0,20,0,20), nrow=2, ncol=2, byrow = T)
bb2 <- matrix(c(3,17,3,17), nrow=2, ncol=2, byrow=T)

pgrid <- fm_evaluator(
  mesh,
  lattice = fm_evaluator_lattice(
    mesh,
    xlim = bb2[1, ],
    ylim = bb2[2, ],
    dims = c(300, 300)
  )
)
grid.df <- data.frame(
  x = rep(pgrid$x, times = length(pgrid$y)), 
  y = rep(pgrid$y, each = length(pgrid$x)))

#using Q[[1]][[8]] as an example
u <- inla.qsample(1, Q[[1]][[8]], seed = set.inla.seed)[,1]
ugrid.sim <- fm_evaluate(pgrid, field = u)
grid.df$u <- as.vector(ugrid.sim)

gg0 + 
  geom_raster(
    data = grid.df, 
    aes(x = x, y = y, fill = u)) + 
   gg.add 

#Sampling and model the observations
poly1_h <- local.square.polygon_T(xlim=c(xlim.small[1], x.mid-smalldist/2), 
                                  ylim=x.mid+width[1]*c(-.5, .5))

poly2_h <- local.square.polygon_T(xlim=c(x.mid+smalldist/2, xlim.small[2]), 
                                  ylim=x.mid+width[2]*c(-.5, .5))

loc2 <- matrix(c(3,3, 17,3, 17,17, 3,17), 4, 2, byrow = T)

locp2 <- Polygon(loc2, hole = FALSE)

poly.water <- SpatialPolygons(list(Polygons(list(locp2, poly1_h, poly2_h), '0')))
poly.water_sf <- st_as_sf(poly.water)

set.seed(set.inla.seed)
loc.data <- spsample(x = poly.water, n = n, type = "random")
loc.data_sf <- st_as_sf(loc.data)
loc.data <- loc.data@coords

A.data <- inla.spde.make.A(mesh, loc.data)
u.data <- A.data %*% u

df <- data.frame(loc.data)
names(df) <- c('locx', 'locy')

df$y <- drop(sigma.u * u.data + sigma.epsilon * rnorm(nrow(df)))

stk <- inla.stack(data=list(y=df$y), 
                  A=list(A.data, 1),
                  effects=list(s=1:mesh$n, 
                               intercept=rep(1, nrow(df))), 
                  remove.unused = FALSE, 
                  tag='est')

zbm <- INLAspacetime::barrierModel.define(
  mesh = mesh, 
  barrier.triangles = triBarrier_1y2,
  prior.range = prior.range, 
  prior.sigma = prior.sigma, 
  range.fraction = c(1, 0.01))

formula <- y ~ 0 + intercept + f(s, model = zbm)

res.zbm <- inla(formula, data = inla.stack.data(stk),
                control.predictor = list(A = inla.stack.A(stk)),
                family = 'gaussian',
                control.family = list(hyper = list(
                  prec = list(prior = "pc.prec", fixed = FALSE, param = c(0.2,0.5)))),
                control.mode=list(restart=T, theta=c(3.2, 0.4, 1.6)))

grid.df$u.mean <- as.vector(
  fm_evaluate(
    pgrid,
    res.zbm$summary.random$s$mean))


gg0 + 
  geom_raster(
    data = grid.df, 
    aes(x = x, y = y, fill = u.mean)) +
  gg.add

#for the barrier and stationary model we just change to range.fraction = c(0.01, 0.01), and range.fraction = c(1, 1)
#barrier with no canal can be done changing the geometrical parameters such as smalldist





