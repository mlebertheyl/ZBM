## ============================================================================
## Barrier Model with Per-Barrier Ranges — ν = 1 and ν = 2
## ============================================================================
##
## Two barrier regions, each with its own range fraction.
## ranges = c(range_domain, range_barrier1, range_barrier2)
##
## Based on the minimal_sim_example.R geometry.
## ============================================================================

library(sp)
library(sf)
library(scales)
library(INLA)
library(INLAspacetime)
library(inlabru)
library(patchwork)
library(fmesher)
library(ggplot2)
library(Matrix)

## ============================================================================
## PART 1: Domain geometry (from minimal_sim_example.R)
## ============================================================================

smalldist    <- 1.5
W            <- 3
width        <- c(W, W)
n_obs        <- 30
set.inla.seed <- 880

x.mid     <- 10
xlim.big  <- c(0, 20)
xlim.small <- c(3, 17)
ylim.big  <- c(0, 20)
ylim.small <- c(3, 17)

## Model parameters
range_domain <- 2
sigma_true   <- 1
sigma.u       <- 1
sigma.epsilon <- 0.2
max.edge.length <- 0.4

## Helper: square sf polygon
local_square_sfc <- function(xlim, ylim) {
  xlim <- range(xlim); ylim <- range(ylim)
  xy <- rbind(
    c(xlim[1], ylim[2]),
    c(xlim[1], ylim[1]),
    c(xlim[2], ylim[1]),
    c(xlim[2], ylim[2]),
    c(xlim[1], ylim[2])
  )
  st_sfc(st_polygon(list(xy)))
}

## Helper: sp square polygon
local.square.polygon <- function(xlim, ylim) {
  xlim <- range(xlim); ylim <- range(ylim)
  corner1 <- c(xlim[1], ylim[2])
  corner2 <- c(xlim[2], ylim[1])
  poly <- Polygon(rbind(corner1, c(corner1[1], corner2[2]),
                        corner2, c(corner2[1], corner1[2]), corner1),
                  hole = FALSE)
  SpatialPolygons(list(Polygons(list(poly), ID = runif(1))))
}

## Helper: sp square polygon (hole)
local.square.polygon_T <- function(xlim, ylim) {
  xlim <- range(xlim); ylim <- range(ylim)
  corner1 <- c(xlim[1], ylim[2])
  corner2 <- c(xlim[2], ylim[1])
  Polygon(rbind(corner1, c(corner1[1], corner2[2]),
                corner2, c(corner2[1], corner1[2]), corner1),
          hole = TRUE)
}

## Domain outline
loc1 <- matrix(c(
  xlim.big[1], ylim.big[1],
  xlim.big[2], ylim.big[1],
  xlim.big[2], ylim.big[2],
  xlim.big[1], ylim.big[2]
), 4, 2, byrow = TRUE)
domain.xy_ <- rbind(loc1, loc1[1, ])
domain_ <- st_sfc(st_polygon(list(domain.xy_)))

## Two separate barriers (sf)
barrier1_ <- local_square_sfc(
  xlim = c(xlim.big[1] - 1, x.mid - smalldist / 2),
  ylim = x.mid + width[1] * c(-0.5, 0.5))
barrier2_ <- local_square_sfc(
  xlim = c(x.mid + smalldist / 2, xlim.big[2] + 1),
  ylim = x.mid + width[2] * c(-0.5, 0.5))

## Combined barriers for plotting
barriers_ <- st_sfc(st_multipolygon(list(
  st_polygon(list(st_coordinates(barrier1_[[1]])[, 1:2])),
  st_polygon(list(st_coordinates(barrier2_[[1]])[, 1:2]))
)))

## Individual barrier sfc objects (for fm_contains)
barriers_1 <- st_sfc(st_multipolygon(list(
  st_polygon(list(st_coordinates(barrier1_[[1]])[, 1:2])))))
barriers_2 <- st_sfc(st_multipolygon(list(
  st_polygon(list(st_coordinates(barrier2_[[1]])[, 1:2])))))

## Mesh
mesh <- fm_mesh_2d(
  loc.domain = domain.xy_,
  max.edge   = max.edge.length,
  offset     = 1)
cat("Mesh nodes:", mesh$n, "\n")

## Identify barrier triangles — as a LIST (one vector per barrier)
triBarrier_1and2 <- list(
  unlist(fm_contains(x = barriers_1, y = mesh, type = "centroid")),
  unlist(fm_contains(x = barriers_2, y = mesh, type = "centroid"))
)
cat("Barrier 1 triangles:", length(triBarrier_1and2[[1]]), "\n")
cat("Barrier 2 triangles:", length(triBarrier_1and2[[2]]), "\n")

## ============================================================================
## PART 2: Build per-region FEM matrices
## ============================================================================
## We need separate lumped mass matrices C_d, C_b1, C_b2 and the global
## stiffness matrix G. The domain triangles are everything NOT in any barrier.
## ============================================================================

n_vert <- mesh$n
tv     <- mesh$graph$tv
coords <- mesh$loc[, 1:2]
n_tri  <- nrow(tv)

## Triangle areas
v1 <- coords[tv[, 1], ]; v2 <- coords[tv[, 2], ]; v3 <- coords[tv[, 3], ]
areas <- abs((v2[, 1] - v1[, 1]) * (v3[, 2] - v1[, 2]) -
             (v3[, 1] - v1[, 1]) * (v2[, 2] - v1[, 2])) / 2

## Classify triangles
allTri    <- seq_len(n_tri)
triB1     <- triBarrier_1and2[[1]]
triB2     <- triBarrier_1and2[[2]]
triDomain <- setdiff(allTri, union(triB1, triB2))

## Build lumped mass diagonals per region
Cd_diag  <- numeric(n_vert)
Cb1_diag <- numeric(n_vert)
Cb2_diag <- numeric(n_vert)

for (t in triDomain) {
  contrib <- areas[t] / 3
  for (j in 1:3) Cd_diag[tv[t, j]] <- Cd_diag[tv[t, j]] + contrib
}
for (t in triB1) {
  contrib <- areas[t] / 3
  for (j in 1:3) Cb1_diag[tv[t, j]] <- Cb1_diag[tv[t, j]] + contrib
}
for (t in triB2) {
  contrib <- areas[t] / 3
  for (j in 1:3) Cb2_diag[tv[t, j]] <- Cb2_diag[tv[t, j]] + contrib
}

Cd  <- Diagonal(n_vert, Cd_diag)
Cb1 <- Diagonal(n_vert, Cb1_diag)
Cb2 <- Diagonal(n_vert, Cb2_diag)
C_full_diag <- Cd_diag + Cb1_diag + Cb2_diag
C_full      <- Diagonal(n_vert, C_full_diag)

## Global stiffness matrix
fem_global <- fm_fem(mesh, order = 2)
G <- fem_global$g1

## Sanity check
cat("Max diff vs fm_fem c0:", max(abs(C_full_diag - fem_global$c0)), "\n")

## ============================================================================
## PART 3: Precision matrix builders (3 ranges)
## ============================================================================

#' Build barrier Q for nu = 1 (alpha = 2), 3 ranges
#'
#' @param Cd, Cb1, Cb2  Diagonal sparse mass matrices (per region)
#' @param G             Sparse stiffness matrix
#' @param C_diag        Full lumped mass diagonal (Cd + Cb1 + Cb2)
#' @param ranges        c(range_domain, range_barrier1, range_barrier2)
#' @param sigma         Marginal standard deviation
build_barrier_Q_nu1 <- function(Cd, Cb1, Cb2, G, C_diag, ranges, sigma) {
  nu <- 1
  kappa_d  <- sqrt(8 * nu) / ranges[1]
  kappa_b1 <- sqrt(8 * nu) / ranges[2]
  kappa_b2 <- sqrt(8 * nu) / ranges[3]

  ## tau^2 = 1 / (4*pi * kappa_d^2 * sigma^2)
  tau2 <- 1 / (4 * pi * kappa_d^2 * sigma^2)

  ## L = kappa_d^2 * C_d + kappa_b1^2 * C_b1 + kappa_b2^2 * C_b2 + G
  L    <- kappa_d^2 * Cd + kappa_b1^2 * Cb1 + kappa_b2^2 * Cb2 + G
  Cinv <- Diagonal(length(C_diag), 1 / C_diag)

  ## Q = tau^2 * L * Cinv * L
  Q <- tau2 * L %*% Cinv %*% L
  Q <- (Q + t(Q)) / 2
  return(Q)
}

#' Build barrier Q for nu = 2 (alpha = 3), 3 ranges
build_barrier_Q_nu2 <- function(Cd, Cb1, Cb2, G, C_diag, ranges, sigma) {
  nu <- 2
  kappa_d  <- sqrt(8 * nu) / ranges[1]
  kappa_b1 <- sqrt(8 * nu) / ranges[2]
  kappa_b2 <- sqrt(8 * nu) / ranges[3]

  ## tau^2 = 1 / (8*pi * kappa_d^4 * sigma^2)
  tau2 <- 1 / (8 * pi * kappa_d^4 * sigma^2)

  L    <- kappa_d^2 * Cd + kappa_b1^2 * Cb1 + kappa_b2^2 * Cb2 + G
  Cinv <- Diagonal(length(C_diag), 1 / C_diag)

  ## Q = tau^2 * L * Cinv * L * Cinv * L
  A <- L %*% Cinv
  Q <- tau2 * A %*% A %*% L
  Q <- (Q + t(Q)) / 2
  return(Q)
}

## ============================================================================
## PART 4: Simulation — both nu = 1 and nu = 2
## ============================================================================

ranges_true <- range_domain * c(1, 0.05, 0.01)
cat("\n--- True ranges ---\n")
cat("Domain:", ranges_true[1],
    " Barrier1:", ranges_true[2],
    " Barrier2:", ranges_true[3], "\n")

## --- Also build Q via the original INLA functions for nu=1 as reference ---
bfem_1y2 <- mesh2fem.barrier(mesh, triBarrier_1and2)
Q_nu1_ref <- inla.barrier.q(bfem_1y2, ranges = ranges_true, sigma = sigma_true)

## --- Our custom builders ---
Q_nu1 <- build_barrier_Q_nu1(Cd, Cb1, Cb2, G, C_full_diag, ranges_true, sigma_true)
Q_nu2 <- build_barrier_Q_nu2(Cd, Cb1, Cb2, G, C_full_diag, ranges_true, sigma_true)

cat("\nQ(nu=1) dimension:", dim(Q_nu1), " nnz:", nnzero(Q_nu1), "\n")
cat("Q(nu=2) dimension:", dim(Q_nu2), " nnz:", nnzero(Q_nu2), "\n")

## --- Quick check: our nu=1 Q vs INLA's ---
## The matrices should be very close (up to numerical precision in
## the lumped mass; mesh2fem.barrier uses the same approach).
cat("Max |Q_nu1 - Q_nu1_ref|:", max(abs(Q_nu1 - Q_nu1_ref)), "\n")

## --- Simulate fields ---
set.seed(1)
u_nu1 <- inla.qsample(1, Q_nu1, seed = 1)[, 1]
u_nu2 <- inla.qsample(1, Q_nu2, seed = 1)[, 1]

## ============================================================================
## PART 5: Visualise simulated fields
## ============================================================================

bb <- matrix(c(0, 20, 0, 20), nrow = 2, ncol = 2, byrow = TRUE)

pgrid <- fm_evaluator(
  mesh,
  lattice = fm_evaluator_lattice(
    mesh, xlim = bb[1, ], ylim = bb[2, ], dims = c(300, 300)))

grid.df <- data.frame(
  x = rep(pgrid$x, times = length(pgrid$y)),
  y = rep(pgrid$y, each  = length(pgrid$x)))

gg0 <- ggplot() + xlab("") + ylab("") + theme_minimal() + coord_fixed()
gg.add <- list(scale_fill_viridis_c(option = "turbo", na.value = "transparent"))

## Barrier outlines for adding to plots
add.barriers <- list(
  geom_sf(data = barriers_1, fill = NA, colour = "black", linewidth = 0.5),
  geom_sf(data = barriers_2, fill = NA, colour = "black", linewidth = 0.5)
)

## Project simulated fields
grid.df$u_nu1 <- as.vector(fm_evaluate(pgrid, field = u_nu1))
grid.df$u_nu2 <- as.vector(fm_evaluate(pgrid, field = u_nu2))

p_sim_nu1 <- gg0 +
  geom_raster(data = grid.df, aes(x = x, y = y, fill = u_nu1)) +
  gg.add + add.barriers +
  ggtitle(expression(paste("Simulated field: ", nu, " = 1 (", alpha, " = 2)")))

p_sim_nu2 <- gg0 +
  geom_raster(data = grid.df, aes(x = x, y = y, fill = u_nu2)) +
  gg.add + add.barriers +
  ggtitle(expression(paste("Simulated field: ", nu, " = 2 (", alpha, " = 3)")))

print(p_sim_nu1 + p_sim_nu2)

## ============================================================================
## PART 6: Correlation comparison
## ============================================================================

localCorrel <- function(locs, mesh, Q) {
  nl <- nrow(locs)
  ii <- sapply(1:nl, function(i)
    which.min(rowSums(sweep(
      mesh$loc[, 1:ncol(locs)], 2, locs[i, ], "-")^2)))
  b <- matrix(0, nrow(Q), nl)
  for (i in 1:nl) b[ii[i], i] <- 1
  cc <- inla.qsolve(Q, b)
  s  <- sqrt(diag(inla.qinv(Q)))
  for (i in 1:nl) cc[, i] <- cc[, i] / (s * s[ii[i]])
  return(drop(cc))
}

## Reference points: one in each sub-domain + one in the canal
locs_ref <- cbind(
  c(5, 15, 10, 10),
  c(5,  5, 15,  5))

cat("\nComputing correlations...\n")
corr_nu1 <- localCorrel(locs_ref, mesh, Q_nu1)
corr_nu2 <- localCorrel(locs_ref, mesh, Q_nu2)

gcorr_nu1 <- as.matrix(fm_evaluate(pgrid, field = corr_nu1))
gcorr_nu2 <- as.matrix(fm_evaluate(pgrid, field = corr_nu2))

make_corr_df <- function(gcorr, grid.df, locs, label) {
  do.call(rbind, lapply(1:nrow(locs), function(l)
    data.frame(grid.df,
               loc = paste0("(", locs[l, 1], ", ", locs[l, 2], ")"),
               correlation = gcorr[, l],
               model = label)))
}

corr_all <- rbind(
  make_corr_df(gcorr_nu1, grid.df, locs_ref, "nu = 1"),
  make_corr_df(gcorr_nu2, grid.df, locs_ref, "nu = 2"))

p_corr <- gg0 +
  geom_raster(
    data = corr_all[corr_all$correlation > 0.1, ],
    mapping = aes(x = x, y = y, fill = correlation)) +
  facet_grid(model ~ loc) +
  scale_fill_viridis_c(option = "magma", na.value = "transparent") +
  add.barriers +
  ggtitle("Correlation from reference points: nu=1 vs nu=2")
print(p_corr)

## ============================================================================
## PART 7: Generate observation data (shared across both models)
## ============================================================================

## Sampling polygon (domain minus barriers, as in original)
barrier1_sp <- local.square.polygon(
  xlim = c(xlim.big[1] - 1, x.mid - smalldist / 2),
  ylim = x.mid + width[1] * c(-0.5, 0.5))
barrier2_sp <- local.square.polygon(
  xlim = c(x.mid + smalldist / 2, xlim.big[2] + 1),
  ylim = x.mid + width[2] * c(-0.5, 0.5))

poly1_h <- local.square.polygon_T(
  xlim = c(xlim.small[1], x.mid - smalldist / 2),
  ylim = x.mid + width[1] * c(-0.5, 0.5))
poly2_h <- local.square.polygon_T(
  xlim = c(x.mid + smalldist / 2, xlim.small[2]),
  ylim = x.mid + width[2] * c(-0.5, 0.5))

loc2 <- matrix(c(3, 3, 17, 3, 17, 17, 3, 17), 4, 2, byrow = TRUE)
locp2 <- Polygon(loc2, hole = FALSE)
poly.water <- SpatialPolygons(list(Polygons(list(locp2, poly1_h, poly2_h), '0')))

set.seed(set.inla.seed)
loc.data <- spsample(x = poly.water, n = n_obs, type = "random")
loc.data <- loc.data@coords

A.data <- inla.spde.make.A(mesh, loc.data)

## ============================================================================
## PART 8: Fit model — ν = 1 (using barrierModel.define, as reference)
## ============================================================================

cat("\n====== Fitting nu = 1 model ======\n")

## Simulate observations from nu=1 field
u.data_nu1 <- drop(A.data %*% u_nu1)
df_nu1 <- data.frame(locx = loc.data[, 1], locy = loc.data[, 2])
df_nu1$y <- sigma.u * u.data_nu1 + sigma.epsilon * rnorm(nrow(df_nu1))

stk_nu1 <- inla.stack(
  data    = list(y = df_nu1$y),
  A       = list(A.data, 1),
  effects = list(s = 1:mesh$n, intercept = rep(1, nrow(df_nu1))),
  remove.unused = FALSE, tag = "est")

## Use the built-in barrierModel.define for nu=1
prior.range <- c(1, 0.5)
prior.sigma <- c(1, 0.1)

zbm_nu1 <- barrierModel.define(
  mesh              = mesh,
  barrier.triangles = triBarrier_1and2,
  prior.range       = prior.range,
  prior.sigma       = prior.sigma,
  range.fraction    = c(0.05, 0.01))

formula_nu1 <- y ~ 0 + intercept + f(s, model = zbm_nu1)

res_nu1 <- inla(formula_nu1,
  data = inla.stack.data(stk_nu1),
  control.predictor = list(A = inla.stack.A(stk_nu1)),
  family = "gaussian",
  control.family = list(hyper = list(
    prec = list(prior = "pc.prec", fixed = FALSE,
                param = c(0.2, 0.5)))),
  control.mode = list(restart = TRUE, theta = c(3.2, 0.4, 1.6)))

cat("nu=1 fixed effects:\n")
print(res_nu1$summary.fixed)
cat("nu=1 hyperparameters:\n")
print(res_nu1$summary.hyperpar)

## ============================================================================
## PART 9: Fit model — ν = 2 (using rgeneric)
## ============================================================================

cat("\n====== Fitting nu = 2 model ======\n")

## Simulate observations from nu=2 field
u.data_nu2 <- drop(A.data %*% u_nu2)
df_nu2 <- data.frame(locx = loc.data[, 1], locy = loc.data[, 2])
df_nu2$y <- sigma.u * u.data_nu2 + sigma.epsilon * rnorm(nrow(df_nu2))

stk_nu2 <- inla.stack(
  data    = list(y = df_nu2$y),
  A       = list(A.data, 1),
  effects = list(s = 1:mesh$n, intercept = rep(1, nrow(df_nu2))),
  remove.unused = FALSE, tag = "est")

## --- Pre-compute Q sparsity pattern ---
Q_pattern <- build_barrier_Q_nu2(Cd, Cb1, Cb2, G, C_full_diag,
                                  ranges = c(1, 0.1, 0.05), sigma = 1)
Q_pattern <- forceSymmetric(Q_pattern)

## --- rgeneric model definition (nu = 2, 3 ranges) ---
barrier_nu2_rgeneric_model <- function(
  cmd = c("graph", "Q", "mu", "initial",
          "log.norm.const", "log.prior", "quit"),
  theta = NULL
) {

  interpret.theta <- function() {
    range_d  <- exp(theta[1L])
    sigma_f  <- exp(theta[2L])
    range_b1 <- range_fraction_1 * range_d
    range_b2 <- range_fraction_2 * range_d
    list(range_d = range_d, range_b1 = range_b1,
         range_b2 = range_b2, sigma = sigma_f)
  }

  build.Q <- function() {
    par <- interpret.theta()
    nu  <- 2
    kappa_d  <- sqrt(8 * nu) / par$range_d
    kappa_b1 <- sqrt(8 * nu) / par$range_b1
    kappa_b2 <- sqrt(8 * nu) / par$range_b2
    tau2     <- 1 / (8 * pi * kappa_d^4 * par$sigma^2)

    L    <- kappa_d^2 * Cd_env + kappa_b1^2 * Cb1_env + kappa_b2^2 * Cb2_env + G_env
    Cinv <- Diagonal(n_env, 1 / C_diag_env)

    A <- L %*% Cinv
    Q <- tau2 * A %*% A %*% L
    Q <- (Q + t(Q)) / 2
    return(inla.as.sparse(Q))
  }

  graph <- function() {
    return(inla.as.sparse(Q_pattern_env))
  }

  Q <- function() {
    return(build.Q())
  }

  mu <- function() {
    return(numeric(0))
  }

  initial <- function() {
    return(c(0, 0))   # log_range, log_sigma
  }

  log.norm.const <- function() {
    return(numeric(0))
  }

  log.prior <- function() {
    log_range <- theta[1L]
    log_sigma <- theta[2L]
    range_val <- exp(log_range)
    sigma_val <- exp(log_sigma)

    lambda_r <- -log(prior_range_env[2]) / prior_range_env[1]
    lambda_s <- -log(prior_sigma_env[2]) / prior_sigma_env[1]

    lp_range <- log(lambda_r) + log_range - lambda_r * range_val
    lp_sigma <- log(lambda_s) + log_sigma - lambda_s * sigma_val
    return(lp_range + lp_sigma)
  }

  quit <- function() {
    return(invisible())
  }

  val <- do.call(match.arg(cmd), args = list())
  return(val)
}

## Create the rgeneric model object
barrier_rgeneric_nu2 <- inla.rgeneric.define(
  model            = barrier_nu2_rgeneric_model,
  n                = n_vert,
  Cd_env           = Cd,
  Cb1_env          = Cb1,
  Cb2_env          = Cb2,
  G_env            = G,
  C_diag_env       = C_full_diag,
  n_env            = n_vert,
  Q_pattern_env    = Q_pattern,
  range_fraction_1 = 0.05,
  range_fraction_2 = 0.01,
  prior_range_env  = prior.range,
  prior_sigma_env  = prior.sigma
)

formula_nu2 <- y ~ 0 + intercept + f(s, model = barrier_rgeneric_nu2)

cat("Running INLA for nu=2... (slower due to rgeneric)\n")
res_nu2 <- inla(formula_nu2,
  data = inla.stack.data(stk_nu2),
  control.predictor = list(A = inla.stack.A(stk_nu2)),
  family = "gaussian",
  control.family = list(hyper = list(
    prec = list(prior = "pc.prec", fixed = FALSE,
                param = c(0.2, 0.5)))),
  num.threads = "1:1",
  control.mode = list(restart = TRUE))

cat("nu=2 fixed effects:\n")
print(res_nu2$summary.fixed)
cat("nu=2 hyperparameters:\n")
print(res_nu2$summary.hyperpar)

## ============================================================================
## PART 10: Compare fitted fields
## ============================================================================

grid.df$umean_nu1 <- as.vector(fm_evaluate(pgrid, res_nu1$summary.random$s$mean))
grid.df$umean_nu2 <- as.vector(fm_evaluate(pgrid, res_nu2$summary.random$s$mean))

p_fit_nu1 <- gg0 +
  geom_raster(data = grid.df, aes(x = x, y = y, fill = umean_nu1)) +
  gg.add + add.barriers +
  geom_point(data = df_nu1, aes(x = locx, y = locy),
             size = 0.8, colour = "white") +
  ggtitle(expression(paste("Posterior mean: ", nu, " = 1")))

p_fit_nu2 <- gg0 +
  geom_raster(data = grid.df, aes(x = x, y = y, fill = umean_nu2)) +
  gg.add + add.barriers +
  geom_point(data = df_nu2, aes(x = locx, y = locy),
             size = 0.8, colour = "white") +
  ggtitle(expression(paste("Posterior mean: ", nu, " = 2")))

print(p_fit_nu1 + p_fit_nu2)

## --- Posterior marginals for nu=2 ---
pmarg_nu2 <- list(
  data.frame(param = "sigma.e",
    inla.tmarginal(function(x) exp(-x / 2),
      res_nu2$internal.marginals.hyperpar[[1]])),
  data.frame(param = "range",
    inla.tmarginal(function(x) exp(x),
      res_nu2$internal.marginals.hyperpar[[2]])),
  data.frame(param = "sigma",
    inla.tmarginal(function(x) exp(x),
      res_nu2$internal.marginals.hyperpar[[3]]))
)

cat("\n=== nu = 2: Parameter comparison (true vs estimated) ===\n")
comp_nu2 <- rbind(
  true = c(sigma.e = sigma.epsilon, range = ranges_true[1], sigma = sigma_true),
  sapply(pmarg_nu2, function(m)
    unlist(inla.zmarginal(m[, -1], TRUE))[1:2]))
print(comp_nu2)

p_marg_nu2 <- ggplot(do.call(rbind, pmarg_nu2)) +
  geom_line(aes(x = x, y = y)) +
  facet_wrap(~param, scales = "free") +
  theme_minimal() +
  ggtitle(expression(paste("Posterior marginals: ", nu, " = 2")))
print(p_marg_nu2)

## ============================================================================
## PART 11: Side-by-side: true fields vs fitted fields
## ============================================================================

sim_df <- rbind(
  data.frame(grid.df[, c("x", "y")], value = grid.df$u_nu1,     type = "True field",     model = "nu = 1"),
  data.frame(grid.df[, c("x", "y")], value = grid.df$umean_nu1, type = "Posterior mean",  model = "nu = 1"),
  data.frame(grid.df[, c("x", "y")], value = grid.df$u_nu2,     type = "True field",     model = "nu = 2"),
  data.frame(grid.df[, c("x", "y")], value = grid.df$umean_nu2, type = "Posterior mean",  model = "nu = 2")
)

p_compare <- gg0 +
  geom_raster(data = sim_df, aes(x = x, y = y, fill = value)) +
  facet_grid(model ~ type) +
  gg.add + add.barriers +
  ggtitle("True vs Fitted: nu = 1 and nu = 2 with per-barrier ranges")
print(p_compare)

cat("\n=== Done ===\n")
