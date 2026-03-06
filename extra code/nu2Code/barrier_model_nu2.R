## ============================================================================
## Barrier Model with nu = 2 (alpha = 3) in 2D
## Extension of Bakka et al. (2019)
## ============================================================================
##
## THEORY
## ------
## The Matern SPDE in d=2 dimensions:
##   (kappa^2 - Delta)^(alpha/2) * tau * u(s) = W(s)
##
## where alpha = nu + d/2. So:
##   nu = 1 => alpha = 2  (default in INLA)
##   nu = 2 => alpha = 3  (this implementation)
##
## FEM discretization for integer alpha:
##   The operator L = kappa^2 C + G is applied alpha times with
##   C^{-1} (lumped mass inverse) in between:
##
##   alpha = 2: Q = tau^2 * L * Cinv * L
##   alpha = 3: Q = tau^2 * L * Cinv * L * Cinv * L
##
## For the barrier model, kappa varies spatially:
##   L = kappa_d^2 * C_d + kappa_b^2 * C_b + G
##
## where C_d, C_b are mass matrix contributions from domain and
## barrier triangles respectively, and G is the full stiffness matrix.
##
## Parameter relationships for nu = 2, d = 2:
##   range = sqrt(8 * nu) / kappa = 4 / kappa
##   sigma^2 = Gamma(nu) / (Gamma(alpha) * (4*pi)^(d/2) * kappa^(2*nu) * tau^2)
##           = 1 / (8 * pi * kappa^4 * tau^2)
##
## ============================================================================

library(INLA)
library(INLAspacetime)
library(inlabru)
library(fmesher)
library(sf)
library(ggplot2)
library(Matrix)

## ============================================================================
## PART 1: Domain, barriers, and mesh (same as original example)
## ============================================================================

rxy <- c(10, 6)
r <- mean(rxy)
bb <- rbind(c(0, 1) * rxy[1], c(0, 1) * rxy[2])
domain.xy <- cbind(
  c(0, 1, 1, 0, 0) * rxy[1],
  c(0, 0, 1, 1, 0) * rxy[2]
)

barrier1 <- cbind(
  cos(seq(0, 2 * pi, length = 50)) * 0.7 + 0.50 * rxy[1],
  sin(seq(0, 2 * pi, length = 50)) * 1.0 + 0.75 * rxy[2]
)
barrier2 <- cbind(
  c(0.50, 1.50, 1.50, 0.50, 0.50) * rxy[1],
  c(0.33, 0.33, 0.40, 0.40, 0.33) * rxy[2]
)

domain  <- st_sfc(st_polygon(list(domain.xy)))
barriers <- st_sfc(st_multipolygon(
  list(st_polygon(list(barrier1)),
       st_polygon(list(barrier2)))))

mesh <- fm_mesh_2d(
  loc.domain = domain.xy,
  max.edge   = c(0.03, 0.1) * r,
  offset     = c(0.1, 0.3) * r,
  cutoff     = 0.01 * r
)
cat("Mesh nodes:", mesh$n, "\n")

## Identify barrier triangles
triBarrier <- unlist(fm_contains(
  x = barriers, y = mesh, type = "centroid"))

## ============================================================================
## PART 2: Build FEM matrices split by region
## ============================================================================
## We need:
##   C_d  = lumped mass matrix from domain triangles only
##   C_b  = lumped mass matrix from barrier triangles only
##   G    = full stiffness matrix (not split)
##   C    = C_d + C_b  (full lumped mass matrix)
## ============================================================================

## --- Get global stiffness matrix from fmesher ---
fem_global <- fm_fem(mesh, order = 2)
G <- fem_global$g1  # stiffness matrix

## --- Compute triangle areas ---
tv     <- mesh$graph$tv      # n_tri x 3 matrix of vertex indices
coords <- mesh$loc[, 1:2]    # vertex coordinates (n_vert x 2)
n_tri  <- nrow(tv)
n_vert <- mesh$n

## Area of triangle t = 0.5 * |det([v2-v1, v3-v1])|
v1 <- coords[tv[, 1], ]
v2 <- coords[tv[, 2], ]
v3 <- coords[tv[, 3], ]
areas <- abs((v2[, 1] - v1[, 1]) * (v3[, 2] - v1[, 2]) -
             (v3[, 1] - v1[, 1]) * (v2[, 2] - v1[, 2])) / 2

## --- Split lumped mass matrix by region ---
allTri    <- seq_len(n_tri)
triDomain <- setdiff(allTri, triBarrier)

## Lumped mass: each triangle t contributes area_t / 3 to its 3 vertices
Cd_diag <- numeric(n_vert)
Cb_diag <- numeric(n_vert)

for (t in triDomain) {
  contrib <- areas[t] / 3
  for (j in 1:3) Cd_diag[tv[t, j]] <- Cd_diag[tv[t, j]] + contrib
}
for (t in triBarrier) {
  contrib <- areas[t] / 3
  for (j in 1:3) Cb_diag[tv[t, j]] <- Cb_diag[tv[t, j]] + contrib
}

Cd <- Diagonal(n_vert, Cd_diag)
Cb <- Diagonal(n_vert, Cb_diag)
C_full_diag <- Cd_diag + Cb_diag
C_full <- Diagonal(n_vert, C_full_diag)

## Quick sanity check against fm_fem lumped mass
cat("Max diff vs fm_fem c0:",
    max(abs(C_full_diag - fem_global$c0)), "\n")

## ============================================================================
## PART 3: Precision matrix builder for alpha = 3 (nu = 2)
## ============================================================================

#' Build barrier precision matrix for nu = 2 (alpha = 3)
#'
#' @param Cd      Diagonal sparse matrix, lumped mass from domain triangles
#' @param Cb      Diagonal sparse matrix, lumped mass from barrier triangles
#' @param G       Sparse stiffness matrix
#' @param C_diag  Numeric vector, diagonal of C_d + C_b
#' @param ranges  Length-2 vector: c(range_domain, range_barrier)
#' @param sigma   Marginal standard deviation (in domain)
#' @return Sparse symmetric precision matrix Q
build_barrier_Q_nu2 <- function(Cd, Cb, G, C_diag, ranges, sigma) {
  nu    <- 2
  d     <- 2
  alpha <- nu + d / 2   # = 3

  ## kappa = sqrt(8 * nu) / range = 4 / range
  kappa_d <- sqrt(8 * nu) / ranges[1]
  kappa_b <- sqrt(8 * nu) / ranges[2]

  ## tau^2 = 1 / (8 * pi * kappa_d^4 * sigma^2)
  ## Derived from: sigma^2 = Gamma(2)/(Gamma(3) * 4*pi * kappa^4 * tau^2)
  ##             = 1 / (2 * 4*pi * kappa^4 * tau^2)
  tau2 <- 1 / (8 * pi * kappa_d^4 * sigma^2)

  ## Operator: L = kappa_d^2 * C_d + kappa_b^2 * C_b + G
  L <- kappa_d^2 * Cd + kappa_b^2 * Cb + G

  ## Inverse lumped mass (diagonal)
  Cinv <- Diagonal(length(C_diag), 1 / C_diag)

  ## Q_alpha3 = tau^2 * L * Cinv * L * Cinv * L
  ## Compute stepwise to manage memory:
  ##   Step 1:  A = L %*% Cinv        (sparse)
  ##   Step 2:  Q = tau^2 * A %*% A %*% L
  ## because A %*% A %*% L = (L Cinv)(L Cinv) L = L Cinv L Cinv L
  A <- L %*% Cinv
  Q <- tau2 * A %*% A %*% L

  ## Ensure exact symmetry
  Q <- (Q + t(Q)) / 2

  return(Q)
}

## ============================================================================
## PART 3b: Also keep the original alpha=2 builder for comparison
## ============================================================================

build_barrier_Q_nu1 <- function(Cd, Cb, G, C_diag, ranges, sigma) {
  nu    <- 1
  kappa_d <- sqrt(8 * nu) / ranges[1]
  kappa_b <- sqrt(8 * nu) / ranges[2]
  tau2    <- 1 / (4 * pi * kappa_d^2 * sigma^2)

  L    <- kappa_d^2 * Cd + kappa_b^2 * Cb + G
  Cinv <- Diagonal(length(C_diag), 1 / C_diag)

  ## Q_alpha2 = tau^2 * L * Cinv * L
  Q <- tau2 * L %*% Cinv %*% L
  Q <- (Q + t(Q)) / 2
  return(Q)
}

## ============================================================================
## PART 4: Build Q and verify with correlation plots
## ============================================================================

sigma_true <- 1
ranges_true <- r * c(0.5, 0.05)   # domain range, barrier range (10% fraction)

cat("\n--- Building precision matrices ---\n")
cat("Domain range:", ranges_true[1], "  Barrier range:", ranges_true[2], "\n")

Q_nu1 <- build_barrier_Q_nu1(Cd, Cb, G, C_full_diag, ranges_true, sigma_true)
Q_nu2 <- build_barrier_Q_nu2(Cd, Cb, G, C_full_diag, ranges_true, sigma_true)

cat("Q(nu=1) dimension:", dim(Q_nu1), " nnz:", nnzero(Q_nu1), "\n")
cat("Q(nu=2) dimension:", dim(Q_nu2), " nnz:", nnzero(Q_nu2), "\n")

## --- Correlation function (same as original) ---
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

## Reference locations
locs <- cbind(c(0.4, 0.6, 0.7, 0.5) * rxy[1],
              c(0.7, 0.6, 0.3, 0.5) * rxy[2])

cat("\nComputing correlations for nu=1...\n")
corr_nu1 <- localCorrel(locs, mesh, Q_nu1)
cat("Computing correlations for nu=2...\n")
corr_nu2 <- localCorrel(locs, mesh, Q_nu2)

## --- Projection grid ---
pgrid <- fm_evaluator(
  mesh,
  lattice = fm_evaluator_lattice(
    mesh,
    xlim = bb[1, ],
    ylim = bb[2, ],
    dims = round(500 * rxy / r)
  )
)

grid.df <- data.frame(
  x = rep(pgrid$x, times = length(pgrid$y)),
  y = rep(pgrid$y, each  = length(pgrid$x))
)

## Project correlations
gcorr_nu1 <- as.matrix(fm_evaluate(pgrid, field = corr_nu1))
gcorr_nu2 <- as.matrix(fm_evaluate(pgrid, field = corr_nu2))

make_corr_df <- function(gcorr, grid.df, locs, label) {
  do.call(rbind, lapply(1:ncol(locs), function(l)
    data.frame(grid.df,
               loc = paste(sprintf("%1.1f", locs[l, 1]),
                           sprintf("%1.1f", locs[l, 2]), sep = ", "),
               correlation = gcorr[, l],
               model = label)))
}

corr_df <- rbind(
  make_corr_df(gcorr_nu1, grid.df, locs, "nu = 1 (alpha = 2)"),
  make_corr_df(gcorr_nu2, grid.df, locs, "nu = 2 (alpha = 3)")
)

## --- ggplot helpers (from original) ---
gg.add <- list(
  scale_fill_distiller(type = "div", palette = "RdBu", na.value = "transparent")
)
add.b0 <- list(
  geom_polygon(mapping = aes(x, y),
    data = data.frame(x = pmin(barrier1[, 1], bb[1, 2]),
                      y = pmin(barrier1[, 2], bb[2, 2])),
    colour = "black", fill = gray(0.9, 0.5)),
  geom_polygon(mapping = aes(x, y),
    data = data.frame(x = pmin(barrier2[, 1], bb[1, 2]),
                      y = pmin(barrier2[, 2], bb[2, 2])),
    colour = "black", fill = gray(0.9, 0.5))
)
gg0 <- ggplot() + xlab("") + ylab("") + theme_minimal() + coord_fixed()

## --- Correlation comparison plot ---
cat("Plotting correlation comparison...\n")
p_corr <- gg0 +
  geom_raster(
    data = corr_df[corr_df$correlation > 0.1, ],
    mapping = aes(x = x, y = y, fill = correlation)) +
  facet_grid(model ~ loc) +
  add.b0 + gg.add +
  ggtitle("Correlation comparison: nu=1 vs nu=2")
print(p_corr)

## ============================================================================
## PART 5: Simulate data from the nu = 2 model
## ============================================================================

cat("\n--- Simulating from nu=2 barrier model ---\n")
u_nu2 <- inla.qsample(1, Q_nu2, seed = 1)[, 1]

## Project to grid for visualisation
ugrid_nu2 <- fm_evaluate(pgrid, field = u_nu2)
grid.df$u <- as.vector(ugrid_nu2)

p_sim <- gg0 +
  geom_raster(data = grid.df, aes(x = x, y = y, fill = u)) +
  add.b0 + gg.add +
  ggtitle("Simulated field (nu = 2)")
print(p_sim)

## --- Sample observation locations (outside barriers) ---
n0 <- 500
set.seed(2)
xy0 <- cbind(
  runif(n0, bb[1, 1], bb[1, 2]),
  runif(n0, bb[2, 1], bb[2, 2])
)

ii_outside <- which(sapply(st_intersects(
  x = st_as_sf(data.frame(x = xy0[, 1], y = xy0[, 2]), coords = c("x", "y")),
  y = barriers), length) == 0)

dataset <- data.frame(x = xy0[ii_outside, 1], y = xy0[ii_outside, 2])
n <- nrow(dataset)
cat("Observation locations:", n, "\n")

## Add outcome: field + intercept + noise
sigma_e <- 1
set.seed(3)
dataset$outcome <-
  drop(fm_evaluate(mesh, loc = cbind(dataset$x, dataset$y), field = u_nu2)) +
  10 + rnorm(n, 0.0, sigma_e)

## ============================================================================
## PART 6: Define rgeneric model for INLA fitting
## ============================================================================
##
## The rgeneric model specifies Q(theta) for INLA's internal optimiser.
## theta = c(log_range, log_sigma)
##
## We pre-compute the FEM matrices and sparsity pattern and pass
## them into the model via the environment.
## ============================================================================

## --- Pre-compute the sparsity pattern of Q_nu2 ---
## Use a dummy Q to get the non-zero structure
## (the pattern does not depend on parameter values)
Q_pattern <- build_barrier_Q_nu2(Cd, Cb, G, C_full_diag,
                                  ranges = c(1, 0.1), sigma = 1)
Q_pattern <- forceSymmetric(Q_pattern)

## Extract the graph (lower triangle including diagonal)
## as required by INLA's rgeneric
ii_lower <- which(Q_pattern != 0 & row(as.matrix(Q_pattern)) >= col(as.matrix(Q_pattern)))

## For large meshes the dense row()/col() trick above is prohibitive.
## Use sparse indexing instead:
Q_sym <- as(Q_pattern, "symmetricMatrix")
Q_tC  <- as(Q_sym, "TsparseMatrix")  # triplet form

## Keep lower triangle + diagonal (i >= j, 0-indexed in TsparseMatrix)
keep        <- Q_tC@i >= Q_tC@j
graph_i     <- Q_tC@i[keep] + 1L   # 1-indexed
graph_j     <- Q_tC@j[keep] + 1L

cat("Q(nu=2) graph: ", length(graph_i), "non-zero entries (lower tri)\n")

## --- The rgeneric definition ---
## We pass needed objects via the environment
barrier_nu2_model <- function(
  cmd = c("graph", "Q", "mu", "initial",
          "log.norm.const", "log.prior", "quit"),
  theta = NULL
) {

  ## ---- interpret theta ----
  interpret.theta <- function() {
    log_range <- theta[1L]
    log_sigma <- theta[2L]
    range_d   <- exp(log_range)
    sigma_f   <- exp(log_sigma)
    ## Barrier range is a fixed fraction of domain range
    range_b   <- range_fraction * range_d
    return(list(range_d = range_d, range_b = range_b,
                sigma = sigma_f))
  }

  ## ---- build Q from parameters ----
  build.Q <- function() {
    par <- interpret.theta()
    nu  <- 2
    kappa_d <- sqrt(8 * nu) / par$range_d
    kappa_b <- sqrt(8 * nu) / par$range_b
    tau2    <- 1 / (8 * pi * kappa_d^4 * par$sigma^2)

    L    <- kappa_d^2 * Cd_env + kappa_b^2 * Cb_env + G_env
    Cinv <- Diagonal(n_env, 1 / C_diag_env)

    A <- L %*% Cinv
    Q <- tau2 * A %*% A %*% L
    Q <- (Q + t(Q)) / 2
    return(inla.as.sparse(Q))
  }

  ## ---- commands ----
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
    return(c(0, 0))  # log_range = 0, log_sigma = 0
  }

  log.norm.const <- function() {
    return(numeric(0))  # let INLA compute it
  }

  log.prior <- function() {
    ## PC prior: exponential on range and sigma
    ## P(range < prior.range[1]) = prior.range[2]
    ## P(sigma > prior.sigma[1]) = prior.sigma[2]
    log_range <- theta[1L]
    log_sigma <- theta[2L]
    range_val <- exp(log_range)
    sigma_val <- exp(log_sigma)

    lambda_r <- -log(prior_range[2]) / prior_range[1]
    lambda_s <- -log(prior_sigma[2]) / prior_sigma[1]

    ## log prior on (log_range, log_sigma)
    ## pi(range) = lambda_r * exp(-lambda_r * range)
    ## Jacobian:  d(range)/d(log_range) = range
    lp_range <- log(lambda_r) + log_range - lambda_r * range_val
    lp_sigma <- log(lambda_s) + log_sigma - lambda_s * sigma_val

    return(lp_range + lp_sigma)
  }

  quit <- function() {
    return(invisible())
  }

  ## Dispatch
  val <- do.call(match.arg(cmd), args = list())
  return(val)
}

## --- Create the rgeneric model object ---
## Prepare environment variables that the rgeneric function needs
prior.range   <- c(1, 0.01)   # P(range < 1) = 0.01
prior.sigma   <- c(1, 0.01)   # P(sigma > 1) = 0.01
range_fraction <- 0.1

barrier_rgeneric <- inla.rgeneric.define(
  model          = barrier_nu2_model,
  n              = n_vert,
  ## --- environment variables passed in ---
  Cd_env         = Cd,
  Cb_env         = Cb,
  G_env          = G,
  C_diag_env     = C_full_diag,
  n_env          = n_vert,
  Q_pattern_env  = Q_pattern,
  range_fraction = range_fraction,
  prior_range    = prior.range,
  prior_sigma    = prior.sigma
)

## ============================================================================
## PART 7: Fit the model with inlabru
## ============================================================================

cat("\n--- Fitting the model ---\n")

## For inlabru we need a mapper that links (x,y) -> mesh node weights
## Define the spatial component using the rgeneric model
cmp <- outcome ~ Intercept(1) +
  field(cbind(x, y),
        model = barrier_rgeneric,
        mapper = bru_mapper(mesh))

## Fit
cat("Running bru()... (this may take a few minutes)\n")
result <- bru(
  cmp, dataset, family = "gaussian",
  options = list(
    verbose = FALSE,
    num.threads = "1:1"   # rgeneric is single-threaded
  )
)

cat("Done.\n")

## ============================================================================
## PART 8: Results
## ============================================================================

## --- Fixed effects ---
cat("\n=== Fixed effects ===\n")
print(result$summary.fixed)

## --- Hyperparameters on internal scale ---
cat("\n=== Hyperparameters (internal scale) ===\n")
print(result$summary.hyperpar)

## --- Transform to interpretable scale ---
## theta[1] in rgeneric -> hyperpar[[2]] (first rgeneric param)
## theta[2] in rgeneric -> hyperpar[[3]] (second rgeneric param)
## Precision of Gaussian likelihood -> hyperpar[[1]]

pmarginals <- list(
  data.frame(
    param = "sigma.e",
    inla.tmarginal(
      function(x) exp(-x / 2),
      result$internal.marginals.hyperpar[[1]])),
  data.frame(
    param = "range",
    inla.tmarginal(
      function(x) exp(x),
      result$internal.marginals.hyperpar[[2]])),
  data.frame(
    param = "sigma",
    inla.tmarginal(
      function(x) exp(x),
      result$internal.marginals.hyperpar[[3]]))
)

cat("\n=== Parameter comparison (true vs estimated) ===\n")
comp <- rbind(
  true = c(sigma.e = sigma_e, range = ranges_true[1], sigma = sigma_true),
  sapply(pmarginals, function(m)
    unlist(inla.zmarginal(m[, -1], TRUE))[1:2])
)
print(comp)

## --- Posterior marginals plot ---
p_marg <- ggplot(do.call(rbind, pmarginals)) +
  geom_line(aes(x = x, y = y)) +
  facet_wrap(~param, scales = "free") +
  theme_minimal() +
  ggtitle("Posterior marginals (nu = 2 barrier model)")
print(p_marg)

## --- Fitted field ---
grid.df$u.mean <- as.vector(
  fm_evaluate(pgrid, result$summary.random$field$mean))
grid.df$u.sd <- as.vector(
  fm_evaluate(pgrid, result$summary.random$field$sd))

gInBarrier <- which(sapply(st_intersects(
  x = st_as_sf(grid.df, coords = c("x", "y")),
  y = barriers), length) == 0)

p_mean <- gg0 +
  geom_raster(data = grid.df[!gInBarrier, ],
              aes(x = x, y = y, fill = u.mean)) +
  gg.add +
  ggtitle("Posterior mean of field (nu = 2)")
print(p_mean)

p_sd <- gg0 +
  geom_raster(data = grid.df[!gInBarrier, ],
              aes(x = x, y = y, fill = u.sd)) +
  geom_point(data = dataset, aes(x = x, y = y), size = 0.3) +
  gg.add +
  ggtitle("Posterior SD of field (nu = 2)")
print(p_sd)

cat("\n=== Finished ===\n")
