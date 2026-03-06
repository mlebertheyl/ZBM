
#CORRELATION BETWEEN TWO POINTS
#make a square polygon
local.square.polygon <- function(xlim, ylim){
  # - output is a square
  xlim = range(xlim); ylim = range(ylim)
  corner1 = c(xlim[1], ylim[2])
  corner2 = c(xlim[2], ylim[1])
  poly = Polygon(rbind(corner1, c(corner1[1], corner2[2]), corner2, c(corner2[1], corner1[2]), corner1), hole = FALSE)
  return(SpatialPolygons(list(Polygons(list(poly), ID = runif(1)))))
}

#make a square polygon as sf, given xlim/ylim
local_square_sfc <- function(xlim, ylim) {
  xlim <- range(xlim); ylim <- range(ylim)
  xy <- rbind(
    c(xlim[1], ylim[2]),
    c(xlim[1], ylim[1]),
    c(xlim[2], ylim[1]),
    c(xlim[2], ylim[2]),
    c(xlim[1], ylim[2])  # close ring
  )
  st_sfc(st_polygon(list(xy)))
}

#find local correlation between points
localCorrel <- function(locs, mesh, Q) {
  nl <- nrow(locs)
  ii <- sapply(1:nl, function(i)
    which.min(rowSums(sweep(
      mesh$loc[, 1:ncol(locs)], 2, locs[i, ], "-")^2)))
  b <- matrix(0, nrow(Q), nl)
  for(i in 1:nl)
    b[ii[i], i] <- 1
  cc <- inla.qsolve(Q, b)
  s <- sqrt(diag(inla.qinv(Q)))
  for(i in 1:nl)
    cc[, i] <- cc[, i] / (s * s[ii[i]])
  return(drop(cc))
}

#SIMULATION STUDY
#plot field
local.plot.field = function(field, pal = plasma(50), ...){
  xlim = c(3, 17); ylim = xlim;
  proj = inla.mesh.projector(mesh, xlim = xlim, 
                             ylim = ylim, dims=c(300, 300))
  # - Can project from the mesh onto a 300x300 grid 
  #   for plots
  field.proj = inla.mesh.project(proj, field)
  # - Do the projection
  image.plot(list(x = proj$x, y=proj$y, z = field.proj), 
             xlim = xlim, ylim = ylim, col = pal, ...)  
  # - Use image.plot to get nice colors and legend
}

local.square.polygon_T = function(xlim, ylim){
  # - output is a square
  xlim = range(xlim); ylim = range(ylim)
  corner1 = c(xlim[1], ylim[2])
  corner2 = c(xlim[2], ylim[1])
  poly = Polygon(rbind(corner1, c(corner1[1], corner2[2]), corner2, c(corner2[1], corner1[2]), corner1), hole = TRUE)
  return(poly)
}

#DUGONG EXAMPLE
inla.barrier.fem.plus <- function (mesh, barrier.triangles) 
{
  n <- length(barrier.triangles) #barrier triangles list
  t <- length(mesh$graph$tv[, 1])
  total_triangles <- unlist(barrier.triangles)
  Omega <- list()
  Omega$remaining <- setdiff(1:t, total_triangles)
  for (k in 1:n) {
    Omega[k+1] <- barrier.triangles[k] 
    names(Omega)[k+1] <- paste0("barrier.triangles.", k)
  }
  
  dt.fem.white <- function(mesh, subdomain) {
    Ck <- rep(0, mesh$n)
    for (t in subdomain) {
      px <- mesh$graph$tv[t, ]
      temp <- mesh$loc[px, ]
      p1 <- t(t(temp[1, c(1, 2)]))
      p2 <- t(t(temp[2, c(1, 2)]))
      p3 <- t(t(temp[3, c(1, 2)]))
      Ts <- cbind(p2 - p1, p3 - p1)
      area <- abs(det(Ts)) * 0.5
      for (i in 1:3) {
        Ck[px[i]] <- Ck[px[i]] + area
      }
    }
    return(Ck)
  }
  dt.fem.identity <- function(mesh) {
    len <- length(mesh$graph$tv[, 1])
    index.i <- rep(0, len * 6)
    index.j <- rep(0, len * 6)
    #index.q <- rep(0, len * 6)
    Aij <- rep(0, len * 6)
    counter <- 1
    for (t in 1:len) {
      px <- mesh$graph$tv[t, ]
      temp <- mesh$loc[px, ]
      p1 <- t(t(temp[1, c(1, 2)]))
      p2 <- t(t(temp[2, c(1, 2)]))
      p3 <- t(t(temp[3, c(1, 2)]))
      Ts <- cbind(p2 - p1, p3 - p1)
      twiceArea <- abs(det(Ts))
      for (i in 1:3) {
        index.i[counter] <- px[i]
        index.j[counter] <- px[i]
        #index.q[counter] <- px[i]
        Aij[counter] <- (twiceArea) * 1/12
        counter <- counter + 1
      }
      for (i in 1:2) {
        for (j in (i + 1):3) {
          index.i[counter] <- px[i]
          index.j[counter] <- px[j]
          Aij[counter] <- (twiceArea) * 1/24
          counter <- counter + 1
          index.i[counter] <- px[j]
          index.j[counter] <- px[i]
          Aij[counter] <- (twiceArea) * 1/24
          counter <- counter + 1
        }
      }
    }
    I <- Matrix::sparseMatrix(i = index.i, j = index.j, x = Aij, 
                      dims = c(mesh$n, mesh$n), repr = "T")
    return(I)
  }
  dt.fem.laplace <- function(mesh, subdomain) {
    Nphix <- rbind(c(-1, -1), c(1, 0), c(0, 1))
    len <- length(subdomain)
    index.i <- rep(0, len * 9)
    index.j <- rep(0, len * 9)
    Aij <- rep(0, len * 9)
    counter <- 1
    for (tri in subdomain) {
      px <- mesh$graph$tv[tri, ]
      temp <- mesh$loc[px, ]
      p1 <- t(t(temp[1, c(1, 2)]))
      p2 <- t(t(temp[2, c(1, 2)]))
      p3 <- t(t(temp[3, c(1, 2)]))
      Ts <- cbind(p2 - p1, p3 - p1)
      TTTinv <- solve(t(Ts) %*% Ts)
      area <- abs(det(Ts)) * 0.5
      for (k in 1:3) {
        for (m in 1:3) {
          tmp <- (3 * m + k - 4) * length(subdomain)
          index.i[(tmp + counter)] <- px[k]
          index.j[(tmp + counter)] <- px[m]
          Aij[(tmp + counter)] <- area * Nphix[k, c(1, 
                                                    2)] %*% TTTinv %*% as.matrix(Nphix[m, c(1, 
                                                                                            2)])
        }
      }
      counter <- counter + 1
    }
    Dk <- Matrix::sparseMatrix(i = index.i, j = index.j, x = Aij, 
                       dims = c(mesh$n, mesh$n), repr = "T")
    return(Dk)
  }
  xi <- length(Omega)
  fem <- list()
  fem$I <- dt.fem.identity(mesh)
  fem$D <- list()
  fem$C <- list()
  for (k in 1:xi) {
    fem$D[[k]] <- dt.fem.laplace(mesh, Omega[[k]])
  }
  for (k in 1:xi) {
    fem$C[[k]] <- dt.fem.white(mesh, Omega[[k]])
  }
  fem$hdim <- xi
  
  return(fem)
}

inla.barrier.q <- function (fem, ranges, sigma = 1, envir = NULL) 
{
  if (is.null(ranges)) 
    stop("ranges cannot be NULL")
  if (any(is.na(ranges))) 
    stop("No range can be NA")
  xi <- length(ranges)
  if (xi != length(fem$D)) {
    print("inla.barrier.q has encountered an error. Will stop.")
    stop("Ranges do no correspond to fem")
  }
  if (any(ranges < 0.001)) {
    warning("This hyper parameter value may fail. A very small maximum edge length needed in the mesh.")
  }
  Cdiag <- ranges[1]^2 * fem$C[[1]]
  if (xi > 1) {
    for (k in 2:xi) {
      Cdiag <- Cdiag + ranges[k]^2 * fem$C[[k]]
    }
  }
  N <- length(Cdiag)
  Cinv <- Matrix::sparseMatrix(i = 1:N, j = 1:N, x = 1/Cdiag, dims = c(N, 
                                                               N), repr = "T")
  A <- fem$I
  for (k in 1:xi) {
    A <- A + (ranges[k]^2/8) * fem$D[[k]]
  }
  Q <- inla.as.sparse(t(A) %*% Cinv %*% A * (1/sigma^2)/pi * 
                        2 * 3)
  if (is.environment(envir)) {
    if (!exists("cache.done", envir = envir)) {
      Qx.idx <- which(Q@i <= Q@j)
      assign("Qx.idx", Qx.idx, envir = envir)
      assign("cache.done", TRUE, envir = envir)
    }
    else {
      Qx.idx <- get("Qx.idx", envir = envir)
    }
    return(Q@x[Qx.idx])
  }
  else {
    return(Q)
  }
}

inla.barrier.pcmatern.plus <- function (mesh, fem, barrier.triangles, prior.range, prior.sigma, range.fraction = 0.2) 
{
  if (missing(prior.range)) {
    warning("Arbitrary prior values chosen automatically. This may suffice for a first attempt, \n            but should be changed in any serious analysis.")
    prior.range <- c(diff(range(mesh$loc[, 1]))/5, 0.5)
  }
  if (missing(prior.sigma)) {
    prior.sigma <- c(1, 0.5) 
  }
  stopifnot(inherits(mesh, "inla.mesh"))
  stopifnot(range.fraction > 1e-06)
  
  barrier.rgeneric.model <- function(cmd = c("graph", "Q", 
                                             "mu", "initial", "log.norm.const", "log.prior", "quit"), 
                                     theta = NULL) {
    envir = parent.env(environment())
    prior.sigma <- obj$prior.sigma
    prior.range <- obj$prior.range
    fem <- obj$fem
    inla.barrier.q <- obj$inla.barrier.q
    range.fraction <- obj$range.fraction
    initial <- function(theta) {
      initial.theta <- c()
      if (!is.na(prior.sigma[2])) {
        initial.theta <- c(0, initial.theta)
      }
      if (!is.na(prior.range[2])) {
        initial.theta <- c(initial.theta, 0)
      }
      return(initial.theta)
    }
    log.prior <- function(theta) {
      val <- 0
      if (!is.na(prior.sigma[2])) {
        lambda0 <- -log(prior.sigma[2])/prior.sigma[1]
        val <- val + log(lambda0) - lambda0 * exp(theta[1]) + 
          theta[1]
        theta.ran <- theta[-1]
      }
      else {
        theta.ran <- theta
      }
      if (!is.na(prior.range[2])) {
        lambda1 <- -log(prior.range[2]) * prior.range[1]
        for (logrange in theta.ran) {
          val <- val + log(lambda1) - lambda1 * exp(-logrange) + 
            -logrange
        }
      }
      return(val)
    }
    Q <- function(theta) {
      theta.full <- theta
      if (is.na(prior.sigma[2])) {
        theta.full <- c(log(prior.sigma[1]), theta.full)
      }
      if (is.na(prior.range[2])) {
        theta.full <- c(theta.full, log(prior.range[1]))
      }
      stopifnot(length(theta.full) == 2)
      Q <- inla.barrier.q(fem = fem, ranges = exp(theta.full[2]) * 
                            c(1, range.fraction), sigma = exp(theta.full[1]), 
                          envir = envir) #ENVIR MAKES IT WORK
      return(Q)
    }
    graph <- function(theta) {
      require(methods)
      ntheta <- 2
      theta.full <- (1:ntheta)/3.217233456
      G1 <- inla.barrier.q(fem = fem, ranges = exp(theta.full[2]) * 
                             c(1, range.fraction), sigma = exp(theta.full[1]))
      G1[G1 != 0] <- 1
      theta.full <- (1:ntheta)^2/12.1543534
      G2 <- inla.barrier.q(fem = fem, ranges = exp(theta.full[2]) * 
                             c(1, range.fraction), sigma = exp(theta.full[1]))
      G2[G2 != 0] <- 1
      return(G1 + G2)
    }
    mu <- function(theta) numeric(0)
    log.norm.const <- function(theta) numeric(0)
    quit <- function(theta) invisible()
    val <- do.call(match.arg(cmd), args = list(theta))
    return(val)
  }
  #   barrier.triangles <- unique(barrier.triangles)
  obj <- list()
  obj$prior.sigma <- prior.sigma
  obj$prior.range <- prior.range
  obj$range.fraction <- range.fraction
  obj$inla.barrier.q <- inla.barrier.q
  obj$fem <- fem
  barrier.model <- inla.rgeneric.define(model = barrier.rgeneric.model, 
                                        optimize = TRUE, obj = obj)
  if (!is.na(prior.sigma[2]) && !is.na(prior.range[2])) {
  }
  else {
    warning("Not properly tested, let us know if you have problems.")
  }
  return(barrier.model)
}

local.plot.field.book <- function(field, xlim, ylim, ...){
  if (missing(xlim)) xlim = poly.water@bbox[1, ] 
  if (missing(ylim)) ylim = poly.water@bbox[2, ]
  proj = inla.mesh.projector(mesh, xlim = xlim,
                             ylim = ylim, dims=c(300, 300))
  field.proj = inla.mesh.project(proj, field)
  image.plot(list(x = proj$x, y = proj$y, z = field.proj),
             xlim = xlim, ylim = ylim, ...)
}

model.tbm.plus <- function(mesh = mesh, 
                           fem = fem, 
                           barrier.triangles = barrier.triangles, 
                           prior.range = c(1, 0.5), prior.sigma = c(1, 0.1),
                           range.fraction = range.fraction,
                           range = range,
                           set.inla.seed = set.inla.seed, # make sure is the same as prev. fx if loc.data = T
                           loc.data = loc.data, 
                           sigma.u = 1, sigma.epsilon = 0.2,
                           poly.original = poly.bar.orginal,
                           prior.range.st = c(1, 0.5),    
                           prior.sigma.st = c(1, 0.1),
                           return.list = TRUE) {
  
  # field = TRUE has to be true to start
  tbm <- inla.barrier.pcmatern.plus(mesh, fem, barrier.triangles, 
                                    prior.range, prior.sigma, 
                                    range.fraction)
  # range fraction has to have the same length as barrier triangles
  Q <- inla.rgeneric.q(tbm, "Q", theta = c(log(1), log(range))) #log(1) or log(prior.sigma[1])
  u <- suppressWarnings(inla.qsample(n=1, Q=Q, seed = set.inla.seed))
  u <- u[ ,1]
  
  A.data <- inla.spde.make.A(mesh, loc.data)
  #Q from mydiff.r function
  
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
  
  
  formula <- y ~ 0 + intercept + f(s, model = tbm)
  # - The spatial model component is different from stationary
  # - The rest of the model setup is the same as in the stationary case!
  # - - e.g. the inla(...) call below is the same, 
  #     only this formula is different
  
  
  res.tbm <- inla(formula, data = inla.stack.data(stk),
                  control.predictor = list(A = inla.stack.A(stk)),
                  family = 'gaussian',
                  control.family = list(hyper = list(
                    prec = list(prior = "pc.prec", fixed = FALSE, param = c(0.2,0.5)))),
                  control.mode=list(restart=T, theta=c(3.2, 0.4, 1.6)))
  
  ##barrier model (classic)
  bm <- inla.barrier.pcmatern.plus(mesh, fem, barrier.triangles,
                                   prior.range, prior.sigma, 
                                   range.fraction = c(0.01, 0.01))
  
  formula.bm <- y ~ 0 + intercept + f(s, model = bm)
  
  res.bm <- inla(formula.bm, 
                 data = inla.stack.data(stk),
                 control.predictor = list(A = inla.stack.A(stk)),
                 family = 'gaussian',
                 control.family = list(hyper = list(
                   prec = list(prior = "pc.prec", fixed = FALSE, param = c(0.2,0.5)))),
                 control.mode=list(restart=T, theta=c(3.2, 0.4, 1.6)))
  ##stationary
  model.stat <- inla.spde2.pcmatern(mesh, 
                                    prior.range = c(prior.range.st[1], prior.range.st[2]),
                                    prior.sigma = c(prior.sigma.st[1], prior.sigma.st[2]))
  
  formula.st <- y ~ 0 + intercept + f(s, model=model.stat)
  
  res.stationary <- inla(formula.st, data=inla.stack.data(stk),
                         control.predictor=list(A = inla.stack.A(stk)),
                         family = 'gaussian',
                         control.family = list(hyper = list(prec = list(
                           prior = "pc.prec", fixed = FALSE, 
                           param = c(0.2,0.5)))),
                         control.mode=list(restart=T, theta=c(4,-1.7,0.25)))
  
  if (return.list == TRUE) {
    
    list.field <- list(barrier.model = tbm, Q = Q, sample = u, df = df)
    pos.tbm <- list(res = res.tbm)
    pos.bm <- list(res = res.bm)
    pos.st <- list(res = res.stationary)
    
    return(list(list.field = list.field, pos.tbm = pos.tbm, pos.bm = pos.bm, pos.st = pos.st))
  }
  
}

plot.model.tbm.plus <- 
  function(trans, 
           fr,
           max.frac = 1,
           min.r = min.r,
           poly.bar.orginal = poly.bar.orginal,
           range = range,
           fps = 1,
           set.inla.seed = set.inla.seed,
           col=alpha('grey', 0),
           plot.points = points(loc.data, 
                                pch = 16, 
                                cex = 0.8, 
                                col=alpha('gray', 0)),
           gif.path = "gif/",
           pal.field = turbo(50),
           pal.pos.mean = turbo(50),
           pal.pos.sd = turbo(50),
           pal.pos.q25 = turbo(50),
           pal.pos.q50 = turbo(50),
           pal.pos.q975 = turbo(50),
           
           pal.pos.mean.st = turbo(50),
           pal.pos.sd.st = turbo(50),
           pal.pos.q25.st = turbo(50),
           pal.pos.q50.st = turbo(50),
           pal.pos.q975.st = turbo(50),
           ...
  ){
    dir_out_f <- file.path(tempdir(), "truefield_gif")
    dir.create(dir_out_f, recursive = TRUE)
    
    # t. barrier model
    dir_out_pm.tbm <- file.path(tempdir(), "mean.tbm_gif")
    dir.create(dir_out_pm.tbm, recursive = TRUE)
    
    dir_out_sd.tbm <- file.path(tempdir(), "sd.tbm_gif")
    dir.create(dir_out_sd.tbm, recursive = TRUE)
    
    dir_out_q25.tbm <- file.path(tempdir(), "q25.tbm_gif")
    dir.create(dir_out_q25.tbm, recursive = TRUE)
    
    dir_out_q5.tbm <- file.path(tempdir(), "q5.tbm_gif")
    dir.create(dir_out_q5.tbm, recursive = TRUE)
    
    dir_out_q975.tbm <- file.path(tempdir(), "q975.tbm_gif")
    dir.create(dir_out_q975.tbm, recursive = TRUE)
    
    # barrier model
    dir_out_pm <- file.path(tempdir(), "mean.bm_gif")
    dir.create(dir_out_pm, recursive = TRUE)
    
    dir_out_sd <- file.path(tempdir(), "sd.bm_gif")
    dir.create(dir_out_sd, recursive = TRUE)
    
    dir_out_q25 <- file.path(tempdir(), "q25.bm_gif")
    dir.create(dir_out_q25, recursive = TRUE)
    
    dir_out_q5 <- file.path(tempdir(), "q5.bm_gif")
    dir.create(dir_out_q5, recursive = TRUE)
    
    dir_out_q975 <- file.path(tempdir(), "q975.bm_gif")
    dir.create(dir_out_q975, recursive = TRUE)
    
    # stationary model
    dir_out_s <- file.path(tempdir(), "mean.st_gif")
    dir.create(dir_out_s, recursive = TRUE)
    
    dir_out_st.sd <- file.path(tempdir(), "sd.st_gif")
    dir.create(dir_out_st.sd, recursive = TRUE)
    
    dir_out_st.q25 <- file.path(tempdir(), "q25.st_gif")
    dir.create(dir_out_st.q25, recursive = TRUE)
    
    dir_out_st.q5 <- file.path(tempdir(), "q5.st_gif")
    dir.create(dir_out_st.q5, recursive = TRUE)
    
    dir_out_st.q975 <- file.path(tempdir(), "q975.st_gif")
    dir.create(dir_out_st.q975, recursive = TRUE)
    
    for (r in 1:length(trans)) {
      
      f <- fr[r]
      range.fraction <- c(f, f)
      
      # SPATIAL FIELD, u
      fpp <- file.path(dir_out_f, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$list.field$sample, 
                       main="Spatial true (simulated) field",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.field)
      plot(poly.bar.orginal, add=T, col = col)
      plot.points
      dev.off()
      
      ## TBM
      # POSTERIOR MEAN
      fpp <- file.path(dir_out_pm.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s$mean, 
                       main="Spatial estimate for Transparent Barrier model",
                       sub = paste("range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.mean)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS SD
      fpp <- file.path(dir_out_sd.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s$sd, 
                       main="Spatial sd estimate for Transparent Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.sd)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS QUANTILES
      # 0.025
      fpp <- file.path(dir_out_q25.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s[,4], 
                       main="Spatial 0.025 quantile estimate for Transparent Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q25)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.5
      fpp <- file.path(dir_out_q5.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s[,5], 
                       main="Spatial 0.5 quantile estimate for Transparent Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q50)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.975
      fpp <- file.path(dir_out_q975.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s[,6], 
                       main="Spatial 0.975 quantile estimate for Transparent Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q975)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      ##BM
      fpp <- file.path(dir_out_pm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s$mean, 
                       main="Spatial estimate for Barrier model",
                       sub = paste("range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.mean)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS SD
      fpp <- file.path(dir_out_sd, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s$sd, 
                       main="Spatial sd estimate for Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.sd)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS QUANTILES
      # 0.025
      fpp <- file.path(dir_out_q25, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s[,4], 
                       main="Spatial 0.025 quantile estimate for Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q25)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.5
      fpp <- file.path(dir_out_q5, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s[,5], 
                       main="Spatial 0.5 quantile estimate for Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q50)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.975
      fpp <- file.path(dir_out_q975, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s[,6], 
                       main="Spatial 0.975 quantile estimate for Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q975)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # SPATIAL ESTIMATE WITH STATIONARY MODEL
      fpp <- file.path(dir_out_s, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s$mean,
                       main="Spatial estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.mean.st) 
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS SD st
      fpp <- file.path(dir_out_st.sd, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s$sd, 
                       main="Spatial sd estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.sd.st)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS QUANTILES st
      # 0.025 st
      fpp <- file.path(dir_out_st.q25, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s[,4], 
                       main="Spatial 0.025 estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q25.st)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.5 st
      fpp <- file.path(dir_out_st.q5, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s[,5], 
                       main="Spatial 0.5 quantile estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q50.st)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.975 st
      fpp <- file.path(dir_out_st.q975, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s[,6], 
                       main="Spatial 0.975 quantile estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q975.st)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
    }
    
    ## bm
    # SPATIAL FIELD, u
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_f, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "true.field.gif"))
    
    ## TBM
    # POSTERIOR MEAN
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_pm.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "mean.tbm.gif"))
    
    #POS SD
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_sd.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "sd.tbm.gif"))
    
    #POS QUANTILES
    # 0.025
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q25.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q25.tbm.gif"))
    
    # 0.5
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q5.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q5.tbm.gif"))
    
    # 0.975
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q975.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q975.tbm.gif"))
    
    ## BM
    # POSTERIOR MEAN
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_pm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "mean.bm.gif"))
    
    #POS SD
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_sd, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "sd.bm.gif"))
    
    #POS QUANTILES
    # 0.025
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q25, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q25.bm.gif"))
    
    # 0.5
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q5, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q5.bm.gif"))
    
    # 0.975
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q975, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q975.bm.gif"))
    
    ## st
    # u
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_s, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "mean.st.gif"))
    
    # st sd
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_st.sd, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "sd.st.gif"))
    
    #POS QUANTILES st
    # 0.025
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_st.q25, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q25.st.gif"))
    
    # 0.5
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_st.q5, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q5.st.gif"))
    
    # 0.975
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_st.q975, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q975.st.gif"))
    
    unlink(dir_out_f, recursive = T)
    unlink(dir_out_pm.tbm, recursive = T)
    unlink(dir_out_sd.tbm, recursive = T)
    unlink(dir_out_q25.tbm, recursive = T)
    unlink(dir_out_q5.tbm, recursive = T)
    unlink(dir_out_q975.tbm, recursive = T)
    
    unlink(dir_out_pm, recursive = T)
    unlink(dir_out_sd, recursive = T)
    unlink(dir_out_q25, recursive = T)
    unlink(dir_out_q5, recursive = T)
    unlink(dir_out_q975, recursive = T)
    unlink(dir_out_s, recursive = T)
    unlink(dir_out_st.sd, recursive = T)
    unlink(dir_out_st.q25, recursive = T)
    unlink(dir_out_st.q5, recursive = T)
    unlink(dir_out_st.q975, recursive = T)
  }

plot.model.tbm.plus.l <- 
  function(trans, 
           fr,
           max.frac = 1,
           min.r = min.r,
           poly.bar.orginal = poly.bar.orginal,
           range = range,
           fps = 1,
           set.inla.seed = set.inla.seed,
           col=alpha('grey', 0),
           plot.points = points(loc.data, 
                                pch = 16, 
                                cex = 0.8, 
                                col=alpha('gray', 0)),
           gif.path = "gif/",
           pal.field = turbo(50),
           pal.pos.mean = turbo(50),
           pal.pos.sd = turbo(50),
           pal.pos.q25 = turbo(50),
           pal.pos.q50 = turbo(50),
           pal.pos.q975 = turbo(50),
           
           pal.pos.mean.st = turbo(50),
           pal.pos.sd.st = turbo(50),
           pal.pos.q25.st = turbo(50),
           pal.pos.q50.st = turbo(50),
           pal.pos.q975.st = turbo(50),
           ...
  ){
    dir_out_f <- file.path(tempdir(), "truefield_gif")
    dir.create(dir_out_f, recursive = TRUE)
    
    # t. barrier model
    dir_out_pm.tbm <- file.path(tempdir(), "mean.tbm_gif")
    dir.create(dir_out_pm.tbm, recursive = TRUE)
    
    dir_out_sd.tbm <- file.path(tempdir(), "sd.tbm_gif")
    dir.create(dir_out_sd.tbm, recursive = TRUE)
    
    dir_out_q25.tbm <- file.path(tempdir(), "q25.tbm_gif")
    dir.create(dir_out_q25.tbm, recursive = TRUE)
    
    dir_out_q5.tbm <- file.path(tempdir(), "q5.tbm_gif")
    dir.create(dir_out_q5.tbm, recursive = TRUE)
    
    dir_out_q975.tbm <- file.path(tempdir(), "q975.tbm_gif")
    dir.create(dir_out_q975.tbm, recursive = TRUE)
    
    # barrier model
    dir_out_pm <- file.path(tempdir(), "mean.bm_gif")
    dir.create(dir_out_pm, recursive = TRUE)
    
    dir_out_sd <- file.path(tempdir(), "sd.bm_gif")
    dir.create(dir_out_sd, recursive = TRUE)
    
    dir_out_q25 <- file.path(tempdir(), "q25.bm_gif")
    dir.create(dir_out_q25, recursive = TRUE)
    
    dir_out_q5 <- file.path(tempdir(), "q5.bm_gif")
    dir.create(dir_out_q5, recursive = TRUE)
    
    dir_out_q975 <- file.path(tempdir(), "q975.bm_gif")
    dir.create(dir_out_q975, recursive = TRUE)
    
    # stationary model
    dir_out_s <- file.path(tempdir(), "mean.st_gif")
    dir.create(dir_out_s, recursive = TRUE)
    
    dir_out_st.sd <- file.path(tempdir(), "sd.st_gif")
    dir.create(dir_out_st.sd, recursive = TRUE)
    
    dir_out_st.q25 <- file.path(tempdir(), "q25.st_gif")
    dir.create(dir_out_st.q25, recursive = TRUE)
    
    dir_out_st.q5 <- file.path(tempdir(), "q5.st_gif")
    dir.create(dir_out_st.q5, recursive = TRUE)
    
    dir_out_st.q975 <- file.path(tempdir(), "q975.st_gif")
    dir.create(dir_out_st.q975, recursive = TRUE)
    
    for (r in 1:length(trans)) {
      f <- fr[r]
      range.fraction <- c(0.01, f)
      
      # SPATIAL FIELD, u
      fpp <- file.path(dir_out_f, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$list.field$sample, 
                       main="Spatial true (simulated) field",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.field)
      plot(poly.bar.orginal, add=T, col = col)
      plot.points
      dev.off()
      
      ## TBM
      # POSTERIOR MEAN
      fpp <- file.path(dir_out_pm.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s$mean, 
                       main="Spatial estimate for Transparent Barrier model",
                       sub = paste("range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.mean)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS SD
      fpp <- file.path(dir_out_sd.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s$sd, 
                       main="Spatial sd estimate for Transparent Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.sd)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS QUANTILES
      # 0.025
      fpp <- file.path(dir_out_q25.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s[,4], 
                       main="Spatial 0.025 quantile estimate for Transparent Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q25)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.5
      fpp <- file.path(dir_out_q5.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s[,5], 
                       main="Spatial 0.5 quantile estimate for Transparent Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q50)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.975
      fpp <- file.path(dir_out_q975.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s[,6], 
                       main="Spatial 0.975 quantile estimate for Transparent Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q975)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      ##BM
      fpp <- file.path(dir_out_pm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s$mean, 
                       main="Spatial estimate for Barrier model",
                       sub = paste("range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.mean)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS SD
      fpp <- file.path(dir_out_sd, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s$sd, 
                       main="Spatial sd estimate for Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.sd)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS QUANTILES
      # 0.025
      fpp <- file.path(dir_out_q25, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s[,4], 
                       main="Spatial 0.025 quantile estimate for Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q25)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.5
      fpp <- file.path(dir_out_q5, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s[,5], 
                       main="Spatial 0.5 quantile estimate for Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q50)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.975
      fpp <- file.path(dir_out_q975, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s[,6], 
                       main="Spatial 0.975 quantile estimate for Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q975)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # SPATIAL ESTIMATE WITH STATIONARY MODEL
      fpp <- file.path(dir_out_s, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s$mean,
                       main="Spatial estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.mean.st) 
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS SD st
      fpp <- file.path(dir_out_st.sd, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s$sd, 
                       main="Spatial sd estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.sd.st)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS QUANTILES st
      # 0.025 st
      fpp <- file.path(dir_out_st.q25, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s[,4], 
                       main="Spatial 0.025 estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q25.st)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.5 st
      fpp <- file.path(dir_out_st.q5, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s[,5], 
                       main="Spatial 0.5 quantile estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q50.st)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.975 st
      fpp <- file.path(dir_out_st.q975, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s[,6], 
                       main="Spatial 0.975 quantile estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q975.st)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
    }
    
    ## bm
    # SPATIAL FIELD, u
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_f, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "true.field.gif"))
    
    ## TBM
    # POSTERIOR MEAN
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_pm.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "mean.tbm.gif"))
    
    #POS SD
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_sd.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "sd.tbm.gif"))
    
    #POS QUANTILES
    # 0.025
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q25.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q25.tbm.gif"))
    
    # 0.5
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q5.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q5.tbm.gif"))
    
    # 0.975
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q975.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q975.tbm.gif"))
    
    ## BM
    # POSTERIOR MEAN
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_pm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "mean.bm.gif"))
    
    #POS SD
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_sd, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "sd.bm.gif"))
    
    #POS QUANTILES
    # 0.025
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q25, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q25.bm.gif"))
    
    # 0.5
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q5, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q5.bm.gif"))
    
    # 0.975
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q975, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q975.bm.gif"))
    
    ## st
    # u
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_s, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "mean.st.gif"))
    
    # st sd
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_st.sd, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "sd.st.gif"))
    
    #POS QUANTILES st
    # 0.025
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_st.q25, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q25.st.gif"))
    
    # 0.5
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_st.q5, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q5.st.gif"))
    
    # 0.975
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_st.q975, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q975.st.gif"))
    
    unlink(dir_out_f, recursive = T)
    unlink(dir_out_pm.tbm, recursive = T)
    unlink(dir_out_sd.tbm, recursive = T)
    unlink(dir_out_q25.tbm, recursive = T)
    unlink(dir_out_q5.tbm, recursive = T)
    unlink(dir_out_q975.tbm, recursive = T)
    
    unlink(dir_out_pm, recursive = T)
    unlink(dir_out_sd, recursive = T)
    unlink(dir_out_q25, recursive = T)
    unlink(dir_out_q5, recursive = T)
    unlink(dir_out_q975, recursive = T)
    unlink(dir_out_s, recursive = T)
    unlink(dir_out_st.sd, recursive = T)
    unlink(dir_out_st.q25, recursive = T)
    unlink(dir_out_st.q5, recursive = T)
    unlink(dir_out_st.q975, recursive = T)
  }

plot.model.tbm.plus.l.z <- 
  function(trans, 
           fr,
           max.frac = 1,
           min.r = min.r,
           poly.bar.orginal = poly.bar.orginal,
           range = range,
           fps = 1,
           zlim.sd = zlim.sd,
           zlim.mean = zlim.mean,
           set.inla.seed = set.inla.seed,
           col=alpha('grey', 0),
           plot.points = points(loc.data, 
                                pch = 16, 
                                cex = 0.8, 
                                col=alpha('gray', 0)),
           gif.path = "gif/",
           pal.field = turbo(50),
           pal.pos.mean = turbo(50),
           pal.pos.sd = turbo(50),
           pal.pos.q25 = turbo(50),
           pal.pos.q50 = turbo(50),
           pal.pos.q975 = turbo(50),
           
           pal.pos.mean.st = turbo(50),
           pal.pos.sd.st = turbo(50),
           pal.pos.q25.st = turbo(50),
           pal.pos.q50.st = turbo(50),
           pal.pos.q975.st = turbo(50),
           ...
  ){
    dir_out_f <- file.path(tempdir(), "truefield_gif")
    dir.create(dir_out_f, recursive = TRUE)
    
    # t. barrier model
    dir_out_pm.tbm <- file.path(tempdir(), "mean.tbm_gif")
    dir.create(dir_out_pm.tbm, recursive = TRUE)
    
    dir_out_sd.tbm <- file.path(tempdir(), "sd.tbm_gif")
    dir.create(dir_out_sd.tbm, recursive = TRUE)
    
    dir_out_q25.tbm <- file.path(tempdir(), "q25.tbm_gif")
    dir.create(dir_out_q25.tbm, recursive = TRUE)
    
    dir_out_q5.tbm <- file.path(tempdir(), "q5.tbm_gif")
    dir.create(dir_out_q5.tbm, recursive = TRUE)
    
    dir_out_q975.tbm <- file.path(tempdir(), "q975.tbm_gif")
    dir.create(dir_out_q975.tbm, recursive = TRUE)
    
    # barrier model
    dir_out_pm <- file.path(tempdir(), "mean.bm_gif")
    dir.create(dir_out_pm, recursive = TRUE)
    
    dir_out_sd <- file.path(tempdir(), "sd.bm_gif")
    dir.create(dir_out_sd, recursive = TRUE)
    
    dir_out_q25 <- file.path(tempdir(), "q25.bm_gif")
    dir.create(dir_out_q25, recursive = TRUE)
    
    dir_out_q5 <- file.path(tempdir(), "q5.bm_gif")
    dir.create(dir_out_q5, recursive = TRUE)
    
    dir_out_q975 <- file.path(tempdir(), "q975.bm_gif")
    dir.create(dir_out_q975, recursive = TRUE)
    
    # stationary model
    dir_out_s <- file.path(tempdir(), "mean.st_gif")
    dir.create(dir_out_s, recursive = TRUE)
    
    dir_out_st.sd <- file.path(tempdir(), "sd.st_gif")
    dir.create(dir_out_st.sd, recursive = TRUE)
    
    dir_out_st.q25 <- file.path(tempdir(), "q25.st_gif")
    dir.create(dir_out_st.q25, recursive = TRUE)
    
    dir_out_st.q5 <- file.path(tempdir(), "q5.st_gif")
    dir.create(dir_out_st.q5, recursive = TRUE)
    
    dir_out_st.q975 <- file.path(tempdir(), "q975.st_gif")
    dir.create(dir_out_st.q975, recursive = TRUE)
    
    for (r in 1:length(trans)) {
      zlim.mean <- zlim.mean
      zlim.sd <- zlim.sd
      f <- fr[r]
      range.fraction <- c(0.01, f)
      
      # SPATIAL FIELD, u
      fpp <- file.path(dir_out_f, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$list.field$sample, 
                       main="Spatial true (simulated) field",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.field)
      plot(poly.bar.orginal, add=T, col = col)
      plot.points
      dev.off()
      
      ## TBM
      # POSTERIOR MEAN
      fpp <- file.path(dir_out_pm.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s$mean, 
                       main="Spatial estimate for Transparent Barrier model",
                       sub = paste("range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.mean,
                       zlim = zlim.mean)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS SD
      fpp <- file.path(dir_out_sd.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s$sd, 
                       main="Spatial sd estimate for Transparent Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.sd,
                       zlim = zlim.sd)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS QUANTILES
      # 0.025
      fpp <- file.path(dir_out_q25.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s[,4], 
                       main="Spatial 0.025 quantile estimate for Transparent Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q25)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.5
      fpp <- file.path(dir_out_q5.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s[,5], 
                       main="Spatial 0.5 quantile estimate for Transparent Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q50)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.975
      fpp <- file.path(dir_out_q975.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s[,6], 
                       main="Spatial 0.975 quantile estimate for Transparent Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q975)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      ##BM
      fpp <- file.path(dir_out_pm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s$mean, 
                       main="Spatial estimate for Barrier model",
                       sub = paste("range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.mean,
                       zlim = zlim.mean)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS SD
      fpp <- file.path(dir_out_sd, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s$sd, 
                       main="Spatial sd estimate for Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.sd,
                       zlim = zlim.sd)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS QUANTILES
      # 0.025
      fpp <- file.path(dir_out_q25, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s[,4], 
                       main="Spatial 0.025 quantile estimate for Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q25)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.5
      fpp <- file.path(dir_out_q5, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s[,5], 
                       main="Spatial 0.5 quantile estimate for Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q50)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.975
      fpp <- file.path(dir_out_q975, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s[,6], 
                       main="Spatial 0.975 quantile estimate for Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q975)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # SPATIAL ESTIMATE WITH STATIONARY MODEL
      fpp <- file.path(dir_out_s, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s$mean,
                       main="Spatial estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.mean.st,
                       zlim = zlim.mean) 
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS SD st
      fpp <- file.path(dir_out_st.sd, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s$sd, 
                       main="Spatial sd estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.sd.st,
                       zlim = zlim.sd)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS QUANTILES st
      # 0.025 st
      fpp <- file.path(dir_out_st.q25, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s[,4], 
                       main="Spatial 0.025 estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q25.st)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.5 st
      fpp <- file.path(dir_out_st.q5, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s[,5], 
                       main="Spatial 0.5 quantile estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q50.st)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.975 st
      fpp <- file.path(dir_out_st.q975, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s[,6], 
                       main="Spatial 0.975 quantile estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       axes = F, pal = pal.pos.q975.st)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
    }
    
    ## bm
    # SPATIAL FIELD, u
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_f, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "true.field.gif"))
    
    ## TBM
    # POSTERIOR MEAN
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_pm.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "mean.tbm.gif"))
    
    #POS SD
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_sd.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "sd.tbm.gif"))
    
    #POS QUANTILES
    # 0.025
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q25.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q25.tbm.gif"))
    
    # 0.5
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q5.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q5.tbm.gif"))
    
    # 0.975
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q975.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q975.tbm.gif"))
    
    ## BM
    # POSTERIOR MEAN
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_pm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "mean.bm.gif"))
    
    #POS SD
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_sd, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "sd.bm.gif"))
    
    #POS QUANTILES
    # 0.025
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q25, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q25.bm.gif"))
    
    # 0.5
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q5, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q5.bm.gif"))
    
    # 0.975
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q975, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q975.bm.gif"))
    
    ## st
    # u
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_s, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "mean.st.gif"))
    
    # st sd
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_st.sd, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "sd.st.gif"))
    
    #POS QUANTILES st
    # 0.025
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_st.q25, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q25.st.gif"))
    
    # 0.5
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_st.q5, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q5.st.gif"))
    
    # 0.975
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_st.q975, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q975.st.gif"))
    
    unlink(dir_out_f, recursive = T)
    unlink(dir_out_pm.tbm, recursive = T)
    unlink(dir_out_sd.tbm, recursive = T)
    unlink(dir_out_q25.tbm, recursive = T)
    unlink(dir_out_q5.tbm, recursive = T)
    unlink(dir_out_q975.tbm, recursive = T)
    
    unlink(dir_out_pm, recursive = T)
    unlink(dir_out_sd, recursive = T)
    unlink(dir_out_q25, recursive = T)
    unlink(dir_out_q5, recursive = T)
    unlink(dir_out_q975, recursive = T)
    unlink(dir_out_s, recursive = T)
    unlink(dir_out_st.sd, recursive = T)
    unlink(dir_out_st.q25, recursive = T)
    unlink(dir_out_st.q5, recursive = T)
    unlink(dir_out_st.q975, recursive = T)
  }

plot.model.tbm.plus.r <- 
  function(trans, 
           fr,
           max.frac = 1,
           min.r = min.r,
           poly.bar.orginal = poly.bar.orginal,
           range = range,
           fps = 1,
           set.inla.seed = set.inla.seed,
           col=alpha('grey', 0),
           plot.points = points(loc.data, 
                                pch = 16, 
                                cex = 0.8, 
                                col=alpha('gray', 0)),
           gif.path = "gif/",
           pal.field = turbo(50),
           pal.pos.mean = turbo(50),
           pal.pos.sd = turbo(50),
           pal.pos.q25 = turbo(50),
           pal.pos.q50 = turbo(50),
           pal.pos.q975 = turbo(50),
           
           pal.pos.mean.st = turbo(50),
           pal.pos.sd.st = turbo(50),
           pal.pos.q25.st = turbo(50),
           pal.pos.q50.st = turbo(50),
           pal.pos.q975.st = turbo(50),
           ...
  ){
    dir_out_f <- file.path(tempdir(), "truefield_gif")
    dir.create(dir_out_f, recursive = TRUE)
    
    # t. barrier model
    dir_out_pm.tbm <- file.path(tempdir(), "mean.tbm_gif")
    dir.create(dir_out_pm.tbm, recursive = TRUE)
    
    dir_out_sd.tbm <- file.path(tempdir(), "sd.tbm_gif")
    dir.create(dir_out_sd.tbm, recursive = TRUE)
    
    dir_out_q25.tbm <- file.path(tempdir(), "q25.tbm_gif")
    dir.create(dir_out_q25.tbm, recursive = TRUE)
    
    dir_out_q5.tbm <- file.path(tempdir(), "q5.tbm_gif")
    dir.create(dir_out_q5.tbm, recursive = TRUE)
    
    dir_out_q975.tbm <- file.path(tempdir(), "q975.tbm_gif")
    dir.create(dir_out_q975.tbm, recursive = TRUE)
    
    # barrier model
    dir_out_pm <- file.path(tempdir(), "mean.bm_gif")
    dir.create(dir_out_pm, recursive = TRUE)
    
    dir_out_sd <- file.path(tempdir(), "sd.bm_gif")
    dir.create(dir_out_sd, recursive = TRUE)
    
    dir_out_q25 <- file.path(tempdir(), "q25.bm_gif")
    dir.create(dir_out_q25, recursive = TRUE)
    
    dir_out_q5 <- file.path(tempdir(), "q5.bm_gif")
    dir.create(dir_out_q5, recursive = TRUE)
    
    dir_out_q975 <- file.path(tempdir(), "q975.bm_gif")
    dir.create(dir_out_q975, recursive = TRUE)
    
    # stationary model
    dir_out_s <- file.path(tempdir(), "mean.st_gif")
    dir.create(dir_out_s, recursive = TRUE)
    
    dir_out_st.sd <- file.path(tempdir(), "sd.st_gif")
    dir.create(dir_out_st.sd, recursive = TRUE)
    
    dir_out_st.q25 <- file.path(tempdir(), "q25.st_gif")
    dir.create(dir_out_st.q25, recursive = TRUE)
    
    dir_out_st.q5 <- file.path(tempdir(), "q5.st_gif")
    dir.create(dir_out_st.q5, recursive = TRUE)
    
    dir_out_st.q975 <- file.path(tempdir(), "q975.st_gif")
    dir.create(dir_out_st.q975, recursive = TRUE)
    
    for (r in 1:length(trans)) {
      
      f <- fr[r]
      range.fraction <- c(f, 0.01)
      
      # SPATIAL FIELD, u
      fpp <- file.path(dir_out_f, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$list.field$sample, 
                       main="Spatial true (simulated) field",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.field)
      plot(poly.bar.orginal, add=T, col = col)
      plot.points
      dev.off()
      
      ## TBM
      # POSTERIOR MEAN
      fpp <- file.path(dir_out_pm.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s$mean, 
                       main="Spatial estimate for Transparent Barrier model",
                       sub = paste("range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.mean)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS SD
      fpp <- file.path(dir_out_sd.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s$sd, 
                       main="Spatial sd estimate for Transparent Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.sd)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS QUANTILES
      # 0.025
      fpp <- file.path(dir_out_q25.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s[,4], 
                       main="Spatial 0.025 quantile estimate for Transparent Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q25)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.5
      fpp <- file.path(dir_out_q5.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s[,5], 
                       main="Spatial 0.5 quantile estimate for Transparent Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q50)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.975
      fpp <- file.path(dir_out_q975.tbm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.tbm$res$summary.random$s[,6], 
                       main="Spatial 0.975 quantile estimate for Transparent Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q975)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      ##BM
      fpp <- file.path(dir_out_pm, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s$mean, 
                       main="Spatial estimate for Barrier model",
                       sub = paste("range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.mean)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS SD
      fpp <- file.path(dir_out_sd, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s$sd, 
                       main="Spatial sd estimate for Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.sd)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS QUANTILES
      # 0.025
      fpp <- file.path(dir_out_q25, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s[,4], 
                       main="Spatial 0.025 quantile estimate for Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q25)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.5
      fpp <- file.path(dir_out_q5, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s[,5], 
                       main="Spatial 0.5 quantile estimate for Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q50)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.975
      fpp <- file.path(dir_out_q975, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.bm$res$summary.random$s[,6], 
                       main="Spatial 0.975 quantile estimate for Barrier model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q975)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # SPATIAL ESTIMATE WITH STATIONARY MODEL
      fpp <- file.path(dir_out_s, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s$mean,
                       main="Spatial estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.mean.st) 
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS SD st
      fpp <- file.path(dir_out_st.sd, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s$sd, 
                       main="Spatial sd estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.sd.st)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      #POS QUANTILES st
      # 0.025 st
      fpp <- file.path(dir_out_st.q25, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s[,4], 
                       main="Spatial 0.025 estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q25.st)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.5 st
      fpp <- file.path(dir_out_st.q5, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s[,5], 
                       main="Spatial 0.5 quantile estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q50.st)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
      
      # 0.975 st
      fpp <- file.path(dir_out_st.q975, paste0(f, ".png"))
      png(fpp)
      
      local.plot.field(trans[[r]]$pos.st$res$summary.random$s[,6], 
                       main="Spatial 0.975 quantile estimate with the stationary model",
                       sub = paste("Barrier Model, range.fraction = c(", 
                                   range.fraction[1], ", ", range.fraction[2], ")"),
                       pal = pal.pos.q975.st)
      plot(poly.bar.orginal, add=T, col = col)
      dev.off()
    }
    
    ## bm
    # SPATIAL FIELD, u
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_f, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "true.field.gif"))
    
    ## TBM
    # POSTERIOR MEAN
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_pm.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "mean.tbm.gif"))
    
    #POS SD
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_sd.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "sd.tbm.gif"))
    
    #POS QUANTILES
    # 0.025
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q25.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q25.tbm.gif"))
    
    # 0.5
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q5.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q5.tbm.gif"))
    
    # 0.975
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q975.tbm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q975.tbm.gif"))
    
    ## BM
    # POSTERIOR MEAN
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_pm, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "mean.bm.gif"))
    
    #POS SD
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_sd, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "sd.bm.gif"))
    
    #POS QUANTILES
    # 0.025
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q25, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q25.bm.gif"))
    
    # 0.5
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q5, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q5.bm.gif"))
    
    # 0.975
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_q975, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q975.bm.gif"))
    
    ## st
    # u
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_s, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "mean.st.gif"))
    
    # st sd
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_st.sd, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "sd.st.gif"))
    
    #POS QUANTILES st
    # 0.025
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_st.q25, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q25.st.gif"))
    
    # 0.5
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_st.q5, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q5.st.gif"))
    
    # 0.975
    image_write(image = image_animate(
      image_join(
        lapply(list.files(dir_out_st.q975, full.names = TRUE), image_read)), 
      fps = fps), 
      path = paste0(gif.path, "q975.st.gif"))
    
    unlink(dir_out_f, recursive = T)
    unlink(dir_out_pm.tbm, recursive = T)
    unlink(dir_out_sd.tbm, recursive = T)
    unlink(dir_out_q25.tbm, recursive = T)
    unlink(dir_out_q5.tbm, recursive = T)
    unlink(dir_out_q975.tbm, recursive = T)
    
    unlink(dir_out_pm, recursive = T)
    unlink(dir_out_sd, recursive = T)
    unlink(dir_out_q25, recursive = T)
    unlink(dir_out_q5, recursive = T)
    unlink(dir_out_q975, recursive = T)
    unlink(dir_out_s, recursive = T)
    unlink(dir_out_st.sd, recursive = T)
    unlink(dir_out_st.q25, recursive = T)
    unlink(dir_out_st.q5, recursive = T)
    unlink(dir_out_st.q975, recursive = T)
  }

inla.spde.make.A_ <- function (mesh = NULL, loc = NULL, index = NULL, group = NULL, 
          repl = 1L, n.spde = NULL, n.group = NULL, n.repl = NULL, 
          group.mesh = NULL, weights = NULL, A.loc = NULL, A.group = NULL, 
          group.index = NULL, block = NULL, n.block = NULL, block.rescale = c("none", 
                                                                              "count", "weights", "sum"), ...) 
{
  if ("n.mesh" %in% names(list(...))) {
    warning("'n.mesh' is deprecated, use 'n.spde' instead.")
    n.spde <- list(...)$n.mesh
  }
  if ("group.method" %in% names(list(...))) {
    group.method <- match.arg(list(...)$group.method, c("nearest", 
                                                        "S0", "S1"))
    warning(paste("'group.method=", group.method, "' is deprecated.  Specify 'degree=", 
                  switch(group.method, nearest = "0", S0 = "0", S1 = "1"), 
                  "' in inla.mesh.1d() instead.", sep = ""))
  }
  if (is.null(mesh)) {
    if (is.null(A.loc) && is.null(n.spde)) {
      stop("At least one of 'mesh', 'n.spde', and 'A.loc' must be specified.")
    }
    if (!is.null(A.loc)) {
      n.spde <- ncol(A.loc)
    }
  }
  else if (inherits(mesh, "inla.spde")) {
    spde <- mesh
    mesh <- spde$mesh
    inla.require.inherits(spde$mesh, c("inla.mesh", "inla.mesh.1d"), 
                          "'spde$mesh'")
    n.spde <- spde$n.spde
  }
  else {
    inla.require.inherits(mesh, c("inla.mesh", "inla.mesh.1d"), 
                          "'mesh'")
    if (inherits(mesh, "inla.mesh.1d")) {
      n.spde <- mesh$m
    }
    else {
      n.spde <- mesh$n
    }
  }
  if (!is.null(group.mesh)) {
    inla.require.inherits(group.mesh, "inla.mesh.1d", "'mesh'")
  }
  n.group <- ifelse(!is.null(n.group), n.group, ifelse(!is.null(A.group), 
                                                       nrow(A.group), ifelse(!is.null(group.mesh), group.mesh$m, 
                                                                             max(1, ifelse(is.null(group), 1, ifelse(length(group) == 
                                                                                                                       0, 1, max(group)))))))
  n.repl <- ifelse(!is.null(n.repl), n.repl, max(1, ifelse(is.null(repl), 
                                                           1, ifelse(length(repl) == 0, 1, max(repl)))))
  if (is.null(loc)) {
    if (is.null(A.loc)) {
      A.loc <- Diagonal(n.spde, 1)
    }
  }
  else {
    if (is.null(mesh)) {
      stop("'loc' specified but 'mesh' is NULL.")
    }
    if (inherits(loc, "SpatialPoints") || inherits(loc, "SpatialPointsDataFrame")) {
      loc <- inla.spTransform(coordinates(loc), inla.sp_get_crs(loc), 
                              mesh$crs, passthrough = TRUE)
    }
    A.loc <- inla.mesh.project(mesh, loc = loc)$A
  }
  if (is.null(index)) {
    index <- seq_len(nrow(A.loc))
  }
  if (is.null(n.block)) {
    n.block <- ifelse(is.null(block), length(index), max(block))
  }
  block.rescale <- match.arg(block.rescale)
  if (!is.null(A.group)) {
    if (!is.null(group) || !is.null(group.mesh)) {
      warning("'A.group' has been specified; ignoring non-NULL 'group' or 'group.mesh'.")
    }
  }
  else if (!is.null(group.mesh)) {
    if (is.null(group)) {
      group <- rep(group.mesh$mid[1], length(index))
    }
  }
  else if (is.null(group)) {
    group <- rep(1L, length(index))
  }
  else if (length(group) == 1) {
    group <- rep(group, length(index))
  }
  if (is.null(group.index)) {
    group.index <- seq_len(length(group))
  }
  if (length(group.index) != length(index)) {
    stop(paste("length(group.index) != length(index): ", 
               length(group.index), " != ", length(index), sep = ""))
  }
  if (!is.null(group.mesh) && is.null(A.group)) {
    A.group <- inla.mesh.1d.A(group.mesh, loc = group)
  }
  if (is.null(repl)) {
    repl <- rep(1, length(index))
  }
  else if (length(repl) == 1) {
    repl <- rep(repl, length(index))
  }
  else if (length(repl) != length(index)) {
    stop(paste("length(repl) != length(index): ", length(repl), 
               " != ", length(index), sep = ""))
  }
  if (length(index) > 0L) {
    A.loc <- inla.as.dgTMatrix(A.loc[index, , drop = FALSE])
    if (length(A.loc@i) > 0L) {
      if (is.null(weights)) {
        weights <- rep(1, length(index))
      }
      else if (length(weights) == 1L) {
        weights <- rep(weights[1], length(index))
      }
      if (!is.null(block)) {
        block.weights <- weights
        weights <- rep(1, length(index))
      }
      if (!is.null(A.group)) {
        A.group <- inla.as.dgTMatrix(A.group[group.index, 
                                             , drop = FALSE])
        A <- (inla.row.kron(A.group, A.loc, repl = repl, 
                            n.repl = n.repl, weights = weights))
      }
      else {
        i <- 1L + A.loc@i
        group.i <- group[group.index[i]]
        repl.i <- repl[i]
        weights.i <- weights[i]
        A <- (sparseMatrix(i = i, j = (1L + A.loc@j + 
                                         n.spde * (group.i - 1L) + n.spde * n.group * 
                                         (repl.i - 1L)), x = weights.i * A.loc@x, dims = (c(length(index), 
                                                                                            n.spde * n.group * n.repl))))
      }
      if (!is.null(block)) {
        A <- (inla.spde.make.block.A(A = A, block = block, 
                                     n.block = n.block, weights = block.weights, 
                                     rescale = block.rescale))
      }
    }
    else {
      A <- (sparseMatrix(i = integer(0), j = integer(0), 
                         x = numeric(0), dims = c(n.block, n.spde * n.group * 
                                                    n.repl)))
    }
  }
  else {
    A <- (sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), 
                       dims = c(0L, n.spde * n.group * n.repl)))
  }
  return(A)
}

  #Error in inla.require.inherits(mesh, c("inla.mesh", "inla.mesh.1d"), "'mesh'") : 
  #could not find function "inla.require.inherits"
