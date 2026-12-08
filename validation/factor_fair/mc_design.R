# Fixed designs for the two-factor Monte Carlo. R indices 1:H+1 represent horizons 0:H.
factor_mc_names <- sprintf("series%02d", 1:12)
factor_mc_shocks <- c("observed", "latent1", "latent2")
factor_mc_signs <- c("positive", "negative")
factor_mc_designs <- c("symmetric", "asymmetric")
factor_mc_targets <- data.frame(
  series = factor_mc_names[c(1, 1, 2, 3, 4)],
  shock = c("observed", "latent1", "latent2", "observed", "latent1"),
  horizon = c(3L, 0L, 0L, 3L, 3L),
  role = c("primary_observed", "latent1_impact", "latent2_impact", "mixed_measurement", "cross_lag"))

factor_mc_truth <- function(design) {
  stopifnot(design %in% factor_mc_designs)
  H <- 12L
  loadings <- rbind(c(1,0), c(0,1), c(.90,.45), c(-.35,1), c(.80,-.40), c(.20,.85),
                    c(-.75,.55), c(.55,.55), c(1.10,-.30), c(-.20,-.70), c(.45,-.90), c(.75,.15))
  rownames(loadings) <- factor_mc_names
  alpha <- c(.15,-.10,.25,-.20,0,.10,-.15,.20,-.25,.05,.15,-.10)
  sd_noise <- c(.35,.35,.38,.40,.32,.45,.40,.35,.42,.38,.45,.34)
  curve <- function(h, a, b, c) a * exp(-.5 * ((h-b)/c)^2)
  paths <- array(0, dim = c(2,3,2,H+1L),
                 dimnames = list(c("factor1","factor2"),factor_mc_shocks,factor_mc_signs,0:H))
  paths[1,1,1,] <- curve(0:H,.85,3,1.4)
  paths[2,1,1,] <- curve(0:H,-.45,5,1.3)
  paths[,2:3,1,1] <- rbind(c(1,0), c(.2,.9))
  paths[1,2,1,-1] <- curve(1:H,.12,1.5,.95)
  paths[2,2,1,-1] <- curve(1:H,.10,3,1)
  paths[1,3,1,-1] <- curve(1:H,-.12,2.5,.95)
  paths[2,3,1,-1] <- curve(1:H,.10,1.25,.9)
  paths[,,2,] <- paths[,,1,]
  if (design == "asymmetric") {
    paths[1,1,2,] <- curve(0:H,.35,5,1.3)
    paths[2,1,2,] <- curve(0:H,-.85,3,1.35)
    paths[,2:3,2,1] <- rbind(c(.6,0), c(-.18,1.25))
    paths[1,2,2,-1] <- curve(1:H,.05,2.3,1)
    paths[2,2,2,-1] <- curve(1:H,-.12,3,1.1)
    paths[1,3,2,-1] <- curve(1:H,.09,2.5,.9)
    paths[2,3,2,-1] <- curve(1:H,.18,2,.9)
  }
  series <- array(as.numeric(loadings %*% matrix(paths, 2)), c(12,3,2,H+1L),
                  dimnames = list(factor_mc_names, factor_mc_shocks, factor_mc_signs, 0:H))
  units <- series
  units[,,2,] <- -units[,,2,]
  list(loadings=loadings, alpha=alpha, sd_noise=sd_noise, paths=paths, signed=series,
       units=units, delta=series[,,1,]-series[,,2,], H=H, T=200L)
}

factor_mc_data <- function(design, replication, pilot=FALSE) {
  stopifnot(length(replication)==1L, is.finite(replication), replication >= 1,
            replication == trunc(replication), replication < 10000)
  truth <- factor_mc_truth(design)
  H <- truth$H
  T <- truth$T
  seed <- 1681200L + as.integer(pilot)*100000L + as.integer(replication)
  set.seed(seed)
  shocks <- matrix(rnorm((T+H)*3L), T+H, 3L, dimnames=list(NULL, factor_mc_shocks))
  noise <- sweep(matrix(rnorm(T*12),T,12),2,truth$sd_noise,"*")
  pos <- pmax(shocks,0)
  neg <- pmin(shocks,0)
  m <- 1/sqrt(2*pi)
  pos[,2:3] <- pos[,2:3]-m
  neg[,2:3] <- neg[,2:3]+m
  f <- matrix(0,T,2)
  for (h in 0:H) {
    dates <- H+seq_len(T)-h
    f <- f + pos[dates,] %*% t(truth$paths[,,1,h+1L]) + neg[dates,] %*% t(truth$paths[,,2,h+1L])
  }
  Y <- sweep(f %*% t(truth$loadings) + noise, 2, truth$alpha, "+")
  colnames(Y) <- factor_mc_names
  observed <- shocks[H+seq_len(T), , drop=FALSE]
  list(Y=Y, Z=observed[,1], innovations=observed[,-1,drop=FALSE], factors=f, truth=truth,
       design=design, replication=as.integer(replication), data_seed=seed,
       # factorfair assigns four successive integer seeds to its four chains.
       fit_seed=5000000L+as.integer(pilot)*1000000L+100000L*match(design,factor_mc_designs)+10L*as.integer(replication))
}
