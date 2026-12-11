# Independently reconstruct both half-normal kernels at every shock and date.
# Use the actual dated panel and proxy residuals, including presample shocks.
library(FAIRR)
source("validation/factor_fair/geweke.R")
conditional <- getFromNamespace("fair_factor_conditional_cpp", "FAIRR")
prepare <- getFromNamespace("fair_impact_prepare", "FAIRR")
set.seed(613652)

compare <- function(r, n, H, sides, mode, p) {
  st <- factors_prior(n, p, r, H, sides)
  nt <- n+H
  if (mode=="dense") for (k in seq_len(sides)) {
    st$impact[,,k] <- diag(r) + matrix(runif(r^2, -.1, .1), r)
  }
  spec <- if (mode=="legacy") NULL else prepare(fair_impact(mode), r, sides==2)
  if (!is.null(spec)) st$target_impact <- matrix(rnorm(r*sides), r, sides)
  direction <- c(-1,1)
  st$target <- rnorm(nt)
  st$proxy_mean <- rnorm(2)
  st$proxy_omega <- c(.33,2.8)
  st$proxy_rho <- c(.8,.25)
  Y <- matrix(rnorm(n*p), n, p)
  m <- matrix(rnorm(nt*2), nt, 2)
  m[1,] <- m[nt,2] <- NA_real_
  design <- list(m=m, direction=direction, reliability=rep(NA_real_,2),
                 reliability_prior=matrix(1,2,2))
  Z <- matrix(0, n, H+1)
  residual <- function(t, j, x) {
    now <- st
    if (j>0) now$u[t,j] <- x else now$target[t] <- x
    panel <- reference_panel(now$target, now, H)
    mu <- sweep(outer(now$target, direction*now$proxy_omega*sqrt(now$proxy_rho)),
                2, now$proxy_mean, "+")
    e <- sweep(m-mu, 2, now$proxy_omega*sqrt(1-now$proxy_rho), "/")
    c(sweep(Y-panel, 2, sqrt(now$variance), "/"), e[!is.na(m)])
  }
  rows <- matrix(NA_real_, nt*(r+1), 3, dimnames=list(NULL,c("precision","linear","prob")))
  for (t in seq_len(nt)) for (j in 0:r) {
    a <- conditional(Y, Z, st, sides==1L, t, j, design, spec)
    # On each branch the residual is exactly linear. Unit displacements
    # identify its slope without using any of the compiled design matrices.
    v <- residual(t, j, 0)
    D <- cbind(v-residual(t,j,1), residual(t,j,-1)-v)
    P <- 1+colSums(D^2)
    b <- drop(crossprod(v,D))
    z <- b/sqrt(P)*c(1,-1)
    mass <- .5*z^2-.5*log(P)+pnorm(z,log.p=TRUE)
    prob <- plogis(mass[1]-mass[2])
    rows[(t-1)*(r+1)+j+1,] <- c(max(abs(a$precision-P)/(1+P)),
                                  max(abs(a$linear-b)/(1+abs(b))), abs(a$prob_positive-prob))
  }
  rows
}

results <- list()
for (r in 1:3) for (sides in 1:2) for (mode in c("legacy","recursive","dense")) {
  results[[length(results)+1L]] <- compare(r, 2, 8, sides, mode, r)
  results[[length(results)+1L]] <- compare(r, 10, 2, sides, mode, r+2)
}
all_sites <- do.call(rbind, results)
print(c(n=nrow(all_sites), apply(all_sites, 2, max)))
stopifnot(nrow(all_sites)==1188L, max(all_sites)<1e-10)
