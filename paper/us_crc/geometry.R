# Geometry of the all-impact random walk evaluated at a retained end-of-sweep
# state. All eight impact coordinates have independent N(0,1) priors before
# restricting the support. Nothing else is varied, including the shock history.
impact_metric <- function(s, id, validate=FALSE) {
  y <- id$Y
  L <- s$loadings
  v <- s$variance
  n <- nrow(y)
  z <- id$Zlags[,1]
  u <- s$u[-seq_len(id$H),1]
  h <- 1 / sqrt(2*pi)
  D <- cbind(pmax(z,0), pmax(u,0)-h, pmin(z,0), pmin(u,0)+h)
  B <- cbind(s$target_impact[,1],s$impact[,,1],s$target_impact[,2],s$impact[,,2])
  E <- y - tcrossprod(s$factor,L) - rep(s$alpha, each=n)
  precision_L <- L / v
  W <- crossprod(L,precision_L)
  g <- as.vector(crossprod(precision_L,crossprod(E,D)) - B)
  H <- diag(8L) + kronecker(crossprod(D),W)
  if (validate) {
    stopifnot(identical(dim(B),c(2L,4L)), all(v>0), all(is.finite(g)),
              identical(id$impact_spec$precision,diag(8L)),
              all(id$impact_spec$mean==0), all(is.na(id$impact_spec$fixed)))
    # Direct comparison against the complete likelihood and prior change.
    for (d in list(sin(1:8),0.001*cos(1:8))) {
      change <- matrix(d,2L)
      alt <- E - D %*% t(change) %*% t(L)
      log_ratio <- -0.5 * (sum(colSums(alt^2-E^2)/v) + sum((B+change)^2 - B^2))
      check <- drop(crossprod(d,g)-crossprod(d,H%*%d)/2)
      stopifnot(abs(log_ratio-check) < 1e-8 * (1+abs(log_ratio)))
    }
  }
  # For log ratio q and delta ~ N(0,I), min(1, exp(q)) <= exp(q/2).
  # Integrate this upper bound analytically, omitting support rejections.
  R <- chol(diag(8L) + H/2)
  w <- backsolve(R,g,transpose=TRUE)
  log_bound <- min(0, sum(w^2)/8 - sum(log(diag(R))))
  # A coordinate's conditional Gaussian scale with all other slopes fixed.
  sd <- 1/sqrt(diag(H))
  stopifnot(all(is.finite(c(log_bound,sd))),all(sd>0))
  c(log_bound=log_bound, setNames(sd,paste0("sd",seq_along(sd))))
}
