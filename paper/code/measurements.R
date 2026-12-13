# Two noisy readings of a standard normal structural innovation.
# The product moment is an explicit sensitivity exercise. It is not implied
# by the exclusion of either instrument in a linear regression.
source("code/panel.R")
source("code/projection.R")
gap_loading <- function(r) {
  stopifnot(all(abs(r) <= 1))
  (2 / pi) * (sqrt(1 - r^2) + r * asin(r) - 1) / (1 - 2 / pi)
}

# Solve (a - d b)^2 <= critical * Var(a - d b) without dividing by b.
moment_set <- function(a, b, V, critical = qchisq(.95, 1)) {
  stopifnot(all(dim(V) == 2), isTRUE(all.equal(V, t(V))), all(eigen(V)$values > 0))
  u <- b^2 - critical * V[2, 2]
  v <- -2 * (a * b - critical * V[1, 2])
  w <- a^2 - critical * V[1, 1]
  disc <- v^2 - 4 * u * w
  if (u == 0) {
    if (v == 0) return(list(set = if (w <= 0) "all" else "empty", lo = NA, hi = NA))
    return(list(set = if (v > 0) "left" else "right", lo = -w / v, hi = -w / v))
  }
  if (disc <= 0 && u < 0) return(list(set = "all", lo = -Inf, hi = Inf))
  if (disc < 0) return(list(set = "empty", lo = NA, hi = NA))
  ends <- sort((-v + c(-1, 1) * sqrt(disc))/(2 * u))
  list(set = if (u > 0) "interval" else "outside", lo = ends[1], hi = ends[2])
}

# Recenter the two measurements on their overlap. Estimate both population
# moments before forming a ratio. Use the four-quarter common response.
pairs_fit <- function(p, w) {
  pc <- factor_space(p$y, p$pool, 5L, w)
  G <- fair_basis()
  phi <- colSums((G %*% solve(crossprod(G), t(G)))[1:4, , drop = FALSE])
  cols <- c("GDPC1", "UNRATE")
  out <- array(0, c(2L, 2L, 2L, 2L),
               dimnames = list(moment = c("num", "den"), series = cols,
                               second = c("bs", "jk"), controls = c("plain", "lagged")))
  for (s in c("bs", "jk")) {
    k <- c("monetary", s)
    id <- intersect(5:(nrow(p$y) - 8L), which(complete.cases(p$z[, k])))
    W <- w[id] / sum(w[id])
    m <- centered(p$z[id, k], W)
    z <- m[, 1] * m[, 2]
    y <- Reduce("+", lapply(0:8, function(h) phi[h + 1L] * pc$f[id + h, ])) %*%
      pc$l[, cols]
    for (lagged in c(FALSE, TRUE)) {
      X <- matrix(1, length(id), 1L)
      if (lagged) X <- cbind(X, pc$f[id - 1L, ])
      # Product times a residualized response equals the partial covariance.
      res <- lm.wfit(X, y, W)$residuals
      out["num", , s, 1L + lagged] <- 2 * crossprod(W * z, res) / sqrt(2 / pi)
      out["den", , s, 1L + lagged] <- sum(W * z)
    }
  }
  out
}

pair_inference <- function(p, B = 9999L) {
  n <- nrow(p$y)
  set.seed(183401L)
  base <- pairs_fit(p, rep(1, n))
  sim <- array(NA_real_, c(dim(base), B), dimnames = c(dimnames(base), list(NULL)))
  for (i in seq_len(B)) sim[, , , , i] <- pairs_fit(p, calendar_weights(n))
  keys <- expand.grid(dimnames(base)[-1], stringsAsFactors = FALSE)
  ans <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    k <- keys[i, ]
    mm <- base[, k$series, k$second, k$controls]
    aa <- mm[1]
    bb <- mm[2]
    id <- which(complete.cases(p$z[, c("monetary", k$second)]))
    stopifnot(all(id %in% 5:(n - 8L)))
    V <- cov(t(sim[, k$series, k$second, k$controls, ]))
    r <- cor(p$z[id, "monetary"], p$z[id, k$second])
    region <- moment_set(aa, bb, V)
    data.frame(k, n = length(id), first = qname(p$key[min(id)]), last = qname(p$key[max(id)]),
               r, numerator = aa, denominator = bb, denom_t = bb / sqrt(V[2, 2]),
               ratio = aa / bb, test_zero = aa^2 / V[1, 1],
               var_num = V[1, 1], var_den = V[2, 2], cov_both = V[1, 2],
               as.data.frame(region), row.names = NULL)
  }))
  print(ans[, c(1:7, 10:12, 16:18)], digits = 3)
  write.csv(ans, "results/pairs.csv", row.names = FALSE)
}

# Numerical check of both the single-proxy attenuation and product identity.
# Common primitive draws across reliability settings, no ratio averaging.
measurement_check <- function(B = 2000L, n = 240L) {
  set.seed(721916L)
  rho <- c(.25, .5, .75, 1)
  raw <- array(0, c(B, length(rho), 4L))
  for (i in seq_len(B)) {
    x <- rnorm(n)
    eta <- matrix(rnorm(2L * n), n)
    y <- .6 * x + .35 * abs(x)/2 + .75 * rnorm(n)
    for (j in seq_along(rho)) {
      z <- sqrt(rho[j]) * x + sqrt(1 - rho[j]) * eta
      b <- lm.fit(cbind(1, z[, 1], abs(z[, 1])/2), y)$coefficients
      raw[i, j, ] <- c(b[2:3], 2 * mean(z[, 1] * z[, 2] * (y - mean(y))) / sqrt(2 / pi),
                       mean(z[, 1] * z[, 2]))
    }
  }
  a <- apply(raw, 2:3, mean)
  ratio <- a[, 3] / a[, 4]
  tab <- data.frame(rho, slope_theory = .6 * sqrt(rho), slope_mc = a[, 1],
                    gap_theory = .35 * gap_loading(sqrt(rho)), gap_mc = a[, 2],
                    gap_se = apply(raw[, , 2], 2, sd) / sqrt(B), product_theory = .35,
                    product_mc = ratio,
                    product_se = apply(raw[, , 3] - sweep(raw[, , 4], 2, ratio, "*"),
                                       2, sd) / a[, 4] / sqrt(B), B, n)
  print(tab, digits = 3)
  write.csv(tab, "results/measurement_mc.csv", row.names = FALSE)
}
if (sys.nframe() == 0L) {
  measurement_check()
  pair_inference(load_panel())
}
