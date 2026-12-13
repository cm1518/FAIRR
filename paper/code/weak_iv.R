# Project the two-dimensional Anderson-Rubin set onto the sign gap.
# A single feasible nuisance slope for every gap proves the projection is R.
# No numerical search over gap magnitudes is needed.
poly_product <- function(x, y) {
  v <- numeric(length(x) + length(y) - 1L)
  for (j in seq_along(x)) v[j + seq_along(y) - 1L] <- v[j + seq_along(y) - 1L] + x[j] * y
  v
}
poly_value <- function(p, z) Reduce(function(x, y) x * z + y, rev(p))
poly_diff <- function(p) p[-1L] * seq_len(length(p) - 1L)
real_roots <- function(p) {
  a <- polyroot(p)
  Re(a[abs(Im(a)) < 1e-7 * (1 + abs(Re(a)))])
}
quartic_min <- function(p) {
  stopifnot(length(p) == 5L, p[5] > 0)
  candidates <- real_roots(poly_diff(p))
  stopifnot(length(candidates) > 0L)
  min(poly_value(p, candidates))
}
ar_curve <- function(z, y, q, lag) {
  # g(d) is linear, V(d) is quadratic. Keep ascending powers of d.
  z <- scale(z, center = TRUE, scale = FALSE)
  u <- z * as.numeric(y - mean(y))
  v <- -z * as.numeric(q - mean(q))
  g <- cbind(colMeans(u), colMeans(v))
  s <- scale(cbind(u, v), center = TRUE, scale = FALSE)
  M <- hac_mean(s, lag)
  cell <- function(i, j) c(M[i, j], M[i, j + 2] + M[i + 2, j], M[i + 2, j + 2])
  a <- cell(1, 1)
  b <- cell(1, 2)
  c <- cell(2, 2)
  den <- poly_product(a, c) - poly_product(b, b)
  num <- poly_product(c, poly_product(g[1, ], g[1, ])) -
         2 * poly_product(b, poly_product(g[1, ], g[2, ])) +
         poly_product(a, poly_product(g[2, ], g[2, ]))
  stopifnot(quartic_min(den) > 0)
  # The degree-seven coefficient cancels analytically.
  derivative <- poly_product(poly_diff(num), den) - poly_product(num, poly_diff(den))
  stat <- function(x) poly_value(num, x) / poly_value(den, x)
  grid <- c(-1e4, -10, -1, 0, .5, 2, 1e4)
  check <- vapply(grid, function(x) ar_stat(z, y - q*x, lag), numeric(1L))
  stopifnot(max(abs(stat(grid) - check)) < 1e-8)
  maximum <- max(num[5] / den[5], stat(real_roots(derivative[1:7])))
  list(den = den, num = num, maximum = maximum)
}

weak_iv <- function(p, outcome, lag, controls) {
  id <- which(is.finite(p$z[, "surprise"]) & seq_len(nrow(p$y)) <= nrow(p$y) - 3L)
  s <- p$z[id, "surprise"]
  x <- units(p$z[, "shock"])[id]
  y <- Reduce("+", lapply(0:3, function(h) p$y[id + h, outcome]))
  W <- matrix(1, length(id), 1L)
  if (controls) W <- cbind(W, factor_space(p$y, p$pool, 5L)$f[id - 1L, ])
  # Form magnitudes first. Do not take absolute values of residuals.
  U <- lm.fit(W, cbind(s, abs(s), x, abs(x) / 2, y))$residuals
  z <- U[, 1:2]
  x <- U[, 3]
  q <- U[, 4]
  y <- U[, 5]
  # Fix the signed slope at zero. If this suffices, no optimization over
  # the signed slope could rule out any value of the sign contrast.
  pair <- ar_curve(z, y, q, lag)
  cutoff <- qchisq(.95, 2)
  margin <- cutoff * pair$den - pair$num
  lower <- if (margin[5] > 0) quartic_min(margin) else -Inf
  stopifnot((lower > 0) == (pair$maximum < cutoff))
  data.frame(outcome, controls, n = length(id), lag, max_stat = pair$maximum,
             cutoff, min_det = quartic_min(pair$den), margin_min = lower,
             all_real_proven = lower > 0,
             ar_zero = ar_stat(z, y, lag), ar_infinity = ar_stat(z, q, lag))
}
if (sys.nframe() == 0L) {
  source("code/panel.R")
  source("code/projection.R")
  source("code/oil.R")
  p <- oil_panel(load_panel())
  grid <- expand.grid(outcome = c("GDPC1", "UNRATE"), lag = c(4L, 8L, 12L, 16L),
                      controls = c(FALSE, TRUE), stringsAsFactors = FALSE)
  tab <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i)
    do.call(weak_iv, c(list(p = p), as.list(grid[i, ])))))
  print(tab, digits = 4)
  write.csv(tab, "results/weak_iv.csv", row.names = FALSE)
}
