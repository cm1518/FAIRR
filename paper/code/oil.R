# The OPEC announcement surprise and the recovered oil supply news shock
# are separate columns of Känzig's 2023M06 release. Use the same dates.
oil_panel <- function(p) {
  file <- read.csv("cache/oil.csv")
  zz <- vapply(file[, -1], quarter_sum, numeric(nrow(p$y)), dates = file$month, keys = p$key)
  stopifnot(isTRUE(all.equal(p$z[, "oil"], zz[, "shock"], check.attributes = FALSE)))
  rows <- which(p$key >= 4 * 1983L + 2L)
  # Futures surprises begin in July 1983. Earlier placeholder zeros are dropped.
  zz[-rows, c("surprise", "shock", "pre_surprise")] <- NA_real_
  p$z <- cbind(p$z, zz)
  stopifnot(length(rows) == 146L, sum(p$z[rows, "surprise"] == 0) == 42L)
  p
}

# Bartlett long-run covariance of moment means, retaining calendar gaps.
hac_mean <- function(scores, lag = 8L, n = nrow(scores)) {
  stopifnot(nrow(scores) > lag, n > 0L)
  v <- crossprod(scores)
  for (l in seq_len(lag)) {
    id <- seq_len(nrow(scores) - l)
    a <- crossprod(scores[id, , drop = FALSE], scores[id + l, , drop = FALSE])
    v <- v + (1 - l / (lag + 1)) * (a + t(a))
  }
  v / n^2
}

# Statistic for zero covariance with the full instrument vector. Residualize
# the intercept in both variables and center the influence function.
ar_stat <- function(z, v, lag = 8L) {
  z <- scale(z, center = TRUE, scale = FALSE)
  score <- z * as.numeric(v - mean(v))
  g <- colMeans(score)
  V <- hac_mean(scale(score, center = TRUE, scale = FALSE), lag)
  as.numeric(crossprod(g, solve(V, g)))
}

# Whenever q = |shock|/2 has a statistic strictly below the cutoff, choosing
# b=0 and sending |gap| to infinity proves both tails of the projected set
# are included. A feasible pair (b,0) proves inclusion of zero. These checks
# require neither a grid over response sizes nor a lower bound on relevance.
oil_ar <- function(p, horizon = 3, lag = 8L, series = "GDPC1", omit = integer()) {
  id <- which(is.finite(p$z[, "surprise"]))
  id <- setdiff(id[id + horizon <= nrow(p$y)], omit)
  stopifnot(all(diff(id) == 1L))
  z <- p$z[id, "surprise"]
  x <- units(p$z[, "shock"])[id]
  y <- rowSums(vapply(0:horizon, function(i) p$y[id + i, series], numeric(length(id))))
  instruments <- cbind(z, abs(z))
  A <- cov(instruments, cbind(x, abs(x) / 2))
  D <- solve(A, cov(instruments, y))
  b0 <- cov(z, y) / cov(z, x)
  val <- ar_stat(instruments, y - b0 * x, lag)
  tail <- ar_stat(instruments, abs(x) / 2, lag)
  # Also report the exact support for a fixed slope along the large-gap ray.
  # This is sufficient for two unbounded tails, not necessary.
  cutoff <- qchisq(.95, 2)
  data.frame(series, horizon, n = length(id), bandwidth = lag,
             first = qname(p$key[min(id)]), last = qname(p$key[max(id)]),
             corr_signed = cor(z, x), corr_absolute = cor(abs(z), abs(x)),
             linear_relevance = ar_stat(instruments, x, lag),
             abs_relevance = tail, iv_slope = D[1], iv_gap = D[2],
             b_zero = b0, stat_zero = val, cutoff = cutoff,
             contains_zero = val < cutoff, both_tails = tail < cutoff)
}

# Reestimate the whole column using either series on the same time interval.
oil_compare <- function(p, B = 9999L) {
  names <- c("oil", "pre_shock", "shock", "surprise", "pre_surprise")
  cols <- c("GDPC1", "UNRATE", "OILPRICEx")
  point <- estimate(p, shocks = names, series = cols, direct = TRUE)
  boot <- array(NA_real_, c(dim(point), B))
  set.seed(160714L)
  for (i in seq_len(B))
    boot[, , , , , i] <- estimate(p, shocks = names, w = calendar_weights(nrow(p$y)),
                                   series = cols, direct = TRUE)
  # This compares standardized associations. Different standard deviations
  # imply that the difference is not a common-unit structural contrast.
  out <- intervals(point, boot)
  a <- point[, , , "shock", , drop = FALSE] - point[, , , "surprise", , drop = FALSE]
  dimnames(a)$target <- "recovered_minus_surprise"
  b <- boot[, , , 3, , , drop = FALSE] - boot[, , , 4, , , drop = FALSE]
  rbind(out, intervals(a, b))
}
if (sys.nframe() == 0L) {
  source("code/panel.R")
  source("code/projection.R")
  p <- oil_panel(load_panel())
  tab <- do.call(rbind, lapply(c(4L, 8L, 12L, 16L), function(lag)
    do.call(rbind, lapply(c("GDPC1", "UNRATE"), function(i) oil_ar(p, lag = lag, series = i)))))
  write.csv(tab, "results/oil_iv.csv", row.names = FALSE)
  print(tab, digits = 3)
  estimates <- oil_compare(p)
  write.csv(estimates, "results/oil_paths.csv", row.names = FALSE)
  print(subset(estimates, h == "3" & model == "factor" & kind == "gap" & series != "OILPRICEx"))
}
