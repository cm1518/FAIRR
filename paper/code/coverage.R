# Finite-sample check of the eight-contrast bands in a five-shock system.
# The default conditional mean is linear in signed shocks. An optional
# impact asymmetry allows matched alternatives in the separate power study.
coverage_panel <- function(seed, kappa, p, activity_gaps = numeric(4L)) {
  stopifnot(length(activity_gaps) == 4L, all(abs(activity_gaps) < .65))
  set.seed(seed)
  T <- nrow(p$y)
  n <- ncol(p$y)
  L <- matrix(rnorm(5 * n, sd = .52), n, 5L)
  colnames(L) <- c(targets, "state")
  rownames(L) <- colnames(p$y)
  L["GDPC1", ] <- c(rep(.50, 4), 0)
  L["UNRATE", ] <- c(-.25, -.25, .05, -.10, .15)
  u <- matrix(rnorm(4 * (T + 9L)), T + 9L, 4)
  # One primitive has mass at zero and otherwise a centered Gaussian law.
  u[, 2] <- u[, 2] * rbinom(T + 9L, 1L, 51 / 216) / sqrt(51 / 216)
  v <- rnorm(T + 9L)
  x <- u * exp(-kappa * c(0, head(v, -1L)) - kappa^2)
  id <- 9L + seq_len(T)
  a <- c(.65, .1 * exp(-((1:8 - 1) / 2)^2))
  b <- c(.20, .075 * exp(-((1:8 - 2) / 2)^2))
  f <- matrix(0, T, 4)
  for (h in 0:8) f <- f + a[h + 1] * x[id - h, ] + b[h + 1] * v[id - h]
  # The GDP loading is one-half, so a change of d in each signed impact
  # in opposite directions yields exactly d for the GDP gap.
  if (any(activity_gaps != 0))
    f <- f + sweep(abs(x[id, , drop = FALSE]), 2L, activity_gaps, "*")
  f <- cbind(f, v[id])
  y <- tcrossprod(f, L) + matrix(rnorm(T * n, sd = .75), T)
  z <- x[id, , drop = FALSE]
  z[!is.finite(p$z[, targets])] <- NA
  colnames(z) <- paste0("s", 1:4)
  list(y = y, z = z, pool = p$pool, codes = p$codes)
}

# Associativity lets us apply the horizon weights only once per outcome.
# The equivalence to conditional_columns is tested separately.
coverage_estimate <- function(d, w, alpha) {
  n <- nrow(d$y)
  pc <- factor_space(d$y, d$pool, 5L, w)
  f <- pc$f
  y <- f %*% pc$l[, c("GDPC1", "UNRATE")]
  rows <- 5L:(n - 8L)
  after <- Reduce("+", lapply(0:8, function(h) y[rows + h, ] * alpha[h + 1]))
  res <- array(0, c(2L, 4L, 2L))
  for (j in 1:4) {
    z <- d$z[, j]
    ok <- which(is.finite(z))
    id <- intersect(rows, ok)
    z <- z[id] / weights_sd(z[ok], w[ok])
    x <- cbind(1, z, abs(z) / 2)
    dep <- after[id - 4L, , drop = FALSE]
    res[, j, 1] <- lm.wfit(x, dep, w[id])$coefficients[3, ]
    res[, j, 2] <- lm.wfit(cbind(x, f[id - 1L, ]), dep, w[id])$coefficients[3, ]
  }
  res
}
coverage_replication <- function(i, kappa, p, B) {
  basis <- fair_basis()
  alpha <- colSums((basis %*% solve(crossprod(basis), t(basis)))[1:4, , drop = FALSE])
  d <- coverage_panel(3417900L + i, kappa, p)
  n <- nrow(d$y)
  est <- coverage_estimate(d, rep(1, n), alpha)
  set.seed(9471200L + i)
  boot <- array(0, c(2L, 4L, 2L, B))
  for (b in seq_len(B)) boot[, , , b] <- coverage_estimate(d, calendar_weights(n), alpha)
  stopifnot(all(is.finite(boot)))
  do.call(rbind, lapply(1:2, function(method) {
    base <- est[, , method]
    raw <- boot[, , method, ]
    se <- apply(raw, c(1, 2), sd)
    mx <- apply(abs(sweep(sweep(raw, 1:2, base), 1:2, se, "/")), 3, max)
    pass <- max(abs(base) / se) <= quantile(mx, .95, names = FALSE)
    m <- apply(raw, c(1, 3), mean)
    limits <- t(apply(m, 1, quantile, c(.025, .975)))
    data.frame(i, kappa, method = c("plain", "lagged_pc")[method], covered_all = pass,
               pooled_gdp = mean(base[1, ]), pooled_unemployment = mean(base[2, ]),
               cover_gdp = prod(limits[1, ]) <= 0, cover_unemployment = prod(limits[2, ]) <= 0)
  }))
}
if (sys.nframe() == 0L) {
  source("code/panel.R")
  source("code/projection.R")
  p <- load_panel()
  B <- 399L
  nrep <- 500L
  part <- function(i) do.call(rbind, lapply(c(0, .50), function(kappa)
    coverage_replication(i, kappa, p, B)))
  # Immutable seeds permit resuming by batches of ten matched innovations.
  runs <- lapply(seq_len(nrep / 10L), function(j) {
    path <- sprintf("cache/coverage_%03d.rds", j)
    if (file.exists(path) && Sys.getenv("RESUME") == "yes") return(readRDS(path))
    a <- do.call(rbind, lapply((10L * j - 9L):(10L * j), part))
    saveRDS(a, path)
    cat("Matched experiments", 10 * j, format(Sys.time(), tz = "UTC"), "\n")
    a
  })
  df <- do.call(rbind, runs)
  stopifnot(nrow(df) == nrep * 4, !anyDuplicated(df[c("i", "kappa", "method")]))
  ans <- do.call(rbind, lapply(split(df, list(df$method, df$kappa)), function(u) {
    data.frame(method = u$method[1], kappa = u$kappa[1], n = nrow(u), B,
               coverage = mean(u$covered_all), mcse = sd(u$covered_all) / sqrt(nrow(u)),
               gdp = mean(u$pooled_gdp), gdp_se = sd(u$pooled_gdp) / sqrt(nrow(u)),
               unemployment = mean(u$pooled_unemployment),
               unemployment_se = sd(u$pooled_unemployment) / sqrt(nrow(u)),
               cover_gdp = mean(u$cover_gdp), cover_unemployment = mean(u$cover_unemployment))
  }))
  print(ans, digits = 3)
  write.csv(ans, "results/coverage_mc.csv", row.names = FALSE)
  write.csv(df, "results/coverage_runs.csv", row.names = FALSE)
}
