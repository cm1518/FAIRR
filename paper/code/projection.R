# Limited-information estimator of one signed column of a square factor FAIR.
# All H+1 horizons and all variables are fitted in one weighted least squares step.
# The same time basis for each coordinate makes the result rotation invariant.
fair_basis <- function(H = 8L, K = 3L, width = 2, centers = NULL) {
  if (is.infinite(K)) return(diag(H + 1L))
  if (is.null(centers)) centers <- if (K == 1L) (H + 1)/2 else seq(1, H, length.out = K)
  stopifnot(H >= K, K > 0L, length(centers) == K, width > 0)
  b <- matrix(0, H + 1L, K + 1L)
  b[1, 1] <- 1
  b[-1, -1] <- exp(-(outer(seq_len(H), centers, "-") / width)^2)
  b
}

# Each observation carries its own history. A zero weight omits the outcome row
# without turning past innovations into zeros or treating adjacent rows as leads.
history_rows <- function(z, H) {
  d <- seq.int(H + 1L, length(z))
  d[rowSums(!is.finite(embed(z, H + 1L))) == 0L]
}
weighted_mean <- function(x, w) as.numeric(crossprod(w / sum(w), x))
centered <- function(x, w) sweep(x, 2, weighted_mean(x, w), "-")
factor_space <- function(y, pool, r, w = rep(1, nrow(y))) {
  stopifnot(nrow(y) == length(w), all(w >= 0), sum(w) > r,
            all(pool %in% colnames(y)), r >= 1L, r <= length(pool))
  x <- centered(y[, pool, drop = FALSE], w)
  v <- sqrt(colSums(w * x^2) / sum(w))
  stopifnot(all(v > 0))
  x <- sweep(x, 2L, v, "/")
  pc <- eigen(crossprod(x * sqrt(w)) / sum(w), symmetric = TRUE)
  take <- seq_len(r)
  f <- x %*% sweep(pc$vectors[, take, drop = FALSE], 2L, sqrt(pc$values[take]), "/")
  # Each series retains its own units. F' W F = sum(w) I.
  l <- crossprod(f * w, y) / sum(w)
  list(f = f, l = l, eigen = pc$values, center = weighted_mean(y, w))
}

response_column <- function(dep, z, basis, w = rep(1, length(z)), asym = TRUE,
                            sample_sd = NULL, xtra = NULL) {
  H <- nrow(basis) - 1L
  keep <- is.finite(z)
  if (is.null(sample_sd)) sample_sd <- weights_sd(z[keep], w[keep])
  id <- history_rows(z, H)
  h <- embed(z / sample_sd, H + 1L)[id - H, , drop = FALSE]
  if (asym) {
    x <- cbind(pmax(h, 0) %*% basis, pmin(h, 0) %*% basis)
  } else {
    x <- h %*% basis
  }
  x <- cbind(constant = 1, x)
  if (!is.null(xtra)) x <- cbind(x, xtra[id, , drop = FALSE])
  yy <- dep[id, , drop = FALSE]
  fit <- lm.wfit(x, yy, w[id])
  if (fit$rank != ncol(x)) stop("Rank-deficient history design.")
  b <- matrix(fit$coefficients, ncol = ncol(dep))
  k <- seq_len(ncol(basis))
  plus <- basis %*% b[1L + k, , drop = FALSE]
  minus <- if (asym) basis %*% b[1L + length(k) + k, , drop = FALSE] else plus
  list(plus = plus, minus = minus, beta = b, id = id, x = x, sd = sample_sd)
}

reconstruct <- function(est, loading, codes) {
  # minus is a coefficient on a negative regressor, not a response to -1.
  plus <- est$plus
  minus <- est$minus
  if (!is.null(loading)) {
    plus <- plus %*% loading
    minus <- minus %*% loading
  }
  colnames(plus) <- colnames(minus) <- names(codes)
  n <- nrow(plus)
  cc <- which(codes %in% c(2L, 3L, 5L, 6L, 7L))
  s <- lower.tri(diag(n), diag = TRUE)
  plus[, cc] <- s %*% plus[, cc, drop = FALSE]
  minus[, cc] <- s %*% minus[, cc, drop = FALSE]
  r <- array(c(plus, -minus, plus - minus), c(n, length(codes), 3L),
             dimnames = list(h = 0:(n - 1L), series = names(codes),
                             kind = c("positive", "negative", "gap")))
  r
}

# Reestimate factor scores and loadings, and the autoregression for TFP, under
# the same calendar weights. The direct estimator uses each series on its own.
estimate <- function(panel, shocks = targets, r = 5L, basis = fair_basis(),
                     w = rep(1, nrow(panel$y)), pool = panel$pool, fixed_sd = FALSE,
                     direct = FALSE, series = colnames(panel$y), weight_fit = w) {
  y <- panel$y
  Z <- panel$z[, shocks, drop = FALSE]
  if ("technology" %in% shocks) Z[, "technology"] <- tfp_residual(panel$tfp, w)
  fac <- factor_space(y, pool, r, w)
  dep <- if (direct) cbind(fac$f, y[, series, drop = FALSE]) else fac$f
  res <- array(NA_real_, c(nrow(basis), length(series), 3L, length(shocks), 1L + direct),
               dimnames = list(h = 0:(nrow(basis) - 1L), series = series,
                               kind = c("positive", "negative", "gap"), target = shocks,
                               model = c("factor", if (direct) "direct")))
  for (j in seq_along(shocks)) {
    s <- if (fixed_sd) sd(panel$z[, shocks[j]], na.rm = TRUE) else NULL
    fit <- response_column(dep, Z[, j], basis, weight_fit, sample_sd = s)
    for (m in 1:(1L + direct)) {
      cols <- if (m == 1L) seq_len(r) else r + seq_along(series)
      L <- if (m == 1L) fac$l[, series, drop = FALSE] else NULL
      tmp <- list(plus = fit$plus[, cols, drop = FALSE], minus = fit$minus[, cols, drop = FALSE])
      res[, , , j, m] <- reconstruct(tmp, L, panel$codes[series])
    }
  }
  res
}

# Fixed-history circular moving blocks of outcome dates. This resamples the
# estimating equations, never splices the end of one shock history to another.
calendar_weights <- function(n, size = 8L) {
  starts <- sample.int(n, ceiling(n / size), replace = TRUE)
  id <- c(outer(0:(size - 1L), starts - 1L, "+"))[seq_len(n)] %% n + 1L
  tabulate(id, n)
}

intervals <- function(point, boot) {
  stopifnot(identical(dim(point), dim(boot)[seq_along(dim(point))]))
  dim(boot) <- c(length(point), length(boot) / length(point))
  se <- apply(boot, 1L, sd)
  q <- t(apply(boot, 1L, quantile, probs = c(.025, .975), names = FALSE))
  keys <- expand.grid(dimnames(point), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  data.frame(keys, estimate = c(point), se, lo = q[, 1], hi = q[, 2], row.names = NULL)
}

simultaneous <- function(point, boot, alpha = .05) {
  # All columns in a bootstrap draw use the same quarter weights.
  d <- dim(point)
  b <- array(boot, c(length(point), length(boot) / length(point)))
  se <- apply(b, 1, sd)
  stopifnot(all(is.finite(se)), all(se > 0))
  mx <- apply(abs((b - as.numeric(point)) / se), 2, max)
  critical <- unname(quantile(mx, 1 - alpha))
  data.frame(expand.grid(dimnames(point), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE),
             estimate = c(point), se, critical,
             lo_joint = c(point) - critical * se, hi_joint = c(point) + critical * se,
             p_adj = vapply(abs(c(point) / se), function(t)
               (1 + sum(mx >= t)) / (1 + length(mx)), numeric(1L)), row.names = NULL)
}

# A diffuse alternative can have small individual t-statistics. Compare their
# mean square with the same quantity from *jointly* recentered block draws.
# The four groups are disjoint columns, not independent experiments.
panel_test <- function(point, boot) {
  stopifnot(length(dim(boot)) == length(dim(point)) + 1L,
            identical(dim(point), head(dim(boot), -1L)),
            "target" %in% names(dimnames(point)))
  groups <- expand.grid(dimnames(point), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)$target
  B <- tail(dim(boot), 1L)
  mat <- matrix(boot, length(point), B)
  se <- apply(mat, 1L, sd)
  stopifnot(all(is.finite(se)), all(se > 0))
  score <- c(point)/se
  null <- (mat - c(point))/se
  keys <- c(unique(groups), "all")
  do.call(rbind, lapply(keys, function(key) {
    use <- key == "all" | groups == key
    stat <- c(rms = sqrt(mean(score[use]^2)), maximum = max(abs(score[use])))
    centered <- null[use, , drop = FALSE]
    draws <- rbind(sqrt(colMeans(centered^2)), apply(abs(centered), 2L, max))
    data.frame(target = key, count = sum(use), B = B, statistic = names(stat),
               value = as.numeric(stat), critical = apply(draws, 1L, quantile, .95, names = FALSE),
               p = (1 + rowSums(draws >= stat)) / (1 + B), row.names = NULL)
  }))
}
