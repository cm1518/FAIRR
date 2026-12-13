# Estimate the full set of measured responses using predetermined controls.
# This routine parameterizes the two regressors as x+ and x-. timing.R uses
# x and |x|/2 independently. The reported gaps must agree.
conditional_columns <- function(p, w = rep(1, nrow(p$y)), r = 5L, basis = fair_basis(),
                                shocks = targets, controls = TRUE, lags = 1L,
                                pool = p$pool, direct = FALSE, series = colnames(p$y),
                                fit_w = w, fixed_sd = FALSE, fit_rows = NULL,
                                number_controls = r, calendar = NULL, extras = NULL) {
  H <- nrow(basis) - 1L
  pc <- factor_space(p$y, pool, max(r, number_controls), w)
  f <- pc$f[, seq_len(r), drop = FALSE]
  L <- pc$l[seq_len(r), series, drop = FALSE]
  x <- p$z[, shocks, drop = FALSE]
  if ("technology" %in% shocks) x[, "technology"] <- tfp_residual(p$tfp, w)
  y <- if (direct) p$y[, series, drop = FALSE] else f
  P <- tcrossprod(basis %*% solve(crossprod(basis)), basis)
  results <- array(NA_real_, c(H + 1, length(series), 3, length(shocks)),
                   dimnames = list(h = 0:H, series = series, kind = c("positive", "negative", "gap"),
                                   target = shocks))
  eligible <- (1L + max(4L, lags)):(nrow(p$y) - H)
  if (!is.null(fit_rows)) eligible <- intersect(eligible, fit_rows)
  for (j in seq_along(shocks)) {
    present <- which(is.finite(x[, j]))
    id <- intersect(eligible, present)
    s <- if (fixed_sd) sd(p$z[, shocks[j]], na.rm = TRUE) else
      weights_sd(x[present, j], w[present])
    z <- x[id, j] / s
    X <- cbind(1, pmax(z, 0), pmin(z, 0))
    if (controls) {
      for (l in seq_len(lags)) X <- cbind(X, pc$f[id - l, seq_len(number_controls), drop = FALSE])
    }
    if (!is.null(calendar)) X <- cbind(X, calendar[id, , drop = FALSE])
    if (!is.null(extras)) X <- cbind(X, extras(p, shocks[j], id, s))
    # Regress each lead on the same design and project each path onto span(B).
    # Compute just the two required rows of the regression operator.
    root <- sqrt(fit_w[id])
    Q <- qr(root * X)
    if (Q$rank < ncol(X)) stop("Dependent signed shock regressors")
    A <- backsolve(qr.R(Q), t(qr.Q(Q) * root))[match(2:3, Q$pivot), , drop = FALSE]
    coeff <- vapply(0:H, function(k) c(A %*% y[id + k, , drop = FALSE]), numeric(2 * ncol(y)))
    plus <- P %*% t(coeff[seq(1, 2 * ncol(y), 2), , drop = FALSE])
    minus <- P %*% t(coeff[seq(2, 2 * ncol(y), 2), , drop = FALSE])
    results[, , , j] <- reconstruct(list(plus = plus, minus = minus),
                                    if (!direct) L else NULL, p$codes[series])
  }
  results
}

# Reduced-rank reconstruction is for the transformed series. The reported
# cumulative responses combine coefficients according to the FRED-QD code.
conditional_bootstrap <- function(p, B, block = 8L, use_targets = targets, controls = TRUE) {
  set.seed(240822L + block)
  n <- nrow(p$y)
  point <- conditional_columns(p, shocks = use_targets, controls = controls)
  paths <- point[, outcomes, , , drop = FALSE]
  panel <- point["3", , "gap", , drop = FALSE]
  path_draws <- array(0, c(dim(paths), B))
  panel_draws <- array(0, c(dim(panel), B))
  for (i in seq_len(B)) {
    a <- conditional_columns(p, w = calendar_weights(n, block), shocks = use_targets,
                             controls = controls)
    path_draws[, , , , i] <- a[, outcomes, , ]
    panel_draws[, , , , i] <- a["3", , "gap", ]
    if (i %% 1000L == 0L) cat("Conditional", i, "\n")
  }
  pool <- apply(paths, 1:3, mean)
  pool_boot <- apply(path_draws, c(1:3, 5), mean)
  wedge <- intervals(panel, panel_draws)
  wedge$pointwise <- wedge$lo * wedge$hi > 0
  a <- simultaneous(panel, panel_draws)
  stopifnot(all(a$estimate == wedge$estimate))
  list(paths = intervals(paths, path_draws), pooled = intervals(pool, pool_boot),
       tests = panel_test(panel, panel_draws),
       panel = cbind(wedge, a[, c("critical", "lo_joint", "hi_joint", "p_adj")]))
}
if (sys.nframe() == 0L) {
  source("code/panel.R")
  source("code/projection.R")
  p <- load_panel()
  prefix <- if (identical(commandArgs(trailingOnly = TRUE), "plain")) "plain" else "lagged"
  out <- conditional_bootstrap(p, 9999L, controls = prefix == "lagged")
  for (name in names(out)) write.csv(out[[name]], paste0("results/", prefix, "_", name, ".csv"),
                                     row.names = FALSE)
  print(subset(out$paths, series %in% c("GDPC1", "UNRATE") & h == "3" & kind == "gap"), digits = 3)
  print(subset(out$pooled, series %in% c("GDPC1", "UNRATE") & h == "3" & kind == "gap"), digits = 3)
  print(table(out$panel$target, out$panel$pointwise))
}
