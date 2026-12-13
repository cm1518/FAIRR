# Compare the distributed lag fit with projections conditioning exclusively on
# variables dated before the shock. All leads in a projection use the same dates.
lagged_conditions <- function(p) {
  y <- p$y
  id <- 5:nrow(y)
  lag4 <- Reduce("+", lapply(1:4, function(i) y[id - i, c("GDPC1", "UNRATE")]))
  W <- cbind(lag4, y[id - 1L, c("GDPC1", "UNRATE", "FEDFUNDS", "PCECTPI", "OILPRICEx")])
  rbind(matrix(NA_real_, nrow = 4L, ncol = ncol(W)), W)
}
# Project stacked paths by minimum distance, using an identity weighting matrix.
# cum4 returns the response from the start of the shock quarter through t+3.
project_paths <- function(f, L, id, X, basis, w, cum4 = TRUE) {
  h <- nrow(basis)
  dep <- do.call(cbind, lapply(0:(h - 1L), function(k) f[id + k, , drop = FALSE]))
  b <- lm.wfit(X, dep, w[id])
  if (b$rank != ncol(X)) stop("Singular conditional projection.")
  paths <- t(matrix(b$coefficients[3L, ], nrow = ncol(f))) %*% L
  curve <- basis %*% qr.coef(qr(basis), paths)
  if (!cum4) return(curve)
  colSums(curve[1:4, , drop = FALSE])
}
timing_fit <- function(p, shocks, w, H = 8L) {
  W <- lagged_conditions(p)
  basis <- fair_basis(H)
  vars <- c("GDPC1", "UNRATE")
  cols <- c("prior", "after", "after_minus_prior", "prior_linear",
            "prior_direction", "prior_factor", "after_controls", "factor_lp", "factor_controls",
            "factor_fair_lp", "factor_fair_controls", "lagged_pc", "pc_and_controls",
            "change_pc", "change_aggregates", "change_incremental")
  res <- array(0, c(length(cols), 2L, length(shocks)),
               dimnames = list(design = cols, series = vars, target = shocks))
  y <- p$y[, vars]
  f <- factor_space(p$y, p$pool, 5L, w)
  L <- f$l[, vars]
  for (j in seq_along(shocks)) {
    z <- p$z[, shocks[j]]
    if (shocks[j] == "technology") z <- tfp_residual(p$tfp, w)
    ok <- is.finite(z)
    z <- z / weights_sd(z[ok], w[ok])
    id <- intersect(5L:(nrow(y) - H), which(ok))
    x <- cbind(1, z[id], abs(z[id]) / 2)
    xc <- cbind(x, W[id, ])
    prior <- Reduce("+", lapply(1:4, function(i) y[id - i, ]))
    after <- Reduce("+", lapply(0:3, function(i) y[id + i, ]))
    score <- function(x, y) lm.wfit(x, y, w[id])$coefficients[3L, ]
    pre <- score(x, prior)
    fv <- Reduce("+", lapply(0:3, function(i) f$f[id + i, ])) %*% L
    fv_prior <- Reduce("+", lapply(1:4, function(i) f$f[id - i, ])) %*% L
    linear <- lm.wfit(x[, 1:2], prior, w[id])$coefficients[2L, ]
    direction <- lm.wfit(x, prior, w[id])$coefficients[2L, ]
    plain <- project_paths(f$f, L, id, x, basis, w)
    ag <- project_paths(f$f, L, id, xc, basis, w)
    pc <- project_paths(f$f, L, id, cbind(x, f$f[id - 1L, ]), basis, w)
    both <- project_paths(f$f, L, id, cbind(xc, f$f[id - 1L, ]), basis, w)
    res[, , j] <- rbind(pre, score(x, after), score(x, after - prior), linear, direction,
                         score(x, fv_prior), score(xc, after), score(x, fv),
                         score(xc, fv), plain, ag, pc, both, pc - plain, ag - plain,
                         both - ag)
  }
  res
}

if (sys.nframe() == 0L) {
  source("code/panel.R")
  source("code/projection.R")
  source("code/oil.R")
  p <- oil_panel(load_panel())
  shocks <- c(targets, "bs", "bzp", "bzk", "jk", "surprise", "shock")
  B <- 9999L
  set.seed(240830L)
  n <- nrow(p$y)
  pars <- timing_fit(p, shocks, rep(1, n))
  sim <- array(0, c(dim(pars), B))
  for (i in seq_len(B)) {
    sim[, , , i] <- timing_fit(p, shocks, calendar_weights(n))
    if (i %% 500 == 0L) cat("Timing", i, "\n")
  }
  sums <- intervals(pars, sim)
  pool <- apply(pars[, , targets], c(1, 2), mean)
  pooled <- intervals(pool, apply(sim[, , 1:4, , drop = FALSE], c(1, 2, 4), mean))
  pooled$target <- "average"
  z <- rbind(sums, pooled)
  z$n <- vapply(z$target, function(t) if (t == "average") NA_integer_ else
    sum(is.finite(p$z[5:(n - 8L), t])), integer(1L))
  pre <- do.call(rbind, lapply(c(1, 4, 5), function(j)
    simultaneous(pars[j, , targets, drop = FALSE], sim[j, , 1:4, , drop = FALSE])))
  write.csv(pre, "results/pretrend.csv", row.names = FALSE)
  conditions <- do.call(rbind, lapply(match(c("factor_fair_lp", "factor_fair_controls",
                                             "lagged_pc", "pc_and_controls"),
                                           dimnames(pars)[[1]]), function(j)
    simultaneous(pars[j, , targets, drop = FALSE], sim[j, , 1:4, , drop = FALSE])))
  write.csv(conditions, "results/conditional.csv", row.names = FALSE)
  write.csv(z, "results/timing.csv", row.names = FALSE)
  print(subset(z, target %in% c(targets, "average") &
                 design %in% c("prior", "factor_fair_lp", "factor_fair_controls")), digits = 3)
}
