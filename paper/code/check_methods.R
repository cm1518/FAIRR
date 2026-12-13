# Deterministic and small-data tests. Run after fetching the public inputs.
source("code/panel.R")
source("code/projection.R")
source("code/timing.R")
source("code/conditional.R")
source("code/oil.R")
source("code/weak_iv.R")
source("code/measurements.R")
source("code/coverage.R")
source("code/joint.R")
source("code/experiment.R")
source("code/event.R")
source("code/holdout.R")
source("code/realtime.R")
source("code/wide.R")
close_numeric <- function(x, y, tol = 1e-9) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)),
            max(abs(c(x) - c(y)) / (1 + abs(c(y)))) < tol)
}
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

# Date handling, tail omissions and transformations of source data.
m <- as.Date(sprintf("1960-%02d-01", 1:6))
stopifnot(identical(quarter_sum(c(1, -1, 0, 4, NA, 6), m, 7840:7842), c(0, NA, NA)),
          identical(quarter_sum(c(2, -2), m[1:2], 7840L), NA_real_),
          fails(quarter_sum(1:2, m[c(1, 1)], 7840L)),
          identical(qname(qkey(m[1:4])), c(rep("1960Q1", 3), "1960Q2")),
          fails(stationary(c(1, 0), 5L)), fails(stationary(1:4, 9L)),
          identical(history_rows(c(1, 2, NA, 4, 5, 6, 7), 2), 6:7))
close_numeric(stationary(exp((0:4)^2 / 100), 6L)[3:5], rep(2, 3))
close_numeric(stationary(c(10, 12, 18), 7L)[3], 30)
p <- oil_panel(load_panel())
stopifnot(identical(dim(p$y), c(240L, 209L)), length(p$pool) == 101,
          !any(c("GDPC1", "UNRATE") %in% p$pool),
          sum(p$z[, "fiscal"] == 0, na.rm = TRUE) == 165L,
          identical(range(rownames(p$y)), c("1960Q1", "2019Q4")),
          identical(as.integer(table(p$codes)), c(18L, 27L, 114L, 49L, 1L)),
          all(p$codes[outcomes] %in% c(2L, 5L, 6L)))

# Ensure the forecast, outcome and shock quarters use distinct, fixed dates.
rt <- real_time_panel(p)
ix <- which(rt$available)
stopifnot(length(ix) == 190L, all(p$key[ix] > 4L*1968),
          !rt$available[p$key == 1995*4])
close_numeric(rt$survey[ix[1], ], c(100 * log(740.625 / 718.5484), .3))
close_numeric(rt$actual[ix[1], ], c(100 * log(730.5 / 718.5), .2))
rt_check <- forecast_fit(p, rt, rep(1, 240))
for (j in targets) {
  id <- intersect(ix, which(is.finite(p$z[, j])))
  score <- units(p$z[, j])[id]
  model <- lm.fit(cbind(1, pmax(score, 0), pmin(score, 0)), rt$survey[id, ])
  close_numeric(model$coefficients[2, ] - model$coefficients[3, ],
                rt_check["forecast", , j, "full"])
}
# An exactly specified signed convolution, including a free impact.
G <- fair_basis()
P <- G %*% solve(crossprod(G), t(G))
close_numeric(P %*% P, P)
close_numeric(t(P), P)
close_numeric(P[1L, ], c(1, rep(0, 8)))
set.seed(290067L)
z <- rnorm(200)
zh <- embed(z, 9L)
plus <- G %*% c(1, -.2, .35, .21)
minus <- G %*% c(.7, .5, 0, -.1)
y <- .25 + pmax(zh, 0) %*% plus + pmin(zh, 0) %*% minus
fit <- response_column(rbind(matrix(0, 8, 1), y), z, G, sample_sd = 1)
close_numeric(fit$plus, plus)
close_numeric(fit$minus, minus)
resp <- reconstruct(fit, NULL, c(growth = 5L))
close_numeric(resp[, 1, "positive"], cumsum(plus))
close_numeric(resp[, 1, "negative"], -cumsum(minus))
close_numeric(resp[, 1, "gap"], cumsum(plus - minus))
stopifnot(fails(response_column(matrix(1, 12, 1), 1:12, G)))

# Two separate parameterizations, rotation equivariance, changes and weights.
vars <- c("GDPC1", "UNRATE")
for (w in list(rep(1, 240), calendar_weights(240), calendar_weights(240, 16L))) {
  stopifnot(length(w) == 240, sum(w) == 240)
  a <- timing_fit(p, targets, w)
  b <- joint_fit(p, w, extended = FALSE)
  event <- event_estimate(p, w)
  close_numeric(a["change_pc", , ], b["paired_change", , ])
  close_numeric(event$average["change_pc", ], rowMeans(a["change_pc", , ]))
  close_numeric(apply(event$profile[1:4, , ], 2:3, sum), a["prior", , ])
  close_numeric(apply(event$profile[5:8, , ], 2:3, sum), a["after", , ])
  for (adj in c(FALSE, TRUE)) {
    d <- conditional_columns(p, w, controls = adj, series = vars)
    algo <- if (adj) "lagged_pc" else "factor_fair_lp"
    close_numeric(d["3", , "gap", ], a[algo, , ])
    close_numeric(d[, , "positive", ] + d[, , "negative", ], d[, , "gap", ])
  }
  pc <- factor_space(p$y, p$pool, 5L, w)
  close_numeric(crossprod(pc$f * sqrt(w)) / sum(w), diag(5))
  M <- diag(5) + matrix(rnorm(25, sd = .3), 5)
  id <- 5L:232L
  x <- tfp_residual(p$tfp, w)[id]
  project <- function(f, l) {
    X <- cbind(1, x, abs(x)/2, f[id - 1L, ])
    project_paths(f, l[, vars], id, X, G, w)
  }
  reloaded <- solve(M, pc$l)
  colnames(reloaded) <- colnames(pc$l)
  close_numeric(project(pc$f, pc$l), project(pc$f %*% M, reloaded))
  # Simulated five-column point estimates and the optimized bootstrap must agree.
  for (delta in list(numeric(4), c(0, 0, 0, -.6))) {
    sim <- coverage_panel(3417901L, .5, p, activity_gaps = delta)
    e <- coverage_estimate(sim, w, colSums(P[1:4, ]))
    wide <- wide_estimate(sim, w, wide_weights())
    for (k in 1:2) {
      s <- conditional_columns(sim, w, controls = k == 2L,
                               shocks = colnames(sim$z))
      close_numeric(e[, , k], s["3", vars, "gap", ])
      close_numeric(wide[, , k], s["3", , "gap", ])
    }
  }
}
set.seed(52146L)
point <- matrix(rnorm(16), 4L, dimnames = list(series = 1:4, target = targets))
boot <- array(rnorm(16L * 29L, mean = c(point)), c(4L, 4L, 29L))
fast <- wide_test(point, boot)
full <- subset(panel_test(point, boot), target == "all")
close_numeric(fast, c(full$value, full$critical))
same <- simultaneous(point, boot)
close_numeric(min(same$p_adj), full$p[2])
close_numeric(same$critical[1], full$critical[2])
bad <- p
bad$z[, "monetary"] <- abs(bad$z[, "monetary"])
stopifnot(fails(conditional_columns(bad, shocks = "monetary", series = vars)))

# Conditioning on sign is crucial. Flipping the signal exchanges branches
# without changing their sum.
neg <- p
neg$z[, "oil"] <- -p$z[, "oil"]
d <- conditional_columns(p, shocks = "oil")
b <- conditional_columns(neg, shocks = "oil")
close_numeric(b[, , "positive", ], d[, , "negative", ])
close_numeric(b[, , "gap", ], d[, , "gap", ])

# Quartic statistics versus direct HAC calculations, and Fieller set types.
for (lag in c(4, 8, 12, 16)) for (v in vars) for (adj in c(TRUE, FALSE)) {
  z <- weak_iv(p, v, lag, adj)
  stopifnot(z$all_real_proven, z$n == 143L, z$margin_min > 0, z$min_det > 0)
}
close_numeric(gap_loading(c(0, .5, 1)), c(0, .0783794060229327/.35, 1))
stopifnot(moment_set(1, 4, diag(2))$set == "interval",
          moment_set(0, 0, diag(2))$set == "all",
          moment_set(4, 0, diag(2))$set == "outside",
          moment_set(4, 1, diag(2), 1)$set == "right")
pairs <- pairs_fit(p, rep(1, 240))
stopifnot(all(is.finite(pairs)))
if (requireNamespace("FAIRR", quietly = TRUE)) {
  # Independent check against the package's two-reading moment on raw units.
  pc <- factor_space(p$y, p$pool, 5L)
  phi <- colSums(P[1:4, ])
  for (s in c("bs", "jk")) {
    Z <- p$z[, c("monetary", s)]
    ix <- which(complete.cases(Z))
    Y <- Reduce("+", lapply(0:8, function(h) phi[h+1] * pc$f[ix + h, ])) %*% pc$l[, vars]
    ref <- FAIRR::fair_proxy_moment(Y, Z[ix, ], 0L)
    close_numeric(ref$estimate, pairs[1, , s, 1] / pairs[2, , s, 1])
  }
  cat("Package product moments agree.\n")
}
# Exercise the complete holdout loop, including the autoregression refit.
hr <- blocked(p, "technology", 6L)
stored <- subset(read.csv("results/holdout.csv"), target == "technology" & folds == 6L)
close_numeric(hr$gain_percent, stored$gain_percent)
cat("Input, convolution, control, rotation, coverage, IV and holdout tests passed.\n")
