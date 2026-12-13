# Estimate all four columns on common support, one at a time and jointly.
# Re-estimate the state, shock scales and TFP equation for every block draw.
source("code/panel.R")
source("code/projection.R")
source("code/oil.R")
source("code/timing.R")

joint_fit <- function(p, w, extended = TRUE) {
  pc <- factor_space(p$y, p$pool, 5L, w)
  f <- pc$f
  z <- p$z[, targets]
  z[, "technology"] <- tfp_residual(p$tfp, w)
  for (j in targets) {
    ok <- is.finite(z[, j])
    z[, j] <- z[, j] / weights_sd(z[ok, j], w[ok])
  }
  n <- nrow(z)
  rows <- 5:(n - 8L)
  common <- rows[complete.cases(z[rows, ])]
  cols <- c("GDPC1", "UNRATE")
  G <- fair_basis()
  phi <- colSums((G %*% solve(crossprod(G), t(G)))[1:4, , drop = FALSE])
  y <- f %*% pc$l[, cols]
  fair <- rbind(matrix(NA_real_, 4, 2),
                Reduce("+", lapply(0:8, function(h) phi[h + 1] * y[rows + h, ])))
  designs <- c("plain", "lagged_pc", "paired_change")
  if (extended) designs <- c(designs, "common_plain", "common_lagged", "joint_plain",
                             "joint_lagged", "interaction", "squared_pc", "pc_plus_history")
  A <- array(NA_real_, c(length(designs), 2L, 4L),
             dimnames = list(design = designs, series = cols, target = targets))
  support <- all(vapply(targets, function(j)
    all(c(-1, 1) %in% sign(z[common[w[common] > 0], j])), logical(1L)))
  if (extended && support) {
    jx <- cbind(1, z[common, ], abs(z[common, ])/2)
    joint <- function(x) {
      fit <- lm.wfit(x, fair[common, ], w[common])
      stopifnot(fit$rank == ncol(x))
      t(fit$coefficients[6:9, ])
    }
    A["joint_plain", , ] <- joint(jx)
    A["joint_lagged", , ] <- joint(cbind(jx, f[common - 1, ]))
  }
  for (j in targets) {
    id <- intersect(rows, which(is.finite(z[, j])))
    signal <- z[id, j]
    W <- f[id - 1L, ]
    X <- cbind(1, signal, abs(signal) / 2)
    fit <- function(x, use = seq_along(id)) {
      result <- lm.wfit(x[use, , drop = FALSE], fair[id[use], ], w[id[use]])
      stopifnot(result$rank == ncol(x))
      result$coefficients[3, ]
    }
    A["plain", , j] <- fit(X)
    A["lagged_pc", , j] <- fit(cbind(X, W))
    A["paired_change", , j] <- A["lagged_pc", , j] - A["plain", , j]
    if (extended) {
      if (support) {
        ci <- match(common, id)
        A["common_plain", , j] <- fit(X, ci)
        A["common_lagged", , j] <- fit(cbind(X, W), ci)
      }
      A["interaction", , j] <- fit(cbind(X, W, W * signal))
      A["squared_pc", , j] <- fit(cbind(X, W, W^2))
      # Include two lags of the shock and its magnitude on fully observed dates.
      a <- cbind(z[pmax(1, id - 1), j], z[pmax(1, id - 2), j])
      A["pc_plus_history", , j] <- fit(cbind(X, W, a, abs(a)), which(complete.cases(a)))
    }
  }
  A
}

joint_boot <- function(p, block, B, extended) {
  set.seed(243600L + block)
  n <- nrow(p$y)
  a <- joint_fit(p, rep(1, n), extended)
  raw <- array(NA_real_, c(dim(a), B))
  for (i in seq_len(B)) {
    raw[, , , i] <- joint_fit(p, calendar_weights(n, block), extended)
    if (i %% 1000L == 0L) cat("Length", block, "completed", i, "\n")
  }
  groups <- grepl("^(common|joint)_", dimnames(a)[[1L]])
  do.call(rbind, lapply(unique(groups), function(shared) {
    point <- a[groups == shared, , , drop = FALSE]
    draws <- raw[groups == shared, , , , drop = FALSE]
    ok <- apply(is.finite(draws), 4, all)
    if (!shared) stopifnot(all(ok))
    draws <- draws[, , , ok, drop = FALSE]
    tab <- intervals(point, draws)
    avg <- intervals(apply(point, 1:2, mean), apply(draws, c(1:2, 4), mean))
    avg$target <- "average"
    data.frame(block, B, supported = sum(ok), rbind(tab, avg))
  }))
}

# As a diagnostic only, treat the estimated PCs and external series as fixed
# inputs to a joint covariance test, using the raw regressor in each test.
predictability <- function(p) {
  F <- factor_space(p$y, p$pool, 5L)$f
  do.call(rbind, lapply(colnames(p$z)[1:10], function(t) {
    id <- intersect(5:(nrow(F) - 8L), which(is.finite(p$z[, t])))
    lagged <- F[id - 1L, ]
    x <- p$z[id, t]
    do.call(rbind, lapply(c("direction", "magnitude"), function(part) {
      y <- if (part == "direction") x else abs(x)
      stat <- ar_stat(lagged, y, 8L)
      model <- lm(y ~ lagged)
      data.frame(target = t, part, n = length(x), r2 = summary(model)$r.squared, stat,
                 p = pchisq(stat, df = 5, lower.tail = FALSE))
    }))
  }))
}

if (sys.nframe() == 0L) {
  p <- oil_panel(load_panel())
  tab <- predictability(p)
  write.csv(tab, "results/predictability.csv", row.names = FALSE)
  ix <- which(complete.cases(p$z[, targets]))
  stopifnot(length(ix) == 132L, qname(p$key[ix[1]]) == "1975Q1",
            qname(p$key[max(ix)]) == "2007Q4")
  main <- joint_boot(p, 8L, 9999L, TRUE)
  print(subset(main, target == "average"), digits = 3)
  alt <- lapply(c(4L, 12L, 16L), function(b) joint_boot(p, b, 1999L, FALSE))
  write.csv(do.call(rbind, c(list(main), alt)), "results/joint.csv", row.names = FALSE)
}
