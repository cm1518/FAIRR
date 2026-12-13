# Leave contiguous stretches of shock dates out of both factor estimation and
# response fitting. No held-out outcomes enter their own fitted coefficients.
# The exercise conditions on realized shock measures. It is not a forecast.
forecast_block <- function(p, target, train, test, train_calendar, H = 8L) {
  y <- p$y
  w <- as.numeric(train_calendar)
  vars <- c("GDPC1", "UNRATE")
  z <- p$z[, target]
  if (target == "technology") z <- tfp_residual(p$tfp, w)
  F <- factor_space(y, p$pool, 5L, w)
  G <- fair_basis(H)
  phi <- colSums((G %*% solve(crossprod(G), t(G)))[1:4, , drop = FALSE])
  id <- c(train, test)
  tr <- seq_along(train)
  te <- length(train) + seq_along(test)
  obs <- Reduce("+", lapply(0:3, function(h) y[id + h, vars, drop = FALSE]))
  # Linear map from the fitted horizon-specific slopes to the four-quarter sum.
  common <- F$f %*% F$l[, vars]
  smooth <- Reduce("+", lapply(0:H, function(h) phi[h + 1] * common[id + h, ]))
  x <- cbind(signed = z[id], magnitude = abs(z[id]) / 2)
  out <- lapply(c(FALSE, TRUE), function(with_pc) {
    W <- matrix(1, length(id), 1L)
    if (with_pc) W <- cbind(W, F$f[id - 1L, ])
    # Residualize the signals and both outcomes using the training sample.
    joint <- cbind(x, obs, smooth)
    r <- joint - W %*% lm.fit(W[tr, , drop = FALSE], joint[tr, ])$coefficients
    xhat <- r[, 1:2]
    Z <- r[tr, 5:6]
    fit <- function(k) {
      coef <- lm.fit(xhat[tr, 1:k, drop = FALSE], Z)$coefficients
      r[te, 3:4, drop = FALSE] - xhat[te, 1:k, drop = FALSE] %*% coef
    }
    list(controls = with_pc, residual = r[te, ], baseline = r[te, 3:4],
         symmetric = fit(1L), asymmetric = fit(2L))
  })
  list(id = test, z = z[test], out = out)
}

blocked <- function(p, target, folds = 6L) {
  n <- nrow(p$y)
  H <- 8L
  id <- intersect(5:(n - H), which(is.finite(p$z[, target])))
  group <- cut(seq_along(id), folds, labels = FALSE)
  chunks <- lapply(seq_len(folds), function(g) {
    test <- id[group == g]
    # Every score uses observations from t-4 through t+8. Add two quarters
    # for double differencing and four after the test block for the TFP AR.
    bad <- (min(test) - 6L):(max(test) + H + 4L)
    training <- id[id + H < min(bad) | id - 4L > max(bad)]
    train_cal <- !seq_len(n) %in% bad
    stopifnot(all(train_cal[training]), !any(train_cal[test]), length(training) > 20L)
    forecast_block(p, target, training, test, train_cal)
  })
  stopifnot(identical(as.integer(unlist(lapply(chunks, "[[", "id"))), id))
  sd_x <- sd(unlist(lapply(chunks, "[[", "z")))
  do.call(rbind, lapply(1:2, function(k) {
    gather <- function(name) do.call(rbind, lapply(chunks, function(b) b$out[[k]][[name]]))
    z <- gather("residual")
    # Pool residual moments rather than averaging six ratios. Scaling here
    # affects reporting units only, after calculation of the prediction errors.
    b <- lm.fit(z[, 1:2], z[, 3:6])$coefficients * sd_x
    loss0 <- colMeans(gather("baseline")^2)
    loss1 <- colMeans(gather("symmetric")^2)
    loss2 <- colMeans(gather("asymmetric")^2)
    data.frame(target, folds, n = length(id), controls = k == 2L,
               series = c("GDPC1", "UNRATE"), gap_direct = b[2, 1:2], gap_fair = b[2, 3:4],
               baseline = loss0, symmetric = loss1, asymmetric = loss2,
               gain_percent = 100 * (1 - loss2 / loss1), row.names = NULL)
  }))
}
if (sys.nframe() == 0L) {
  source("code/panel.R")
  source("code/projection.R")
  p <- load_panel()
  out <- do.call(rbind, lapply(c(4L, 6L, 8L), function(n)
    do.call(rbind, lapply(targets, function(t) blocked(p, t, n)))))
  print(subset(out, folds == 6), digits = 3)
  write.csv(out, "results/holdout.csv", row.names = FALSE)
}
