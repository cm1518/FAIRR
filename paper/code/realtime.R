# Dated forecasts and realizations, with no filtering of either outcome.
# Score one-year changes from t-1 to t+3 on the same origins and weights.
source("code/panel.R")
source("code/projection.R")

real_time_panel <- function(p) {
  x <- read.csv("cache/realtime.csv")
  dates <- 4L * 1969L + 0:195
  stopifnot(identical(x$shock, qname(dates)), identical(x$survey, qname(dates - 1L)),
            identical(x$vintage, qname(dates + 4L)),
            identical(x$shock[!complete.cases(x)], c("1969Q2", "1969Q3", "1969Q4",
                                                         "1970Q2", "1974Q4", "1995Q1")))
  x <- x[match(qname(p$key), x$shock), ]
  survey <- with(x, cbind(GDPC1 = 100 * log(g6 / g2), UNRATE = u6 - u2))
  actual <- with(x, cbind(GDPC1 = 100 * log(g_end / g_start), UNRATE = u_end - u_start))
  list(survey = survey, actual = actual, available = complete.cases(survey, actual),
       gdp_era = p$key >= 1992L * 4L + 1L)
}

forecast_fit <- function(p, rt, w) {
  f <- factor_space(p$y, p$pool, 5L, w)$f
  z <- p$z[, targets]
  z[, "technology"] <- tfp_residual(p$tfp, w)
  designs <- c("forecast", "actual", "error", "forecast_pc", "actual_pc", "error_pc",
               "actual_spf", "actual_both", "linear_forecast")
  res <- array(NA_real_, c(length(designs), 2, 4, 2),
               dimnames = list(design = designs, series = colnames(rt$actual),
                               target = targets, period = c("full", "gdp_era")))
  for (j in targets) {
    ok <- is.finite(z[, j])
    x <- z[, j] / weights_sd(z[ok, j], w[ok])
    for (k in 1:2) {
      id <- which(ok & rt$available & (k == 1L | rt$gdp_era))
      if (!all(c(1, -1) %in% sign(x[id[w[id] > 0]]))) next
      X <- cbind(1, x[id], abs(x[id])/2)
      S <- rt$survey[id, ]
      Y <- rt$actual[id, ]
      F <- f[id - 1L, ]
      # Keep the draw only if all four shocks have both signs and a
      # full-rank design in this subsample, even for the largest control set.
      full <- cbind(X, S, F)
      if (qr(full[w[id] > 0, , drop = FALSE] * sqrt(w[id][w[id] > 0]))$rank < ncol(full))
        next
      score <- function(A, B, row = 3L) {
        fit <- lm.wfit(A, B, w[id])
        stopifnot(fit$rank == ncol(A))
        fit$coefficients[row, ]
      }
      # Forecast + forecast error = outcome, separately for each sign and draw.
      pair <- function(A) matrix(score(A, cbind(S, Y, Y - S)), ncol = 2L, byrow = TRUE)
      res[, , j, k] <- rbind(pair(X), pair(cbind(X, F)), score(cbind(X, S), Y),
                             score(cbind(X, S, F), Y), score(X[, 1:2], S, 2L))
    }
  }
  res
}

if (sys.nframe() == 0L) {
  p <- load_panel()
  rt <- real_time_panel(p)
  n <- nrow(p$y)
  B <- 9999L
  set.seed(240830L)
  point <- forecast_fit(p, rt, rep(1, n))
  stopifnot(all(is.finite(point)))
  raw <- array(NA_real_, c(dim(point), B), dimnames = c(dimnames(point), list(NULL)))
  for (i in seq_len(B)) {
    raw[, , , , i] <- forecast_fit(p, rt, calendar_weights(n))
    if (i %% 1000L == 0L) cat("Survey", i, "\n")
  }
  tab <- lapply(1:2, function(k) {
    a <- point[, , , k, drop = FALSE]
    eligible <- rt$available & (k == 1L | rt$gdp_era)
    N <- colSums(is.finite(p$z[eligible, targets]))
    ok <- apply(is.finite(raw[, , , k, ]), 4L, all)
    b <- raw[, , , k, ok, drop = FALSE]
    stopifnot(sum(ok) > .95 * B)
    each <- intervals(a, b)
    pooled <- intervals(apply(a, c(1, 2, 4), mean), apply(b, c(1, 2, 4, 5), mean))
    pooled$target <- "average"
    z <- rbind(each, pooled)
    # Two-outcome family for the survey implication, separately by sample.
    ix <- which(z$target == "average" & z$design == "forecast")
    avg <- rowMeans(a["forecast", , , 1])
    boot <- apply(b["forecast", , , 1, ], c(1, 3), mean)
    band <- simultaneous(array(avg, dim = 2L, dimnames = list(series = names(avg))), boot)
    stopifnot(identical(z$series[ix], band$series),
              max(abs(band$estimate - z$estimate[ix])) < 1e-9)
    for (v in c("critical", "lo_joint", "hi_joint", "p_adj")) {
      z[[v]] <- NA_real_
      z[[v]][ix] <- band[[v]]
    }
    data.frame(z, n = unname(N[z$target]), B, supported = sum(ok))
  })
  tab <- do.call(rbind, tab)
  print(subset(tab, target == "average"), digits = 3)
  write.csv(tab, "results/realtime.csv", row.names = FALSE)
}
