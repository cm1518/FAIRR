# Validate with raw cumulative outcomes, without factor projection of Y or
# FAIR restrictions across horizons. Keep the same dates and lagged controls.
source("code/panel.R")
source("code/projection.R")
source("code/oil.R")
p <- oil_panel(load_panel())
n <- nrow(p$y)
vars <- c("GDPC1", "UNRATE")
checks <- c("direct", "odd_size", "quadratic", "two_lags", "four_lags")
naive <- function(w) {
  fac <- factor_space(p$y, p$pool, 5L, w)
  Z <- p$z[, targets]
  Z[, "technology"] <- tfp_residual(p$tfp, w)
  res <- array(0, c(length(checks), 2L, 4L),
               dimnames = list(method = checks, series = vars, target = targets))
  for (t in targets) {
    ok <- which(is.finite(Z[, t]))
    id <- intersect(5:(n - 8L), ok)
    z <- Z[id, t] / weights_sd(Z[ok, t], w[ok])
    y <- Reduce("+", lapply(0:3, function(h) p$y[id + h, vars]))
    X <- cbind(1, z, abs(z)/2, fac$f[id - 1L, ])
    coef <- function(x) lm.wfit(x, y, w[id])$coefficients[3, ]
    # x|x| is odd and cancels at +1 and -1. For a quadratic response the
    # relevant contrast is the sum of the |x|/2 and x^2/2 coefficients.
    y2 <- lm.wfit(cbind(X, z^2/2), y, w[id])$coefficients
    two <- cbind(X, fac$f[id - 2L, ])
    four <- cbind(two, fac$f[id - 3L, ], fac$f[id - 4L, ])
    res[, , t] <- rbind(coef(X), coef(cbind(X, z * abs(z))),
                         y2[3, ] + y2[nrow(y2), ], coef(two), coef(four))
  }
  res
}
set.seed(240830L)
B <- 9999L
est <- naive(rep(1, n))
draw <- array(0, c(dim(est), B))
for (i in seq_len(B)) draw[, , , i] <- naive(calendar_weights(n))
tab <- intervals(est, draw)
pooled <- intervals(apply(est, c(1, 2), mean), apply(draw, c(1, 2, 4), mean))
pooled$target <- "average"
print(pooled, digits = 3)
write.csv(rbind(tab, pooled), "results/unpooled.csv", row.names = FALSE)
