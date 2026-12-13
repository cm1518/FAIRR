# Exact omitted-variable accounting and direct checks on the signal's link to
# the corresponding policy or technology variable. Only the latter are bootstrapped here.
source("code/panel.R")
source("code/projection.R")
source("code/conditional.R")
source("code/oil.R")
p <- oil_panel(load_panel())
n <- nrow(p$y)
pc <- factor_space(p$y, p$pool, 5L)
G <- fair_basis()
phi <- colSums((G %*% solve(crossprod(G), t(G)))[1:4, , drop = FALSE])
activity <- c("GDPC1", "UNRATE")
decomp <- do.call(rbind, lapply(targets, function(t) {
  id <- intersect(5:(n - 8L), which(is.finite(p$z[, t])))
  z <- units(p$z[, t])[id]
  x <- cbind(1, z, abs(z) / 2)
  W <- pc$f[id - 1, ]
  r <- Reduce("+", lapply(0:8, function(h) phi[h + 1L] * pc$f[id + h, ])) %*% pc$l[, activity]
  load <- lm.fit(x, W)$coefficients[3, ]
  b <- lm.fit(cbind(x, W), r)$coefficients
  omitted <- load * b[4:8, ]
  stopifnot(max(abs(lm.fit(x, r)$coefficients[3, ] - b[3, ] - colSums(omitted))) < 1e-10)
  data.frame(target = t, component = 1:5, omitted, row.names = NULL)
}))
write.csv(decomp, "results/decomposition.csv", row.names = FALSE)
corr <- cor(pc$f, p$y)
write.csv(data.frame(series = colnames(corr), abs(t(corr)), row.names = NULL),
          "results/factor_correlations.csv", row.names = FALSE)
# Measure the average slope, conditional on lagged factors. Estimate it
# allowing asymmetry. The average is (response(+1) - response(-1))/2.
links <- c(monetary = "FEDFUNDS", fiscal = "GCEC1", technology = "OPHNFB", oil = "OILPRICEx")
reference <- function(w) {
  fac <- factor_space(p$y, p$pool, 5L, w)
  Z <- p$z[, targets]
  Z[, "technology"] <- tfp_residual(p$tfp, w)
  B <- array(NA_real_, c(4, 3, 2, 3),
             dimnames = list(target = targets, h = c("0", "3", "7"),
                             model = c("raw", "common"), kind = c("slope", "up", "down")))
  P <- G %*% solve(crossprod(G), t(G))
  for (t in targets) {
    ok <- which(is.finite(Z[, t]))
    id <- intersect(5:(n - 8L), ok)
    s <- weights_sd(Z[ok, t], w[ok])
    z <- Z[id, t] / s
    X <- cbind(1, z, abs(z) / 2, fac$f[id - 1, ])
    Y <- cbind(p$y[, links[t]], fac$f %*% fac$l[, links[t]])
    yy <- do.call(cbind, lapply(0:8, function(h) Y[id + h, ]))
    b <- lm.wfit(X, yy, w[id])$coefficients
    for (j in 1:2) {
      # Only the common component uses the FAIR restriction.
      slope <- t(b[2:3, seq(j, ncol(yy), by = 2)])
      if (j == 2L) slope <- P %*% slope
      v <- apply(slope, 2, cumsum)[c(1, 4, 8), ]
      B[t, , j, ] <- cbind(v[, 1], v[, 1] + v[, 2]/2, -v[, 1] + v[, 2]/2)
    }
  }
  B
}
set.seed(240830L)
est <- reference(rep(1, n))
B <- 9999L
draw <- array(0, c(dim(est), B))
for (i in seq_len(B)) draw[, , , , i] <- reference(calendar_weights(n))
result <- intervals(est, draw)
result$series <- unname(links[result$target])
write.csv(result, "results/reference.csv", row.names = FALSE)
print(subset(result, kind == "slope" & ((target == "fiscal" & h == "7") |
                                       (target != "fiscal" & h == "0"))), digits = 3)
