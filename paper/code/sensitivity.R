# Sensitivity to factor dimension, lag restrictions, episode inclusion and timing.
source("code/panel.R")
source("code/projection.R")
source("code/oil.R")
p <- oil_panel(load_panel())
n <- nrow(p$y)
x <- t(apply(p$z, 2L, support))
z <- data.frame(target = rownames(x), x, row.names = NULL)
for (j in c("first", "last", "extreme")) z[, j] <- qname(p$key[z[, j]])
z$n_distributed <- z$n - 8L
z$n_projection <- colSums(is.finite(p$z[5L:(n - 8L), , drop = FALSE]))
write.csv(z, "results/support.csv", row.names = FALSE)
eigs <- factor_space(p$y, p$pool, 5L)$eigen
write.csv(data.frame(component = seq_along(eigs), eigenvalue = eigs,
                     share = eigs / sum(eigs), cumulative = cumsum(eigs) / sum(eigs)),
          "results/eigenvalues.csv", row.names = FALSE)

# Remove all outcome dates whose distributed-lag regressor includes the
# specified dates, and reestimate the factor space on the retained panel.
omit_dates <- function(panel, target, dates, H = 8L) {
  bad <- unique(c(outer(dates, 0:H, "+")))
  w <- as.numeric(!seq_len(nrow(panel$y)) %in% bad)
  # Drop excluded TFP dates also from all AR lag windows that use them.
  # Hold the original shock standard deviation fixed for like-unit comparisons.
  estimate(panel, shocks = target, w = w, fixed_sd = TRUE)
}
record <- function(z, method, model = "factor") {
  d <- z[c("0", "3", "7"), outcomes, , , model, drop = FALSE]
  data.frame(method, expand.grid(dimnames(d), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE),
             estimate = as.numeric(d))
}
a <- estimate(p, direct = TRUE)
base <- rbind(record(a, "main"), record(a, "no_pool", "direct"),
              record(estimate(p, r = 2L), "r2"),
              record(estimate(p, r = 8L), "r8"),
              record(estimate(p, r = 12L), "r12"),
              record(estimate(p, pool = colnames(p$y)), "full_pool"),
              record(estimate(p, basis = fair_basis(K = Inf)), "free_lags"),
              record(estimate(p, basis = fair_basis(K = 4L)), "four_bases"),
              record(estimate(p, basis = fair_basis(K = 2L, width = 3)), "two_bases"),
              record(estimate(p, basis = fair_basis(H = 12L, K = 4L)), "twelve_lags"),
              record(estimate(p, basis = fair_basis(H = 16L, K = 5L)), "sixteen_lags"))
common <- p
inside <- rowSums(is.finite(p$z[, targets])) == length(targets)
common$z[!inside, targets] <- NA
# Keep the original AR residual at the new sample endpoints.
common$z <- cbind(common$z[, -match("technology", colnames(common$z))],
                  tfp_common = common$z[, "technology"])
named <- replace(targets, 3L, "tfp_common")
r <- estimate(common, shocks = named)
dimnames(r)$target <- targets
base <- rbind(base, record(r, "common_dates"))
for (t in targets) {
  episodes <- list(largest = which.max(abs(p$z[, t])),
                   early1980s = which(p$key >= 4*1980 & p$key < 4*1983),
                   crisis = which(p$key >= 4*2007 + 3 & p$key <= 4*2009 + 1))
  episodes$both_episodes <- c(episodes$early1980s, episodes$crisis)
  for (k in names(episodes))
    base <- rbind(base, record(omit_dates(p, t, episodes[[k]]), k))
}
# Replace the sign of the quarterly sum with separate sums of monthly positive
# and negative readings. Maintain the standard deviation of the quarterly sum.
month <- read.csv("cache/monthly.csv")
for (t in c("monetary", "oil")) {
  src <- if (t == "monetary") "money_romerromer" else "oil_kanzig21"
  scale <- sd(p$z[, t], na.rm = TRUE)
  pos <- quarter_sum(pmax(month[[src]], 0), month$month, p$key) / scale
  neg <- quarter_sum(pmin(month[[src]], 0), month$month, p$key) / scale
  stopifnot(max(abs(pos + neg - p$z[, t] / scale), na.rm = TRUE) < 1e-12)
  basis <- fair_basis()
  id <- history_rows(pos, 8L)
  fac <- factor_space(p$y, p$pool, 5L)
  reg <- cbind(1, embed(pos, 9L)[id - 8, ] %*% basis, embed(neg, 9L)[id - 8, ] %*% basis)
  b <- lm.fit(reg, fac$f[id, ])$coefficients
  slopes <- list(plus = basis %*% b[2:5, ], minus = basis %*% b[6:9, ])
  res <- a[, , , t, "factor", drop = FALSE]
  res[] <- reconstruct(slopes, fac$l, p$codes)
  base <- rbind(base, record(res, "monthly_split"))
}
write.csv(base, "results/distributed/sensitivity.csv", row.names = FALSE)
grid <- subset(base, h == "3" & series == "GDPC1" & kind == "gap")
print(round(xtabs(estimate ~ method + target, grid), 3))

# Report the entire range of leave-one-innovation-out estimates. Dates without
# news are retained so the range also covers ordinary outcome blocks.
drop <- lapply(targets, function(t) {
  ix <- which(is.finite(p$z[, t]))
  do.call(rbind, lapply(ix, function(i) {
    e <- omit_dates(p, t, i)
    data.frame(target = t, date = qname(p$key[i]),
               series = c("GDPC1", "UNRATE"),
               gap = unname(e["3", c("GDPC1", "UNRATE"), "gap", t, 1]))
  }))
})
write.csv(do.call(rbind, drop), "results/distributed/deletion.csv", row.names = FALSE)
