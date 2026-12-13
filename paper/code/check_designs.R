# One-at-a-time changes to the projection estimator. The unadjusted and
# predetermined-control columns are compared on the same rows in each design.
source("code/panel.R")
source("code/projection.R")
source("code/oil.R")
source("code/conditional.R")
p <- oil_panel(load_panel())
columns <- c("GDPC1", "UNRATE")
n <- nrow(p$y)
record <- function(label, d = p, shocks = targets, ...) {
  do.call(rbind, lapply(c(FALSE, TRUE), function(adj) {
    z <- conditional_columns(d, series = columns, controls = adj, shocks = shocks, ...)
    a <- z[c("0", "3", "7"), , "gap", , drop = FALSE]
    data.frame(method = label, adjusted = adj,
               expand.grid(dimnames(a), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE),
               gap = c(a))
  }))
}
res <- list(record("baseline"), record("r2", r = 2L), record("r3", r = 3L),
            record("r4", r = 4L), record("r6", r = 6L), record("r8", r = 8L),
            record("r12", r = 12L), record("two_controls", number_controls = 2L),
            record("one_control", number_controls = 1L), record("pc_lags_2", lags = 2L),
            record("pc_lags_4", lags = 4L), record("direct", direct = TRUE),
            record("free_lags", basis = fair_basis(K = Inf)),
            record("four_bases", basis = fair_basis(K = 4L)),
            record("twelve_lags", basis = fair_basis(H = 12L, K = 4L)),
            record("sixteen_lags", basis = fair_basis(H = 16L, K = 5L)),
            record("all_series", pool = colnames(p$y)),
            record("different_measures", shocks = c("bs", "bzp", "bzk", "jk", "surprise")),
            record("common_dates", fit_rows = which(rowSums(is.finite(p$z[, targets])) == 4L)),
            record("quarter_effects", calendar = model.matrix(~factor(p$key %% 4))[, -1]))
# The largest observation is chosen by the signal alone. Remove outcomes at
# all t whose [t-4,t+H] window could overlap it. This broad exclusion also
# drops dates from factor extraction and reestimates the TFP equation.
for (t in targets) {
  episodes <- list(largest = which.max(abs(p$z[, t])),
                   early1980s = which(p$key >= 4*1980 & p$key < 4*1983),
                   crisis = which(p$key >= 4*2007 + 3 & p$key <= 4*2009 + 1))
  episodes$both_episodes <- c(episodes$early1980s, episodes$crisis)
  for (label in names(episodes)) {
    dates <- episodes[[label]]
    w <- as.numeric(!seq_len(n) %in% c(outer(dates, 0:4, "+")))
    hold <- as.numeric(!seq_len(n) %in% c(outer(dates, -8:4, "+")))
    res[[length(res) + 1L]] <- record(label, shocks = t, w = w, fit_w = hold, fixed_sd = TRUE)
  }
}
# Split signs before adding up the monthly observations in a quarter.
# Keep the original units of one quarterly standard deviation.
m <- read.csv("cache/monthly.csv")
for (t in c("monetary", "oil")) {
  var <- if (t == "monetary") "money_romerromer" else "oil_kanzig21"
  z <- p$z[, t]
  id <- intersect(5:(n - 8L), which(is.finite(z)))
  a <- quarter_sum(pmax(m[, var], 0), m$month, p$key)[id]
  b <- quarter_sum(pmin(m[, var], 0), m$month, p$key)[id]
  stopifnot(max(abs(a + b - z[id])) < 1e-12)
  fac <- factor_space(p$y, p$pool, 5L)
  G <- fair_basis()
  P <- G %*% solve(crossprod(G), t(G))
  y <- fac$f %*% fac$l[, columns]
  for (adj in c(FALSE, TRUE)) {
    X <- cbind(1, a, b)
    if (adj) X <- cbind(X, fac$f[id - 1, ])
    slopes <- vapply(0:8, function(h) {
      co <- lm.fit(X, y[id + h, ])$coefficients
      co[2, ] - co[3, ]
    }, numeric(2))
    responses <- apply(P %*% t(slopes), 2, cumsum)
    res[[length(res) + 1L]] <- data.frame(method = "monthly_split", adjusted = adj,
        h = rep(c("0", "3", "7"), 2L), series = rep(columns, each = 3L),
        kind = "gap", target = t, gap = c(responses[c(1, 4, 8), ]) * sd(z, na.rm = TRUE))
  }
}
tab <- do.call(rbind, res)
write.csv(tab, "results/robustness.csv", row.names = FALSE)
allfour <- subset(tab, h == "3" & target %in% targets & method != "monthly_split")
check <- aggregate(gap ~ adjusted + method + series, allfour, mean)
print(round(xtabs(gap ~ method + adjusted + series, check), 3))
print(subset(tab, h == "3" & method == "different_measures"), digits = 3)
