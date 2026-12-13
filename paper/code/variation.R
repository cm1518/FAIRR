# Keep separate the fraction of variation retained in |x| and the change in
# its coefficient. An exact decomposition attributes the latter by period.
source("code/panel.R")
source("code/projection.R")
p <- load_panel()
pc <- factor_space(p$y, p$pool, 5L)
G <- fair_basis()
phi <- colSums((G %*% solve(crossprod(G), t(G)))[1:4, , drop = FALSE])
vars <- c("GDPC1", "UNRATE")
tab <- do.call(rbind, lapply(targets, function(j) {
  id <- intersect(5:(nrow(p$y) - 8L), which(is.finite(p$z[, j])))
  x <- units(p$z[, j])[id]
  q <- abs(x)/2
  v <- pc$f[id - 1L, ]
  y <- Reduce("+", lapply(0:8, function(h) phi[h + 1L] * pc$f[id + h, ])) %*% pc$l[, vars]
  old <- lm.fit(cbind(1, x), q)$residuals
  new <- lm.fit(cbind(1, x, v), q)$residuals
  full <- lm.fit(cbind(1, x, q, v), y)$coefficients
  b <- lm.fit(cbind(1, x, q), y)$coefficients[3, ]
  # Center the fitted preexisting component on this shock's estimation dates.
  pred <- scale(v %*% full[4:8, ], center = TRUE, scale = FALSE)
  a <- old * pred / sum(old^2)
  stopifnot(max(abs(colSums(a) - b + full[3, ])) < 1e-10)
  dates <- p$key[id]
  group <- ifelse(dates >= 4*1980 & dates < 4*1983, "early",
                  ifelse(dates >= 4*2007 + 3 & dates <= 4*2009 + 1, "crisis", "other"))
  data.frame(target = j, n = length(id), retained = sum(new^2)/sum(old^2),
             largest = max(new^2)/sum(new^2), high_date = qname(dates[which.max(new^2)]),
             series = vars, omitted = colSums(a),
             early = colSums(a[group == "early", , drop = FALSE]),
             crisis = colSums(a[group == "crisis", , drop = FALSE]),
             other = colSums(a[group == "other", , drop = FALSE]), row.names = NULL)
}))
write.csv(tab, "results/variation.csv", row.names = FALSE)
print(tab, digits = 3)
print(aggregate(cbind(omitted, early, crisis, other) ~ series, tab, mean), digits = 3)
