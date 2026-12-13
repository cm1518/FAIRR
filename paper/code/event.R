# Time profile of the raw association with magnitude. Same date restrictions
# and units as the response estimates. Also test the two changes together.
source("code/panel.R")
source("code/projection.R")
source("code/timing.R")
event_estimate <- function(p, w) {
  y <- p$y[, c("GDPC1", "UNRATE")]
  f <- factor_space(p$y, p$pool, 5L, w)
  G <- fair_basis()
  phi <- colSums((G %*% solve(crossprod(G), t(G)))[1:4, , drop = FALSE])
  cols <- c("prior", "after", "change_raw", "plain", "lagged", "change_pc",
            "aggregate_plus_pc", "change_incremental")
  profile <- array(0, c(13L, 2L, 4L),
                   dimnames = list(h = -4:8, series = colnames(y), target = targets))
  levels <- array(0, c(length(cols), 2L, 4L),
                  dimnames = list(design = cols, series = colnames(y), target = targets))
  z <- p$z[, targets]
  z[, "technology"] <- tfp_residual(p$tfp, w)
  v <- lagged_conditions(p)
  for (j in targets) {
    ok <- which(is.finite(z[, j]))
    id <- intersect(5:(nrow(y) - 8L), ok)
    x <- z[id, j] / weights_sd(z[ok, j], w[ok])
    X <- cbind(1, x, abs(x) / 2)
    F <- f$f[id - 1L, ]
    A <- v[id, ]
    raw <- do.call(cbind, lapply(-4:8, function(h) y[id + h, ]))
    b <- lm.wfit(X, raw, w[id])$coefficients[3, ]
    profile[, , j] <- matrix(b, 13, 2, byrow = TRUE)
    prior <- colSums(profile[1:4, , j])
    after <- colSums(profile[5:8, , j])
    dep <- Reduce("+", lapply(0:8, function(h) phi[h + 1] * f$f[id + h, ])) %*%
      f$l[, colnames(y)]
    score <- function(d) lm.wfit(d, dep, w[id])$coefficients[3, ]
    plain <- score(X)
    lagged <- score(cbind(X, F))
    aug <- score(cbind(X, A, F))
    levels[, , j] <- rbind(prior, after, after - prior, plain, lagged, lagged - plain,
                            aug, aug - score(cbind(X, A)))
  }
  list(profile = profile, average = apply(levels, 1:2, mean))
}

event_main <- function(p, B = 9999L) {
  set.seed(240830L)
  n <- nrow(p$y)
  a <- event_estimate(p, rep(1, n))
  profile <- array(0, c(dim(a$profile), B))
  average <- array(0, c(dim(a$average), B), dimnames = c(dimnames(a$average), list(NULL)))
  for (i in seq_len(B)) {
    boot <- event_estimate(p, calendar_weights(n))
    profile[, , , i] <- boot$profile
    average[, , i] <- boot$average
    if (i %% 2000L == 0L) cat("Completed", i, "\n")
  }
  dates <- intervals(a$profile, profile)
  pool <- intervals(apply(a$profile, 1:2, mean), apply(profile, c(1:2, 4), mean))
  pool$target <- "average"
  tab <- rbind(dates, pool)
  write.csv(tab, "results/event.csv", row.names = FALSE)
  tests <- list(two_changes = "change_pc", four_changes = c("change_pc", "change_incremental"),
                before_after = c("prior", "after"), four_levels = c("plain", "lagged"),
                all = rownames(a$average))
  families <- do.call(rbind, lapply(names(tests), function(nm) {
    k <- tests[[nm]]
    data.frame(family = nm, simultaneous(a$average[k, , drop = FALSE],
                                          average[k, , , drop = FALSE]))
  }))
  print(subset(families, design %in% c("change_pc","change_incremental")), digits = 3)
  write.csv(families, "results/families.csv", row.names = FALSE)
  invisible(families)
}
if (sys.nframe() == 0L) event_main(load_panel())
