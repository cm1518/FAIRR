# Aggregate the finished Monte Carlo CSVs. Each independent dataset is one unit
# for the uncertainty of average pointwise coverage and squared-error loss.
args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args)) args[[1]] else "validation/results/mc"
read <- function(name) read.csv(file.path(dir, paste0(name, ".csv")))
s <- read("status")
d <- read("diagnostics")
e <- read("estimates")
e <- e[grepl("^h[0-9]+$", e$target), ]
e$error <- e$estimate - e$truth
e$covered <- e$lower <= e$truth & e$truth <= e$upper
e$squared_error <- e$error^2

d$flag <- with(d, divergences > 0 | depth_hits > 0 | !is.finite(min_ebfmi) | min_ebfmi < .3 |
  !is.finite(max_rhat) | max_rhat >= 1.01 |
  !is.finite(min_bulk_ess) | min_bulk_ess < 400 |
  !is.finite(min_tail_ess) | min_tail_ess < 400)
key <- c("design", "method", "side", "replication")
e <- merge(e, d[c(key, "flag")], by = key, all.x = TRUE)
stopifnot(all(!is.na(e$flag[e$method != "joint_ols"])))
mcse <- function(x) sd(x) / sqrt(length(x))
peak_h <- function(design, side) {
  if (design == "two_humps") return(c("h3", "h8"))
  if (design == "asymmetric_split" && side == "negative") return("h6")
  "h3"
}
clusters <- list()
ordinates <- list()
groups <- split(e, interaction(e$design, e$method, e$side, drop = TRUE))
for (g in groups) {
  id <- g[1, c("design", "method", "side")]
  attempted <- length(unique(s$replication[s$design == id$design]))
  completed <- length(unique(g$replication))
  flagged <- if (id$method == "joint_ols") NA_integer_ else length(unique(g$replication[g$flag]))
  stopifnot(all(table(g$replication) == 13L))
  info <- cbind(id, attempted, completed, failures = attempted - completed,
                hmc_flagged = flagged)
  slices <- list(all_completed = g)
  if (id$method != "joint_ols") slices$diagnostic_qualified <- g[!g$flag, ]
  for (label in names(slices)) {
    x <- slices[[label]]
    if (!nrow(x)) {
      clusters[[length(clusters) + 1L]] <- cbind(info, subset = label, denominator = 0L,
        coverage = NA_real_, coverage_mcse = NA_real_, rmse = NA_real_, rmse_mcse = NA_real_)
      next
    }
    replication <- aggregate(cbind(covered, squared_error) ~ replication, x, mean)
    rmse <- sqrt(mean(replication$squared_error))
    clusters[[length(clusters) + 1L]] <- cbind(info, subset = label, denominator = nrow(replication),
      coverage = mean(replication$covered), coverage_mcse = mcse(replication$covered),
      rmse, rmse_mcse = mcse(replication$squared_error) / (2 * rmse))
    for (target in peak_h(id$design, id$side)) {
      y <- x[x$target == target, ]
      ci <- binom.test(sum(y$covered), nrow(y))$conf.int
      rmse <- sqrt(mean(y$squared_error))
      ordinates[[length(ordinates) + 1L]] <- cbind(info, subset = label, denominator = nrow(y),
        target, truth = y$truth[1], mean = mean(y$estimate), mean_mcse = mcse(y$estimate),
        rmse, rmse_mcse = mcse(y$squared_error) / (2 * rmse),
        coverage = mean(y$covered), coverage_mcse = mcse(y$covered),
        coverage_lo = ci[1], coverage_hi = ci[2])
    }
  }
}
write.csv(do.call(rbind, clusters), file.path(dir, "curve_recovery.csv"), row.names = FALSE)
write.csv(do.call(rbind, ordinates), file.path(dir, "fixed_ordinates.csv"), row.names = FALSE)
