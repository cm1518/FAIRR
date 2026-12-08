# Rscript --vanilla validation/corrected/mc_compare.R [archived_mc] [baseline_k2] [final_mc] [output]
# Pointwise/curve comparisons use a paired delta-method MCSE across independent
# datasets. All finite returned fits enter the primary summaries. Conditional
# sensitivity tables describe fits passing the fixed diagnostic thresholds.
args <- commandArgs(trailingOnly = TRUE)
root <- "validation/corrected/results"
paths <- c("validation/results/mc", file.path(root, "baseline_k2"), file.path(root, "final_mc"), root)
paths[seq_along(args)] <- args
dir.create(paths[4], recursive = TRUE, showWarnings = FALSE)
read <- function(i, what) read.csv(file.path(paths[i], paste0(what, ".csv")), stringsAsFactors = FALSE)
write <- function(x, name) write.csv(x, file.path(paths[4], paste0("mc_", name, ".csv")), row.names = FALSE)
group <- function(x, by) split(x, interaction(x[by], drop = TRUE, lex.order = TRUE))
bind <- function(x) do.call(rbind, x)
rows <- c("design", "method", "side")
pair <- c("design", "replication", "data_seed", "method", "side")
old <- rbind(read(1, "estimates"), read(2, "estimates"))
new <- read(3, "estimates")
old_status <- rbind(read(1, "status"), read(2, "status"))
new_status <- read(3, "status")
status_key <- c("design", "replication", "method", "data_seed", "seed")
matched_status <- merge(old_status[status_key], new_status[status_key], by = status_key)
stopifnot(nrow(matched_status) == nrow(new_status), !anyDuplicated(new_status[status_key]),
          !anyDuplicated(old_status[status_key]))
failed <- function(x) !is.na(x$error) & nzchar(x$error)
attempted <- function(status, design, method) {
  s <- status[status$design == design & status$method == if (method == "joint_ols") "exofair" else method, ]
  c(attempts = nrow(s), failures = if (method == "joint_ols") 0L else sum(failed(s)))
}
flag <- function(d) with(d, divergences > 0 | depth_hits > 0 | !is.finite(min_ebfmi) | min_ebfmi < .3 |
  !is.finite(max_rhat) | max_rhat >= 1.01 | !is.finite(min_bulk_ess) | min_bulk_ess < 400 |
  !is.finite(min_tail_ess) | min_tail_ess < 400)
diagnose <- function(d, arm) {
  d$flag <- flag(d)
  d$arm <- arm
  g <- group(d, c("arm", rows))
  bind(lapply(g, function(z) {
    output <- cbind(z[1, c("arm", rows)], completed_fits = nrow(z), hmc_flagged = sum(z$flag),
      divergent_fits = sum(z$divergences > 0), divergent_draws = sum(z$divergences),
      depth_fits = sum(z$depth_hits > 0), ebfmi_fits = sum(z$min_ebfmi < .3),
      rhat_fits = sum(z$max_rhat >= 1.01 | !is.finite(z$max_rhat)),
      ess_fits = sum(z$min_bulk_ess < 400 | z$min_tail_ess < 400 |
                      !is.finite(z$min_bulk_ess) | !is.finite(z$min_tail_ess)),
      draws = sum(z$draws))
    for (object in c("component", "curve")) {
      cols <- paste0(object, c("_rhat", "_bulk", "_tail"))
      output[[paste0(object, "_diagnostic_fits")]] <- if (all(cols %in% names(z))) {
        x <- z[cols]
        sum(!is.finite(x[[1]]) | !is.finite(x[[2]]) | !is.finite(x[[3]]) |
              x[[1]] >= 1.01 | x[[2]] < 400 | x[[3]] < 400)
      } else NA_integer_
    }
    output
  }))
}
od <- rbind(read(1, "diagnostics"), read(2, "diagnostics"))
nd <- read(3, "diagnostics")
write(rbind(diagnose(od, "original"), diagnose(nd, "corrected")), "diagnostics")
flag_by_dataset <- function(d) aggregate(list(flag = flag(d)), d[c("design", "method", "replication")], any)
both_flags <- merge(flag_by_dataset(od), flag_by_dataset(nd), by = c("design", "method", "replication"),
                    suffixes = c("_original", "_corrected"))
write(bind(lapply(group(both_flags, c("design", "method")), function(g) {
  change <- as.numeric(g$flag_corrected) - as.numeric(g$flag_original)
  cbind(g[1, c("design", "method")], paired_datasets = nrow(g), originally_flagged = sum(g$flag_original),
        corrected_flagged = sum(g$flag_corrected), flags_resolved = sum(change == -1),
        new_flags = sum(change == 1), change_in_rate = mean(change), change_mcse = sd(change)/sqrt(length(change)))
})), "paired_flags")
shocks <- merge(rbind(read(1, "shock"), read(2, "shock")), read(3, "shock"),
                by = c("design", "method", "replication", "data_seed"), suffixes = c("_original", "_corrected"))
write(bind(lapply(group(shocks, "design"), function(g) {
  cbind(g[1, "design", drop=FALSE], matched = nrow(g), lag_changes = sum(g$lag_original != g$lag_corrected),
        median_lag = median(g$lag_corrected), mean_correlation_original = mean(g$correlation_original),
        mean_correlation_corrected = mean(g$correlation_corrected),
        mean_shock_rmse_original = mean(g$rmse_original), mean_shock_rmse_corrected = mean(g$rmse_corrected))
})), "shock_recovery")

loss <- function(x) transform(x, error = estimate - truth, mse = (estimate - truth)^2,
                              covered = as.numeric(lower <= truth & truth <= upper), width = upper - lower)
mcse <- function(x) sd(x) / sqrt(length(x))
influence_rmse <- function(squared) {
  r <- sqrt(mean(squared))
  if (r > 0) (squared - mean(squared)) / (2 * r) else rep(0, length(squared))
}
curve_loss <- function(x) {
  stopifnot(all(table(interaction(x[pair], drop = TRUE)) == 13L))
  aggregate(x[c("error", "mse", "covered", "width")], x[pair], mean)
}
compare <- function(x, y, subgroups) {
  join <- c(pair, setdiff(subgroups, rows))
  stopifnot(!anyDuplicated(x[join]), !anyDuplicated(y[join]))
  z <- merge(x, y, by = join, suffixes = c("_original", "_corrected"))
  bind(lapply(group(z, subgroups), function(g) {
    if ("truth_original" %in% names(g)) stopifnot(isTRUE(all.equal(g$truth_original, g$truth_corrected)))
    reported <- g[1, subgroups]
    first <- attempted(old_status, reported$design, reported$method)
    second <- attempted(new_status, reported$design, reported$method)
    out <- cbind(reported, attempts_original = first[1], failures_original = first[2],
                 attempts_corrected = second[1], failures_corrected = second[2], matched = nrow(g))
    if ("truth_original" %in% names(g)) out$truth <- g$truth_original[1]
    for (method in c("original", "corrected")) {
      col <- function(name) g[[paste0(name, "_", method)]]
      err <- col("error")
      squared <- col("mse")
      cover <- col("covered")
      values <- c(bias = mean(err), bias_mcse = mcse(err), rmse = sqrt(mean(squared)),
                  rmse_mcse = mcse(influence_rmse(squared)), coverage = mean(cover),
                  coverage_mcse = mcse(cover), average_width = mean(col("width")))
      if ("truth_original" %in% names(g)) {
        ci <- binom.test(sum(cover), length(cover))$conf.int
        values <- c(values, mean_estimate = g$truth_original[1] + mean(err),
                    covered = sum(cover), coverage_lo95 = ci[1], coverage_hi95 = ci[2])
      }
      for (name in names(values)) out[[paste0(name, "_", method)]] <- values[[name]]
    }
    for (k in c("bias", "rmse", "coverage", "average_width")) {
      out[[paste0("delta_", k)]] <- out[[paste0(k, "_corrected")]] - out[[paste0(k, "_original")]]
    }
    out$delta_bias_mcse <- mcse(g$error_corrected - g$error_original)
    out$delta_rmse_mcse <- mcse(influence_rmse(g$mse_corrected) - influence_rmse(g$mse_original))
    out$delta_coverage_mcse <- mcse(g$covered_corrected - g$covered_original)
    out$delta_width_mcse <- mcse(g$width_corrected - g$width_original)
    out
  }))
}
eligible <- function(x) grepl("^h[0-9]+$", x$target) & x$side %in% c("symmetric", "positive", "negative")
x <- loss(old[eligible(old), ])
y <- loss(new[eligible(new), ])
# Probability that the public call returns an interval which covers. Failed
# calls contribute zero. Conditional coverage of returned curves is separate.
coverage_all_attempts <- function(v, status, version) {
  records <- list()
  for (label in c("whole_curve", "horizon")) {
    values <- if (label == "whole_curve") transform(curve_loss(v), target = "average_over_horizons") else v
    records[[label]] <- bind(lapply(group(values, c(rows, "target")), function(g) {
      id <- g[1, c(rows, "target")]
      a <- attempted(status, id$design, id$method)
      missing <- a[1] - nrow(g)
      stopifnot(missing == a[2])
      indicator <- c(g$covered, rep(0, missing))
      cbind(id, arm = version, attempted = a[1], returned = nrow(g), failed = missing,
            coverage_returned = mean(g$covered), covered_and_returned = mean(indicator),
            covered_and_returned_mcse = mcse(indicator))
    }))
  }
  bind(records)
}
write(rbind(coverage_all_attempts(x, old_status, "original"),
            coverage_all_attempts(y, new_status, "corrected")), "all_attempt_coverage")
same <- merge(x[x$method == "joint_ols", ], y[y$method == "joint_ols", ], by = c(pair, "target"))
stopifnot(all(abs(same$estimate.x - same$estimate.y) < 1e-12),
          all(abs(same$lower.x - same$lower.y) < 1e-12), all(abs(same$upper.x - same$upper.y) < 1e-12))
curves <- compare(curve_loss(x), curve_loss(y), rows)
write(curves, "curve_comparison")
horizons <- compare(x, y, c(rows, "target"))
write(horizons, "horizon_comparison")
horizons$h <- as.integer(sub("^h", "", horizons$target))
keep <- with(horizons,
  (design == "asymmetric_two_humps" & ((side == "positive" & h %in% c(3L, 8L)) |
                                        (side == "negative" & h %in% c(4L, 9L)))) |
  (design == "two_humps" & h %in% c(3L, 8L)) |
  (design == "asymmetric_split" & side == "negative" & h == 6L) |
  (!design %in% c("asymmetric_two_humps", "two_humps") & !(design == "asymmetric_split" & side == "negative") & h == 3L))
write(horizons[keep, ], "peak_comparison")
primary <- merge(subset(horizons[keep, ], design == "asymmetric_split" & method == "exofair"),
                 curves[c(rows, "coverage_corrected", "coverage_mcse_corrected")],
                 by = rows, suffixes = c("_at_peak", "_across_horizons"))
write(data.frame(primary[c("design","method","side","target","truth","matched",
              "mean_estimate_corrected","bias_mcse_corrected","rmse_original","rmse_corrected",
              "delta_rmse","delta_rmse_mcse","coverage_corrected_across_horizons",
              "coverage_mcse_corrected_across_horizons")],
      abs_bias_at_most_0.10 = abs(primary$bias_corrected) <= .1,
      lower_peak_rmse = primary$delta_rmse < 0,
      curve_coverage_at_least_0.90 = primary$coverage_corrected_across_horizons >= .9),
      "primary_criteria")
functional <- c("cumulative", "peak_height", "peak_horizon")
write(compare(loss(old[old$target %in% functional, ]), loss(new[new$target %in% functional, ]),
              c(rows, "target")), "functional_comparison")

new$covered <- new$lower <= new$truth & new$truth <= new$upper
new$detected <- new$lower > 0 | new$upper < 0
amplitude <- new[new$target == "amplitude_difference_90", ]
write(bind(lapply(group(amplitude, c("design","method")), function(g) {
  tested <- nrow(g)
  a <- attempted(new_status, g$design[1], g$method[1])
  detected <- sum(g$detected)
  limits <- binom.test(detected, tested)$conf.int
  cbind(g[1, c("design","method","truth")], attempted = a[1], failures = a[2], tested, detections = detected,
        detection_rate = detected/tested, low95 = limits[1], high95 = limits[2], nominal_null_rate = .10,
        mean_difference = mean(g$estimate), mean_mcse = mcse(g$estimate),
        rmse = sqrt(mean((g$estimate-g$truth)^2)), true_amplitude_coverage = mean(g$covered))
})), "amplitude_detection")
qd <- nd[c("design","method","replication")]
qd$flag <- flag(nd)
stopifnot(!anyDuplicated(qd[c("design","method","replication")]))
ny <- merge(loss(new[grepl("^h[0-9]+$", new$target) & new$method != "joint_ols", ]),
            qd, by = c("design","method","replication"), all.x = TRUE)
stopifnot(!anyNA(ny$flag))
write(bind(lapply(group(ny, rows), function(g) {
  slices <- list(all = g, diagnostic_qualified = g[!g$flag, ])
  bind(lapply(names(slices), function(label) {
    a <- attempted(new_status, g$design[1], g$method[1])
    z <- slices[[label]]
    completed <- length(unique(g$replication))
    out <- cbind(g[1, rows], attempted = a[1], failures = a[2], completed,
                 flagged_fits = length(unique(g$replication[g$flag])),
                 subset = label, denominator = length(unique(z$replication)))
    v <- if (nrow(z)) curve_loss(z) else list(error = NA_real_, mse = NA_real_, covered = NA_real_)
    cbind(out, coverage = mean(v$covered), coverage_mcse = mcse(v$covered), bias = mean(v$error),
          rmse = sqrt(mean(v$mse)))
  }))
})), "corrected_sensitivity")
