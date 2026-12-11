# The independent sampling unit is one simulated panel. Each pair of fits
# shares the same shocks and measurement errors.
recovery_summary <- function(scores, out) {
  scores$error <- scores$estimate - scores$truth
  scores$covered <- with(scores, low <= truth & truth <= high)
  scores$mixed <- with(scores, is.finite(rhat) & is.finite(bulk) & is.finite(tail) &
                         rhat < 1.01 & bulk >= 400 & tail >= 400)
  se_mean <- function(x) if (length(x) > 1L) sd(x) / sqrt(length(x)) else NA_real_
  rmse <- function(x) sqrt(mean(x^2))
  jackknife <- function(n, stat) {
    if (n <= 1L) return(NA_real_)
    loo <- vapply(seq_len(n), function(i) stat(seq_len(n)[-i]), numeric(1))
    sqrt((n-1L)/n * sum((loo-mean(loo))^2))
  }
  cells <- split(scores, scores[c("mode","horizon","kind")], drop=TRUE)
  summary <- do.call(rbind,lapply(cells,function(d) {
    n <- nrow(d)
    bounds <- binom.test(sum(d$covered),n)$conf.int
    data.frame(mode=d$mode[1L],horizon=d$horizon[1L],kind=d$kind[1L],
               truth=d$truth[1L],interval_level=d$level[1L],datasets=n,
               bias=mean(d$error),bias_mcse=se_mean(d$error),
               rmse=rmse(d$error),rmse_mcse=jackknife(n,function(i) rmse(d$error[i])),
               coverage=mean(d$covered),coverage_low95=bounds[1L],coverage_high95=bounds[2L],
               mixed=sum(d$mixed),mixing_fraction=mean(d$mixed),
               median_rhat=median(d$rhat),median_bulk=median(d$bulk),median_tail=median(d$tail))
  }))
  write.csv(summary[order(summary$mode,summary$horizon,summary$kind),],
            file.path(out,"summary.csv"),row.names=FALSE)

  paired <- merge(subset(scores, mode=="legacy"),subset(scores, mode=="recursive"),
                  by=c("id","horizon","kind"),suffixes=c("_legacy","_free"))
  paired_results <- lapply(split(paired,paired[c("horizon","kind")],drop=TRUE),function(d) {
    n <- nrow(d)
    bias_delta <- d$error_free - d$error_legacy
    coverage_delta <- as.integer(d$covered_free)-as.integer(d$covered_legacy)
    rmse_delta <- function(i) rmse(d$error_free[i])-rmse(d$error_legacy[i])
    data.frame(horizon=d$horizon[1],kind=d$kind[1],pairs=n,
               bias_change=mean(bias_delta),bias_change_mcse=se_mean(bias_delta),
               rmse_change=rmse_delta(seq_len(n)),rmse_change_mcse=jackknife(n,rmse_delta),
               coverage_change=mean(coverage_delta),coverage_change_mcse=se_mean(coverage_delta),
               both_mixed=sum(d$mixed_free & d$mixed_legacy))
  })
  write.csv(do.call(rbind,paired_results),file.path(out,"paired_changes.csv"),row.names=FALSE)
}

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  out <- if (length(args)) args[1] else "validation/factor_fair/impact_recovery/results"
  recovery_summary(read.csv(file.path(out,"replications.csv")),out)
}
