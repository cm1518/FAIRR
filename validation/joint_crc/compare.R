# Rscript --vanilla validation/joint_crc/compare.R [OLD_RESULTS NEW_RESULTS]
# Compare matched fits from the two campaigns, allowing incomplete returns.
read_campaign <- function(path) {
  s <- read.csv(file.path(path, "status.csv"))
  key <- c("cell", "replication")
  stopifnot(nrow(s)>0, !anyDuplicated(s[key]), !anyDuplicated(s$task),
            all(s$state %in% c("returned", "missing", "failed")))
  keep <- s$state=="returned"
  for (field in c("bulk","rhat","tail","error","covered","lag_pass")) s[[field]] <- NA_real_
  if (!any(keep)) return(s)
  z <- read.csv(file.path(path, "targets_datasets.csv.gz"))
  z <- subset(z, role=="target_lag" & kind=="contrast")
  done <- s[keep,]
  stopifnot(!anyDuplicated(z$task), setequal(done$task,z$task))
  z <- z[match(done$task,z$task),]
  stopifnot(all(z$cell==done$cell), all(z$replication==done$replication),
            all(z$truth_design==done$truth), all(z$input==done$input),
            all(z$estimator==done$estimator), all(z$series=="series001"),
            all(z$shock=="target" & z$horizon==3 & !z$constant),
            all(is.finite(z$estimate)), all(z$low<=z$high),
            all(is.finite(done$fit_seconds) & done$fit_seconds>0),
            !anyNA(done$passed))
  s$bulk[keep] <- z$bulk
  s$rhat[keep] <- z$rhat
  s$tail[keep] <- z$tail
  s$error[keep] <- z$estimate-z$truth
  s$covered[keep] <- z$low<=z$truth & z$truth<=z$high
  s$lag_pass[keep] <- is.finite(z$rhat) & z$rhat<1.01 &
    is.finite(z$bulk) & z$bulk>=400 & is.finite(z$tail) & z$tail>=400
  s$target_truth <- NA_real_
  s$target_truth[keep] <- z$truth
  s
}

compare_samplers <- function(old, new) {
  stopifnot(normalizePath(old)!=normalizePath(new))
  ref <- read_campaign(old)
  x <- read_campaign(new)
  key <- function(d) paste(d$cell,d$replication)
  idx <- match(key(x),key(ref))
  stopifnot(!anyNA(idx))
  ref <- ref[idx,]
  for (field in c("truth","input","estimator","iter"))
    stopifnot(all(ref[[field]]==x[[field]]))
  paired <- ref$state=="returned" & x$state=="returned"
  if (any(paired)) {
    for (field in c("data_seed","fit_seed","target_truth"))
      stopifnot(all(ref[[field]][paired]==x[[field]][paired]))
  }
  med <- function(y) if (any(is.finite(y))) median(y[is.finite(y)]) else NA_real_
  avg <- function(y) if (length(y)) mean(y) else NA_real_
  summary <- do.call(rbind,lapply(split(seq_len(nrow(x)),x$cell),function(i) {
    j <- i[paired[i]]
    a <- ref[j,]
    b <- x[j,]
    eligible <- a$lag_pass & b$lag_pass
    relative_time <- b$fit_seconds/a$fit_seconds
    data.frame(x[i[1],c("cell","truth","input","estimator")],
      planned=length(i), baseline_returned=sum(ref$state[i]=="returned"),
      joint_returned=sum(x$state[i]=="returned"), joint_failed=sum(x$state[i]=="failed"),
      joint_missing=sum(x$state[i]=="missing"), paired=length(j),
      baseline_fit_pass=sum(a$passed), joint_fit_pass=sum(b$passed),
      baseline_lag_pass=sum(a$lag_pass), joint_lag_pass=sum(b$lag_pass),
      baseline_median_bulk=med(a$bulk), joint_median_bulk=med(b$bulk),
      baseline_median_rhat=med(a$rhat), joint_median_rhat=med(b$rhat),
      baseline_rmse=sqrt(avg(a$error^2)), joint_rmse=sqrt(avg(b$error^2)),
      baseline_coverage=avg(a$covered), joint_coverage=avg(b$covered),
      baseline_median_seconds=med(a$fit_seconds), joint_median_seconds=med(b$fit_seconds),
      median_time_ratio=med(relative_time), qualified_pairs=sum(eligible),
      median_bulk_per_second_ratio=med(b$bulk[eligible]/a$bulk[eligible]/relative_time[eligible]))
  }))
  write.csv(summary,file.path(new,"paired_sampler.csv"),row.names=FALSE)

  fmt <- function(x, digits) ifelse(is.na(x),"—",formatC(x,format="f",digits=digits))
  show_pair <- function(name, digits=0L, scale=1) {
    a <- summary[[paste0("baseline_",name)]]*scale
    b <- summary[[paste0("joint_",name)]]*scale
    paste(fmt(a,digits),fmt(b,digits),sep=" / ")
  }
  label <- paste(summary$truth,ifelse(summary$input=="oracle","observed","two proxies"),
                 summary$estimator,sep=", ")
  rows <- paste("|",label,"|",summary$paired,"|",show_pair("fit_pass"),"|",
                show_pair("median_bulk"),"|",show_pair("median_rhat",3),"|",
                show_pair("rmse",3),"|",show_pair("coverage",1,100),"|",
                fmt(summary$median_time_ratio,2),"|",summary$qualified_pairs,"|",
                fmt(summary$median_bulk_per_second_ratio,2),"|")
  writeLines(c(
    "# Joint parameter proposals versus the original factor sampler","",
    sprintf("The joint sampler returned %d of %d planned fits. %d failed and %d were missing.",
      sum(summary$joint_returned),nrow(x),sum(summary$joint_failed),sum(summary$joint_missing)),
    sprintf("Across %d matched fits, %d passed all mixing checks with the original sampler and %d with joint parameter proposals. Both samplers update one shock at a time.",
      sum(paired),sum(summary$baseline_fit_pass),sum(summary$joint_fit_pass)),"",
    "Each pair uses the same simulated panel, chain seeds and sweep counts. Entries separated by a slash give original / joint values. Fit passes require the target impact and lag-three contrasts, plus the cross-impact contrast in dense fits, to pass. Other response statistics concern the first anchor's lag-three difference in signed slopes. RMSE and 90% interval coverage include all returned pairs, even those with poor mixing.","",
    "| Truth, input, estimator | Pairs | Fit passes | Median bulk ESS | Median R-hat | RMSE | Coverage (%) | Time ratio | Qualified pairs | ESS/s ratio |",
    "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|", rows, "",
    "Ratios are medians of joint divided by original values within pairs. Time covers all matched fits. Bulk ESS per second uses only pairs where both lag-three contrasts have R-hat below 1.01 and at least 400 bulk and tail effective draws. A dash indicates an unavailable statistic. Machine load may differ between campaigns. [Counts and diagnostics by cell](paired_sampler.csv)"
  ),file.path(new,"SAMPLER.md"),useBytes=TRUE)
  invisible(summary)
}

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(length(args) %in% c(0L,2L))
  if (!length(args)) args <- c("validation/impact_crc/results","validation/joint_crc/results")
  compare_samplers(args[1],args[2])
}
