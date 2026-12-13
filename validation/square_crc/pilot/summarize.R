# Run from the checkout with the path to the downloaded pilot checkpoints.
# Recalculate every response diagnostic before using the pilot to describe
# mixing. Keep these held-out results separate from production inference.
source("validation/square_crc/reduce.R")
args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
out <- "validation/square_crc/pilot"
record <- "validation/square_crc/records"
receipt <- read.delim(file.path(record,"launch.tsv"))
plan <- read.delim(file.path(record,"pilot.tsv"))
times <- read.csv(file.path(record,"pilots.csv"))
source_id <- readRDS(file.path(record,"source.rds"))
stopifnot(identical(plan,square_schedule(1L)), identical(times$task,plan$task),
          identical(times$arm,plan$arm),all(times$job==receipt$pilot),
          identical(unname(source_id["campaign.sha256"]),
                    unname(tools::md5sum(file.path(record,"campaign.sha256")))))
fits <- lapply(plan$task,function(i) {
  file <- file.path(args[1],basename(square_file("pilot",i)))
  stopifnot(unname(tools::md5sum(file))==times$md5[i])
  x <- readRDS(file)
  stopifnot(identical(x$source,source_id),identical(x$config,square_config("pilot",plan[i,])),
            x$status$task==i,x$status$job==receipt$pilot,
            x$status$fit_seed==square_seed("pilot",1L,x$config$cell),
            x$status$data_seed==square_seed("pilot",1L),x$status$passed==times$passed[i])
  square_check_trace(x)
  z <- square_primary(x$targets)
  id <- x$config[c("task","cell","truth","estimator","input","arm")]
  names(id)[3] <- "truth_design"
  list(targets=data.frame(id,z,elapsed=x$status$elapsed,row.names=NULL),
       rates=data.frame(id,x$rates,row.names=NULL))
})
target <- do.call(rbind,lapply(fits,"[[","targets"))
rates <- do.call(rbind,lapply(fits,"[[","rates"))
stopifnot(nrow(target)==176L, all(table(target$arm)==44L), all(rates$nonfinite==0))
write.csv(target,file.path(out,"contrasts.csv"),row.names=FALSE)
accept <- square_group(rates,c("arm","input","block"),function(x) {
  data.frame(attempted=sum(x$attempted),accepted=sum(x$accepted),
             rate=sum(x$accepted)/sum(x$attempted),flips=sum(x$flips_accepted),
             sign_moves=sum(x$sign_accepted),nonfinite=sum(x$nonfinite))
})
write.csv(accept,file.path(out,"acceptance.csv"),row.names=FALSE)
by_arm <- do.call(rbind,lapply(square_arms$arm,function(a) {
  f <- times[times$arm==a,]
  x <- target[target$arm==a,]
  cross <- x[x$role=="activity_other",]
  stopifnot(nrow(f)==8L,nrow(cross)==4L)
  data.frame(arm=a,fit_pass=sum(f$passed),contrast_pass=sum(x$passed),severe=sum(x$severe),
             cross_pass=sum(cross$passed),cross_rhat=median(cross$rhat),
             cross_bulk=median(cross$bulk),cross_tail=median(cross$tail),
             seconds=median(f$fit_seconds))
}))
write.csv(by_arm,file.path(out,"summary.csv"),row.names=FALSE)
lag3 <- subset(target,role=="price_target_lag3")
weak_cross <- subset(target,role=="activity_other" & input=="two_weak" & truth_design=="dense")
lag_stats <- do.call(rbind,lapply(square_arms$arm,function(a) {
  y <- subset(lag3,arm==a)
  cross <- subset(weak_cross,arm==a)
  stopifnot(nrow(y)==8L,nrow(cross)==1L)
  data.frame(arm=a,observed=median(y$bulk[y$input=="observed"]),
             weak=median(y$bulk[y$input=="two_weak"]),
             cross_rhat=cross$rhat,cross_bulk=cross$bulk)
}))
writeLines(c("# Pilot results for the two-shock design","",
  "Each row covers the same eight specifications on one held-out set of innovations and measurement errors. The four chains ran for 120,000 sweeps each with half for warmup. Thinning kept 400 draws per chain. A fit passes when every free impact contrast and both target contrasts at lag three have R-hat below 1.01 and bulk and tail ESS at least 400.","",
  "| Sampler | Fits passing / 8 | Contrasts passing / 44 | Severe misses / 44 | Cross-impact passing / 4 | Median fit seconds |",
  "|---|---:|---:|---:|---:|---:|",
  sprintf("| %s | %d | %d | %d | %d | %.1f |",by_arm$arm,by_arm$fit_pass,by_arm$contrast_pass,
          by_arm$severe,by_arm$cross_pass,by_arm$seconds),"",
  "A severe miss has R-hat at least 1.05, ESS below 100 on either measure, or an undefined diagnostic. The cross-impact is the activity response asymmetry to the second shock, estimated in the four dense fits. The recursive estimator fixes it at zero. The 44 free contrasts include five per recursive fit and six per dense fit.","",
  "## Where the chains mixed slowly","",
  sprintf("The price response asymmetry to shock 1 at lag three passed in %d of %d fits. Bulk ESS ranged from %.1f to %.1f. Its true value is 0.22. The next table reports median bulk ESS across four fits per input. The last two columns refer to the activity impact asymmetry to shock 2 in one difficult case, dense truth, dense estimation and two weak readings. Its true value is 0.16.",
    sum(lag3$passed),nrow(lag3),min(lag3$bulk),max(lag3$bulk)),"",
  "| Sampler | Lag 3 ESS, observed | Lag 3 ESS, weak readings | Cross-impact R-hat | Cross-impact bulk ESS |",
  "|---|---:|---:|---:|---:|",
  sprintf("| %s | %.1f | %.1f | %.3f | %.1f |",lag_stats$arm,lag_stats$observed,
          lag_stats$weak,lag_stats$cross_rhat,lag_stats$cross_bulk),"",
  "These data selected the production sweep counts. The specifications share the same simulated noise, and CRC host speeds vary. Use the independent production replications to judge efficiency and recovery.","",
  "To reproduce this report from the repository root, run `Rscript --vanilla validation/square_crc/pilot/summarize.R PATH_TO_PILOT_CHECKPOINTS` on a local copy of the cluster's `runs/pilot/checkpoints` directory. The script checks the archived hashes and recalculates the diagnostics from all 32 sets of chain traces.","",
  "[Per-contrast diagnostics](contrasts.csv) · [Proposal acceptance](acceptance.csv) · [Fit timing and worst diagnostics](../records/pilots.csv) · [Production design](../README.md)"),
  file.path(out,"README.md"))
print(by_arm,row.names=FALSE)
print(accept,row.names=FALSE)
