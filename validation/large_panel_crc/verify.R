# Independently check published tables using the per-dataset scores. The
# summary has already verified draw-level endpoints and seeds from checkpoints.
# Rscript --vanilla validation/large_panel_crc/verify.R RESULTS_DIRECTORY
large_verify <- function(dir) {
  read <- function(n) read.csv(file.path(dir,n),stringsAsFactors=FALSE)
  key <- function(z,by) do.call(paste,c(z[by],sep="/"))
  eq <- function(a,b) stopifnot(isTRUE(all.equal(as.numeric(a),as.numeric(b),tolerance=1e-10)))
  s <- read("status.csv")
  attempts <- read("attempts.csv")
  groups <- c("budget","design","method")
  count <- function(values,tab,by,ref) {
    pooled <- tapply(values,key(tab,by),sum)
    as.numeric(pooled[key(ref,by)])
  }
  eq(attempts$planned,count(rep(1,nrow(s)),s,groups,attempts))
  eq(attempts$returned,count(s$result=="returned",s,groups,attempts))
  eq(attempts$planned,with(attempts,returned+failed+missing+other_unreturned))
  stopifnot(!anyDuplicated(s$task_id))
  s <- s[s$result=="returned",]
  if(!nrow(s)) {
    cat("Verified manifest counts. No estimator fits were available.\n")
    return(invisible(TRUE))
  }
  if(all(s$budget=="report")) stopifnot(!anyDuplicated(as.vector(outer(s$fit_seed,0:3,"+"))))
  tgt <- read("targets_replications.csv.gz")
  tab <- read("target_recovery.csv")
  stopifnot(nrow(tgt)==15L*nrow(s),!anyDuplicated(tgt[c("task_id","role","kind")]))
  by <- c(groups,"role","kind")
  indices <- split(seq_len(nrow(tgt)),key(tgt,by))
  stopifnot(length(indices)==nrow(tab))
  for(i in seq_len(nrow(tab))) {
    z <- tgt[indices[[key(tab[i,,drop=FALSE],by)]],]
    e <- z$estimate-z$truth
    contain <- z$low<=z$truth & z$truth<=z$high
    detect <- z$low>0 | z$high<0
    pass <- with(z,is.finite(rhat) & rhat<1.01 & is.finite(ess_bulk) & ess_bulk>=400 &
                     is.finite(ess_tail) & ess_tail>=400)
    eq(c(nrow(z),mean(z$estimate),sqrt(sum(e^2)/length(e)),sum(contain)/nrow(z),
         sum(detect),sd(as.integer(detect))/sqrt(nrow(z)),sum(pass)),
       tab[i,c("returned","mean_estimate","rmse","coverage","detected","detection_mcse","qualified")])
  }
  dby <- c("task_id","role")
  pos <- tgt[tgt$kind=="positive",]
  neg <- tgt[tgt$kind=="negative",]
  delta <- tgt[tgt$kind=="contrast",]
  i <- match(key(delta,dby),key(pos,dby))
  j <- match(key(delta,dby),key(neg,dby))
  eq(pos$estimate[i]+neg$estimate[j],delta$estimate)
  eq(pos$truth[i]+neg$truth[j],delta$truth)
  panel <- read("panel_replications.csv.gz")
  cfg <- read("configuration.csv")
  stopifnot(nrow(panel)==81L*nrow(s))
  eq(panel$ordinates,cfg$p[match(panel$task_id,cfg$task_id)]-2L)
  curves <- read("panel_curves.csv")
  by <- c(groups,"shock","kind")
  indices <- split(seq_len(nrow(panel)),key(panel,by))
  for(i in seq_len(nrow(curves))) {
    z <- panel[indices[[key(curves[i,,drop=FALSE],by)]],]
    stopifnot(all(table(z$task_id)==9L))
    per_fit <- tapply(z$mse,z$task_id,mean)
    rmse <- sqrt(mean(per_fit))
    eq(c(rmse,if(rmse==0) 0 else sd(per_fit)/sqrt(length(per_fit))/(2*rmse),mean(z$coverage)),
       curves[i,c("rmse","rmse_mcse","coverage")])
  }
  paths <- read("paths_replications.csv.gz")
  ref <- paths[paths$path=="two_readings_known_calibration",]
  joint <- paths[paths$path=="target" & paths$method=="two_weak_estimated",]
  stopifnot(identical(sort(ref$task_id),sort(joint$task_id)))
  if(nrow(ref)) {
    pair <- read("paired.csv")
    pair <- pair[pair$comparison=="joint minus two readings only" & pair$metric=="brier",]
    diff <- joint$brier-ref$brier[match(joint$task_id,ref$task_id)]
    by <- c("budget","design")
    agg <- tapply(diff,key(joint,by),mean)
    prec <- tapply(diff,key(joint,by),function(x) sd(x)/sqrt(length(x)))
    eq(agg[key(pair,by)],pair$difference)
    eq(prec[key(pair,by)],pair$paired_mcse)
    stopifnot(all(pair$pairs<=pair$planned_pairs))
  }
  cat(sprintf("Verified %d planned tasks, %d returned four-chain fits, %d selected target scores, and %d panel-horizon scores.\n",
      sum(attempts$planned),nrow(s),nrow(tgt),nrow(panel)))
  invisible(TRUE)
}
if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  stopifnot(length(args)==1L)
  large_verify(args[1L])
}
