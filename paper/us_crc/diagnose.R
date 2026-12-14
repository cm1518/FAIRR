# Postprocessing only. No chain means from unverified fits should be used for inference.
source("code/panel.R")
primary <- c("GDPC1", "UNRATE")
required <- c(primary, "gdp_plus","gdp_minus","u_plus","u_minus",
              "b11","b12","b21","b22","lag3_gdp","lag3_prices",
              "orientation","log_likelihood","log_joint")
schedule <- c(iter=24000000L, warmup=1200000L, thin=1000L, block=600L)
job <- "1946481"
warmup <- unname(schedule["warmup"])
thin <- unname(schedule["thin"])
block <- unname(schedule["block"])
step <- thin * block
blocks <- as.integer((schedule["iter"] - warmup) / step)
total <- blocks * block
original <- 1200L
stopifnot(blocks == 38L, total == 22800L)

# The original posterior diagnostic uses four chains as columns of a matrix.
# Check both the center and tails. Never infer a required run length from a
# pooled ESS in a nonmixing run.
metrics <- function(m) {
  stopifnot(ncol(m) == 4L, nrow(m) >= 4L, all(is.finite(m)))
  r <- posterior::rhat(m)
  b <- posterior::ess_bulk(m)
  t <- posterior::ess_tail(m)
  means <- colMeans(m)
  ok <- all(is.finite(c(r,b,t))) && r < 1.01 && min(b,t) >= 400
  data.frame(rhat=r, bulk=b, tail=t, pass=ok, chain1=means[1L], chain2=means[2L],
             chain3=means[3L], chain4=means[4L], spread=diff(range(means)),
             between_sd=sd(means), rms_within_sd=sqrt(mean(apply(m, 2L, var))),
             row.names=NULL)
}
bind <- function(x) do.call(rbind, x)

# Group the pooled draws into equal-sized quartiles and count each chain's
# contributions. A well mixed chain should visit all four. The group sizes
# alone say nothing about the statistical independence of successive draws.
rank_counts <- function(traces, target, platform, windows) {
  bind(lapply(primary, function(field) {
    m <- do.call(cbind, lapply(traces, function(z) z[,field]))
    bind(lapply(seq_len(nrow(windows)),function(j) {
      w <- windows[j,]
      x <- m[w$first:w$last,,drop=FALSE]
      n <- nrow(x)
      ranks <- rank(c(x),ties.method="average")
      quartile <- matrix(ceiling(ranks/n),nrow=n)
      freq <- sapply(1:4, function(q) colSums(quartile==q))
      stopifnot(all(rowSums(freq)==n), all(colSums(freq)==n))
      data.frame(platform,target,field,window=w$window,after=warmup+(w$first-1L)*thin,
                 through=warmup+w$last*thin,chain=1:4,draws=n,
                 q1=freq[,1],q2=freq[,2],q3=freq[,3],q4=freq[,4],
                 minimum=apply(x,2,min),maximum=apply(x,2,max),
                 split_rhat_alone=apply(x,2,posterior::rhat),row.names=NULL)
    }))
  }))
}

read_task <- function(base, task, nblocks, complete=FALSE) {
  path <- file.path(base, task)
  meta <- readRDS(file.path(path, "setup.rds"))
  j <- 1L + (task-1L) %/% 4L
  k <- 1L + (task-1L) %% 4L
  stopifnot(identical(meta$job, job), meta$task == task,
            identical(meta$schedule, schedule), meta$target == targets[j],
            meta$chain == k, meta$series == 209L, meta$seed == 912000 + 100*j+k-1L,
            meta$quarters == c(155L,216L,240L,180L)[j],
            all(meta$scales[primary] > 0), nblocks >= 1L, nblocks <= blocks)
  if (complete) {
    receipt <- readRDS(file.path(path, "complete.rds"))
    stopifnot(nblocks == blocks, receipt$job == job, receipt$task == task,
              receipt$blocks == nblocks, file.exists(file.path(path, "diagnostic.sha256")))
  }
  files <- file.path(path, sprintf("block-%02d.rds", 0:nblocks))
  observed <- lapply(files, readRDS)
  start <- observed[[1L]]$info
  prev <- NULL
  for (b in 0:nblocks) {
    chunk <- observed[[b+1L]]
    i <- chunk$info
    duration <- if (b==0L) warmup else step
    stopifnot(identical(chunk$meta, meta[names(chunk$meta)]),
              i$iteration == warmup+b*step, 0 <= i$changes, i$changes <= duration,
              0 <= i$negative, i$negative <= duration, i$end_sign %in% c(-1,1),
              all(i$parameter$attempted == b*step), i$weave[5,1] == b*step,
              identical(i$proposal, start$proposal), identical(i$scale, start$scale),
              identical(i$parameter$tuning, start$parameter$tuning),
              identical(i$parameter$shape_cholesky, start$parameter$shape_cholesky))
    if (b > 0L) {
      a <- chunk$trace
      stopifnot(identical(colnames(a), required), nrow(a) == block, all(is.finite(a)),
                max(abs(a[,"GDPC1"] - (a[,"gdp_plus"] + a[,"gdp_minus"]))) < 1e-12,
                max(abs(a[,"UNRATE"] - (a[,"u_plus"] + a[,"u_minus"]))) < 1e-12,
                all(abs(a[,"orientation"])==1), i$end_sign == a[block,"orientation"],
                i$negative >= sum(a[,"orientation"]<0),
                duration-i$negative >= sum(a[,"orientation"]>0),
                sum(diff(c(prev$end_sign,a[,"orientation"]))!=0) <= i$changes,
                i$changes %% 2L == as.integer(prev$end_sign!=i$end_sign),
                i$elapsed > prev$elapsed, length(chunk$mean_u) == meta$quarters,
                all(is.finite(chunk$mean_u)), all(is.finite(chunk$mean_factor)),
                all(chunk$prob_positive >= 0 & chunk$prob_positive <= 1),
                i$joint_attempts >= prev$joint_attempts, i$joint_accepts >= prev$joint_accepts)
    }
    prev <- i
  }
  if (complete) stopifnot(receipt$elapsed >= prev$elapsed)
  list(meta=meta, trace=bind(lapply(observed[-1L], "[[", "trace")), blocks=observed[-1L],
       start=start, end=prev)
}

# Report prefixes with fixed warmup, the final half of all sweeps, and
# equal-length comparisons. Subsetting never drops a chain or changes a seed.
intervals <- function(n, interim=FALSE) {
  ends <- c(original, 3600L, 8400L, 12000L, total)
  if (interim) ends <- sort(unique(c(ends, n)))
  ends <- ends[ends <= n]
  stopifnot(length(ends) > 0)
  out <- data.frame(window="prefix", first=1L, last=ends)
  if (n==total) {
    out <- rbind(out, data.frame(window=c("last_half","last_original"),
                                 first=c(n-12000L+1L,n-original+1L),last=n))
  }
  out
}

diagnose <- function(traces, target, windows, fields=primary, platform="CRC") {
  stopifnot(length(traces)==4L)
  bind(lapply(fields, function(field) {
    m <- do.call(cbind, lapply(traces, function(z) z[,field]))
    bind(lapply(seq_len(nrow(windows)), function(j) {
      r <- windows[j,]
      idx <- r$first:r$last
      data.frame(platform, target, field, window=r$window, after=warmup+(r$first-1L)*thin,
                 through=warmup+r$last*thin, draws_per_chain=length(idx),
                 metrics(m[idx,,drop=FALSE]))
    }))
  }))
}

chain_stats <- function(obj, through) {
  stopifnot(through%%block==0L, through <= nrow(obj$trace))
  x <- obj$meta
  it <- seq_len(through)
  part <- obj$blocks[seq_len(through%/%block)]
  start <- obj$start
  last <- part[[length(part)]]$info
  info <- lapply(part, "[[", "info")
  u <- obj$trace[it,,drop=FALSE]
  counts <- function(name) sum(vapply(info, "[[", 0, name))
  n <- through*thin
  total_move <- function(name) last[[name]] - start[[name]]
  param <- last$parameter
  stopifnot(last$iteration == n + warmup, all(param$attempted == n),
            all(param$attempted == Reduce("+",param[1:6])))
  data.frame(target=x$target, chain=x$chain, task=x$task, seed=x$seed, through=last$iteration,
    elapsed=last$elapsed, warm_seconds=start$elapsed, warm_switches=start$changes,
    warm_end=start$end_sign, post_switches=counts("changes"), negative_sweeps=counts("negative"),
    post_sweeps=n, retained_switches=sum(diff(u[,"orientation"])!=0),
    retained_negative=sum(u[,"orientation"]<0), retained=through,
    all_impact_proposals=total_move("joint_attempts"), all_impact_accepts=total_move("joint_accepts"),
    reflections_proposed=total_move("reflection_attempts"), reflections_accepted=total_move("reflection_accepts"),
    joint_acceptance=mean(param$accepted)/n, joint_sign_rejections=sum(param$sign_rejections),
    joint_orientation_rejections=sum(param$orientation_rejections),
    joint_nonfinite=sum(param$nonfinite), joint_singular=sum(param$singular_rejections),
    component_acceptance=mean(last$component)/n, re_scale_acceptance=last$weave[5,2]/n,
    gdp=mean(u[,"GDPC1"]), unemployment=mean(u[,"UNRATE"]),
    gdp_sd=sd(u[,"GDPC1"]), unemployment_sd=sd(u[,"UNRATE"]),
    log_likelihood=mean(u[,"log_likelihood"]), log_joint=mean(u[,"log_joint"]))
}

# Separate the usual two-branch moves from the proposal that perturbs all
# impacts at once. Tuning affects the proposed centers and widths.
# Impacts and amplitudes are redrawn conditionally even at a small scale.
parameter_stats <- function(obj, through) {
  a <- obj$blocks[[through%/%block]]$info$parameter
  stopifnot(all(a$attempted == through*thin))
  key <- expand.grid(factor=c("GDP","inflation"),shock=c("observed","latent"),
                     stringsAsFactors=FALSE)
  fields <- c("attempted","accepted","rejected","sign_rejections",
              "orientation_rejections","singular_rejections","nonfinite","tuning")
  totals <- as.data.frame(lapply(a[fields],as.numeric))
  shape_sd <- matrix(sqrt(apply(a$shape_cholesky^2,c(1,3,4),sum)),4L)
  data.frame(target=obj$meta$target, chain=obj$meta$chain, through=warmup+through*thin,
             key, totals, acceptance=totals$accepted/totals$attempted,
             min_shape_sd=apply(shape_sd,2,min)*totals$tuning,
             max_shape_sd=apply(shape_sd,2,max)*totals$tuning)
}

# Each sign probability is conditional on the chain and can be misleading
# in isolation. Exclude the eight dates that only supply the presample.
compare_histories <- function(fits, n) {
  stopifnot(n%%block==0L)
  states <- function(key) sapply(fits, function(x) {
    z <- lapply(x$blocks[seq_len(n%/%block)], "[[", key)
    (Reduce("+",z)/length(z))[-seq_len(8L)]
  })
  u <- states("mean_u")
  # Distinguish agreement on the two-dimensional space spanned by mean
  # factor histories from agreement on each economically anchored factor.
  centers <- lapply(fits,function(x) {
    f <- Reduce("+",lapply(x$blocks[seq_len(n%/%block)],"[[","mean_factor"))/(n%/%block)
    stopifnot(nrow(f)==nrow(u),ncol(f)==2L,all(is.finite(f)))
    scale(f,scale=FALSE)
  })
  bases <- lapply(centers,function(x) {
    q <- qr(x)
    stopifnot(q$rank==2L)
    qr.Q(q)
  })
  # Batch means are ratios of integer counts. Recover those counts before
  # comparing to the strict 5% and 95% cutoffs to avoid rounding ties.
  p <- round(n*states("prob_positive"))/n
  both <- t(combn(4L, 2L))
  bind(lapply(seq_len(nrow(both)), function(i) {
    j <- both[i,1]
    k <- both[i,2]
    prob <- p[,c(j,k)]
    conflict <- (prob[,1]>.95 & prob[,2]<.05) | (prob[,1]<.05 & prob[,2]>.95)
    a <- fits[[j]]$trace[seq_len(n),,drop=FALSE]
    b <- fits[[k]]$trace[seq_len(n),,drop=FALSE]
    canonical <- svd(crossprod(bases[[j]],bases[[k]]),nu=0L,nv=0L)$d
    anchors <- diag(cor(centers[[j]],centers[[k]]))
    data.frame(target=fits[[1]]$meta$target, through=warmup+n*thin, left=j, right=k,
               dates=nrow(p), conflict=sum(conflict), mean_abs_prob_gap=mean(abs(prob[,1]-prob[,2])),
               correlation=cor(u[,j],u[,k]),activity_cor=anchors[1],inflation_cor=anchors[2],
               canonical_high=canonical[1],canonical_low=canonical[2],
               gdp_diff=abs(mean(a[,"GDPC1"]-b[,"GDPC1"])),
               unrate_diff=abs(mean(a[,"UNRATE"]-b[,"UNRATE"])))
  }))
}

block_means <- function(t, target, chain, platform, width = 100L) {
  stopifnot(nrow(t) %% width == 0)
  group <- (seq_len(nrow(t))-1L) %/% width + 1L
  ends <- seq(width,nrow(t),by=width)
  x <- t[,c(primary, "orientation"),drop=FALSE]
  x[,3L] <- x[,3L] < 0
  colnames(x)[3L] <- "negative_share"
  data.frame(platform,target,chain,through=warmup+ends*thin,
             rowsum(x, group, reorder=FALSE)/width, row.names=NULL)
}
