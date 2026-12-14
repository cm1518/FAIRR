# From paper/. Compare the four cold chains for each observed target.
# Never pool hot replicas or substitute available chains for missing ones.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L,args[1] %in% c("interim","final"))
final <- args[1]=="final"
out <- args[2]
dir.create(out,showWarnings=FALSE,recursive=TRUE)
source("us_mixing/arms.R")
source("us_mixing/travel.R")
source("us_mixing/retry.R")
source("us_crc/diagnose.R")
cache <- "cache/us-mixing"
jobs <- read.delim(file.path(cache,"jobs.tsv"),colClasses="character")
job_id <- function(x) jobs$job[match(x,jobs$type)]
run_ids <- function(job,tasks) {
  ids <- rep(job,length(tasks))
  retry <- jobs[jobs$type=="retry" & jobs$replaces_job==job,]
  stopifnot(!anyDuplicated(retry$replaces_task))
  idx <- match(tasks,retry$replaces_task)
  ids[!is.na(idx)] <- retry$job[idx[!is.na(idx)]]
  ids
}
plan <- readRDS(file.path(cache,"plans","plan.rds"))
# The 24M ladder-length experiment provides a 2.4M baseline prefix per task.
# Draw and batch counts differ, so isolate the original reader's constants.
baseline <- new.env()
sys.source("us_crc/diagnose.R",envir=baseline)
matched <- identical(unname(plan$schedule[1:3]),c(2400000L,1200000L,1000L))
stopifnot(matched)
nkeep <- 1200L
warmup <- unname(plan$schedule[2])
thin <- unname(plan$schedule[3])
block <- unname(plan$schedule[4])
step <- thin*block
blocks <- nkeep%/%block
stopifnot(blocks*block==nkeep)
aux <- c("b11","b12","b21","b22","lag3_gdp","lag3_prices")

# A verified receipt includes all batches, separately for each independent
# ladder. Diagnostics use the original units, with likelihood dates only for
# the latent-history comparison.
read_run <- function(path,job_no,task,target,chain,arm) {
  meta <- readRDS(file.path(path,"setup.rds"))
  done <- readRDS(file.path(path,"complete.rds"))
  b <- lapply(0:blocks,function(i) readRDS(file.path(path,sprintf("block-%02d.rds",i))))
  settings <- options_us(arm)
  start <- b[[1]]$info
  last <- b[[blocks+1L]]$info
  stopifnot(meta$target==target,meta$chain==chain,meta$job==job_no,meta$method==arm,
            meta$task==task,done$job==job_no,done$task==task,done$blocks==blocks,
            meta$series==209L,meta$quarters==c(155,216,240,180)[match(target,targets)],
            meta$seed==912000L+100L*match(target,targets)+chain-1L,
            identical(meta$schedule,plan$schedule),start$iteration==warmup,
            all(start$parameter$attempted==0),all(last$parameter$nonfinite==0),
            identical(done$exchanges$powers,meta$powers),
            identical(meta$powers,if(settings$tempered) plan$ladders[[paste(target,arm,sep="_")]] else 1))
  if (settings$tempered) stopifnot(last$trips==done$exchanges$trips,
         length(meta$powers)==96L,meta$workers==8L,all(done$exchanges$attempted==600000L),
         all(done$exchanges$accepted<=done$exchanges$attempted))
  prev <- start
  for (k in seq_len(blocks)) {
    obj <- b[[k+1L]]
    z <- obj$trace
    info <- obj$info
    stopifnot(identical(colnames(z),required),nrow(z)==block,all(is.finite(z)),
              max(abs(z[,"GDPC1"]-z[,"gdp_plus"]-z[,"gdp_minus"]))<1e-10,
              max(abs(z[,"UNRATE"]-z[,"u_plus"]-z[,"u_minus"]))<1e-10,
              length(obj$mean_u)==meta$quarters,all(is.finite(obj$mean_u)),
              length(obj$prob_positive)==meta$quarters,all(obj$prob_positive>=0 & obj$prob_positive<=1),
              info$elapsed>prev$elapsed,info$iteration==warmup+step*k,
              all(abs(z[,"orientation"])==1),info$end_sign==z[block,"orientation"],
              sum(diff(c(prev$end_sign,z[,"orientation"]))!=0)<=info$changes,
              info$changes%%2==(prev$end_sign!=info$end_sign),
              sum(z[,"orientation"]<0)<=info$negative,info$negative<=step,
              prev$joint_attempts<=info$joint_attempts,info$joint_accepts<=info$joint_attempts,
              identical(start$parameter$tuning,info$parameter$tuning),
              identical(start$parameter$shape_cholesky,info$parameter$shape_cholesky),
              identical(start$proposal,info$proposal),identical(start$scale,info$scale),
              all(info$parameter$attempted==step*k),info$weave[5,1]==step*k,
              is.null(info$ellipse)==!settings$elliptical,is.null(info$windows)==!settings$joint_shock,
              is.null(info$transport)==!settings$transport_update,
              is.null(info$parameter$independent_refreshes)==!settings$coupled)
    if(settings$elliptical) stopifnot(info$ellipse["attempted"]==info$ellipse["completed"],
      info$ellipse["angles"]==sum(info$ellipse[c(2,4:6)]),info$joint_accepts==info$joint_attempts)
    if(settings$joint_shock) stopifnot(info$windows$numerical_failures==0)
    if(settings$transport_update) stopifnot(sum(info$transport$attempted)==step*k/5,
        identical(info$transport$tuning,start$transport$tuning),
        identical(info$transport$cholesky,start$transport$cholesky),
        all(info$transport$nonfinite==0))
    prev <- info
  }
  list(meta=meta,trace=bind(lapply(b[-1],"[[","trace")),blocks=b[-1],
       start=start,end=last,receipt=done)
}
stats_run <- function(f,arm) {
  m <- f$meta
  z <- f$trace
  start <- f$start
  end <- f$end
  e <- end$ellipse-start$ellipse
  x <- f$receipt$exchanges
  pt <- options_us(arm)$tempered
  group <- function(n) sum(vapply(f$blocks,function(b) b$info[[n]],0))
  data.frame(method=arm,target=m$target,chain=m$chain,job=m$job,task=m$task,seed=m$seed,
    workers=if(arm=="baseline") 1L else m$workers,seconds=end$elapsed,warm_seconds=start$elapsed,
    gdp=mean(z[,"GDPC1"]),unemployment=mean(z[,"UNRATE"]),
    loglik=mean(z[,"log_likelihood"]),log_joint=mean(z[,"log_joint"]),
    negative_fraction=group("negative")/(nkeep*thin),switches=group("changes"),
    retained_switches=sum(diff(z[,"orientation"])!=0),
    impact_attempts=end$joint_attempts-start$joint_attempts,
    impact_completed=end$joint_accepts-start$joint_accepts,
    angles=if(length(e)) unname(e["angles"]) else NA_real_,
    sign_rejections=if(length(e)) unname(e["sign_rejections"]) else NA_real_,
    orientation_rejections=if(length(e)) unname(e["orientation_rejections"]) else NA_real_,
    singular_rejections=if(length(e)) unname(e["singular_rejections"]) else NA_real_,
    refreshes=sum(end$parameter$independent_refreshes),
    windows=sum(end$windows$attempted),windows_accepted=sum(end$windows$accepted),
    windows_sign_moves=sum(end$windows$sign_accepted),windows_flips=sum(end$windows$flips_accepted),
    transport=sum(end$transport$attempted),transport_accepted=sum(end$transport$accepted),
    transport_sign_moves=sum(end$transport$sign_accepted),transport_flips=sum(end$transport$flips_accepted),
    trips=if(pt) x$trips else NA_real_,weakest=if(pt) min(x$accepted/x$attempted) else NA_real_,
    median_swap=if(pt) median(x$accepted/x$attempted) else NA_real_)
}
summaries <- chains <- diagnostics <- histories <- proposals <- by_batch <- swaps <- ranks <- list()
stability <- stable_gaps <- list()
tempered_draws <- list()
window <- data.frame(window="matched",first=1L,last=nkeep)
for(k in seq_along(methods_us)) for(j in seq_along(targets)) {
  target <- targets[j]
  arm <- methods_us[k]
  tag <- paste(target,arm,sep="_")
  if (arm=="baseline") {
    tasks <- (j-1L)*4L+1:4
    fits <- lapply(tasks,function(i) baseline$read_task(file.path("cache",paste0("us-",job),"runs",job),i,2L))
    analyzer <- baseline
  } else {
    hot <- k>=7L
    job_no <- job_id(if(hot) "heated" else "cold")
    tasks <- (k-if(hot) 7L else 2L)*16L+(j-1L)*4L+1:4
    job_no <- run_ids(job_no,tasks)
    paths <- file.path(cache,"runs",job_no,tasks)
    if (!all(file.exists(file.path(paths,"diagnostic.sha256")))) {
      if (final) stop("Missing receipt for ",tag)
      next
    }
    fits <- lapply(1:4,function(i) read_run(paths[i],job_no[i],tasks[i],target,i,arm))
    analyzer <- environment()
  }
  stopifnot(all(vapply(fits,function(f) identical(f$meta$scales,fits[[1]]$meta$scales),TRUE)))
  trace <- lapply(fits,"[[","trace")
  ch <- bind(lapply(fits,stats_run,arm=arm))
  hist <- analyzer$compare_histories(fits,nkeep)
  pa <- bind(lapply(fits,analyzer$parameter_stats,through=nkeep))
  d <- diagnose(trace,target,window,fields=setdiff(required,"orientation"))
  d$group <- ifelse(d$field%in%primary,"primary",ifelse(d$field%in%aux,"structural","other"))
  d$wall_hours <- max(ch$seconds)/3600
  d$allocated_cpu_hours <- sum(ch$workers*ch$seconds)/3600
  # These are mechanical ratios. A failed convergence check disqualifies a
  # chain set from any efficiency recommendation.
  d$bulk_per_wall_hour <- d$bulk/d$wall_hours
  d$bulk_per_cpu_hour <- d$bulk/d$allocated_cpu_hours
  d$tail_per_wall_hour <- d$tail/d$wall_hours
  d$tail_per_cpu_hour <- d$tail/d$allocated_cpu_hours
  focus <- d[d$group=="primary",]
  summaries[[tag]] <- data.frame(method=arm,target,primary_pass=sum(focus$pass),
    structural_pass=sum(d$pass[d$group=="structural"]),all_pass=all(d$pass),
    gdp_rhat=focus$rhat[1],unrate_rhat=focus$rhat[2],
    min_bulk=min(focus$bulk),min_tail=min(focus$tail),max_spread=max(focus$spread),
    median_conflict=median(hist$conflict),max_conflict=max(hist$conflict),
    median_sign_prob_gap=median(hist$mean_abs_prob_gap),min_trips=if(k>6) min(ch$trips) else NA_real_,
    max_trips=if(k>6) max(ch$trips) else NA_real_,
    floor_scales=sum(pa$tuning<=1e-4),min_acceptance=min(pa$acceptance),
    wall_hours=d$wall_hours[1],allocated_cpu_hours=d$allocated_cpu_hours[1])
  chains[[tag]] <- ch
  diagnostics[[tag]] <- data.frame(method=arm,d)
  histories[[tag]] <- data.frame(method=arm,hist)
  proposals[[tag]] <- data.frame(method=arm,pa)
  ranks[[tag]] <- data.frame(method=arm,rank_counts(trace,target,"CRC",window))
  by_batch[[tag]] <- data.frame(method=arm,bind(lapply(1:4,function(i)
      block_means(trace[[i]],target,i,"CRC"))))
  # Supplementary stability checks for the two tempered specifications.
  # The original decision rule uses all 1,200 saved draws per cold chain.
  if(k>6) {
    # Keep the two cold samples separate. Compare empirical distributions
    # as well as means, without assuming that matching seeds are independent.
    across_dates <- function(key) {
      paths <- lapply(fits,function(f) Reduce("+",lapply(f$blocks,"[[",key))/length(f$blocks))
      rowMeans(do.call(cbind,paths))[-(1:8)]
    }
    tempered_draws[[tag]] <- list(traces=bind(trace),pass=all(d$pass),
      positive=across_dates("prob_positive"),history=across_dates("mean_u"))
    thirds <- data.frame(window=paste0("third",1:3),first=c(1,401,801),last=c(400,800,1200))
    stability[[tag]] <- data.frame(method=arm,diagnose(trace,target,thirds))
    if(all(d$pass)) {
      stable_gaps[[tag]] <- bind(lapply(primary,function(field) {
        m <- sapply(trace,function(z) z[,field])
        q <- quantile(m,c(.025,.5,.975),names=FALSE)
        data.frame(method=arm,target,field,mean=mean(m),sd=sd(c(m)),
                   lower=q[1],median=q[2],upper=q[3],mcse=posterior::mcse_mean(m))
      }))
    }
  }
  if(k>6) swaps[[tag]] <- bind(lapply(fits,function(f) {
    x <- f$receipt$exchanges
    data.frame(method=arm,target,chain=f$meta$chain,edge=seq_along(x$attempted),
      cold=head(x$powers,-1),hot=tail(x$powers,-1),attempted=x$attempted,accepted=x$accepted,
      expected=x$expected/x$attempted)
  }))
}
tables <- list(comparison=summaries,chains=chains,diagnostics=diagnostics,histories=histories,
               proposals=proposals,ranks=ranks,batches=by_batch,exchanges=swaps,
               stability=stability,stable_gaps=stable_gaps)
for (key in names(tables)) if(length(tables[[key]]))
  write.csv(bind(tables[[key]]),file.path(out,paste0(key,".csv")),row.names=FALSE)
if(length(swaps)) {
  trips <- travel_table(bind(chains),bind(swaps))
  write.csv(trips,file.path(out,"travel.csv"),row.names=FALSE)
}
if(final && any(jobs$type=="retry")) {
  write.csv(compare_retries(cache,jobs),file.path(out,"retry.csv"),row.names=FALSE)
}
if(final) {
  agreement <- history_agreement <- list()
  for(target in targets) {
    left <- tempered_draws[[paste0(target,"_tempered")]]
    right <- tempered_draws[[paste0(target,"_full")]]
    stopifnot(nrow(left$traces)==4*nkeep,nrow(right$traces)==4*nkeep)
    both_pass <- left$pass && right$pass
    agreement[[target]] <- bind(lapply(setdiff(required,"orientation"),function(field) {
      x <- left$traces[,field]
      y <- right$traces[,field]
      cutoffs <- c(x,y)
      scale <- sqrt((var(x)+var(y))/2)
      delta <- abs(mean(y)-mean(x))
      data.frame(target,field,both_pass,abs_difference=delta,rms_sd=scale,
                 scaled_difference=delta/scale,
                 max_cdf_difference=max(abs(ecdf(x)(cutoffs)-ecdf(y)(cutoffs))))
    }))
    gap <- abs(left$positive-right$positive)
    history_agreement[[target]] <- data.frame(target,both_pass,dates=length(gap),
      mean_abs_prob_gap=mean(gap),max_abs_prob_gap=max(gap),
      correlation=cor(left$history,right$history))
  }
  write.csv(bind(agreement),file.path(out,"agreement.csv"),row.names=FALSE)
  write.csv(bind(history_agreement),file.path(out,"history_agreement.csv"),row.names=FALSE)
}
# Give each target four chains and each gap one vote. Publish a method
# aggregate only with complete diagnostics for all four targets.
complete <- methods_us[vapply(methods_us,function(arm)
  sum(bind(summaries)$method==arm)==length(targets),TRUE)]
by_method <- bind(lapply(complete,function(arm) {
  rows <- function(parts) {
    x <- bind(parts)
    x[x$method==arm,]
  }
  d <- rows(diagnostics)
  main <- d[d$group=="primary",]
  ch <- rows(chains)
  h <- rows(histories)
  p <- rows(proposals)
  stopifnot(nrow(main)==8L,nrow(ch)==16L,nrow(h)==24L,nrow(p)==64L)
  data.frame(method=arm,primary_pass=sum(main$pass),
    structural_pass=sum(d$pass[d$group=="structural"]),min_rhat=min(main$rhat),
    max_rhat=max(main$rhat),min_bulk=min(main$bulk),max_bulk=max(main$bulk),
    min_tail=min(main$tail),max_tail=max(main$tail),
    min_acceptance=min(p$acceptance),floor_scales=sum(p$tuning<=1e-4),
    no_switches=sum(ch$switches==0),median_conflict=median(h$conflict),
    max_conflict=max(h$conflict),total_trips=sum(ch$trips),
    max_hours=max(ch$seconds)/3600,allocated_cpu_hours=sum(ch$seconds*ch$workers)/3600)
}))
write.csv(by_method,file.path(out,"by_method.csv"),row.names=FALSE)
print(bind(summaries)[,c("method","target","primary_pass","gdp_rhat","unrate_rhat","min_bulk",
                          "median_conflict","min_trips","max_trips")],digits=4,row.names=FALSE)
