# One held-out timing and mixing pilot per design and sampler.
source("validation/square_crc/run.R")

# Balance the order by replication, randomizing cells and the four arms
# within each cell. Every arm of a cell has identical data and chain seeds.
square_schedule <- function(n,selected=NULL) {
  default <- is.null(selected)
  set.seed(if(default) 71621L else 71622L)
  out <- do.call(rbind,lapply(seq_len(n),function(i) {
    do.call(rbind,lapply(sample(square_cells$cell),function(cell) {
      data.frame(cell=cell,replication=i,arm=sample(square_arms$arm))
    }))
  }))
  if(default) {
    out$iter <- 120000L
    out$allowance <- 3600L
  } else {
    key <- function(z) paste(z$cell,z$arm)
    m <- match(key(out),key(selected))
    stopifnot(!anyNA(m))
    out$iter <- selected$iter[m]
    out$allowance <- selected$allowance[m]
  }
  data.frame(task=seq_len(nrow(out)),out,row.names=NULL)
}

square_pilots <- function(job) {
  plan <- read.delim("runtime/pilot.tsv")
  stopifnot(identical(plan,square_schedule(1L)))
  src <- square_source()
  do.call(rbind,lapply(plan$task,function(i) {
    f <- square_file("pilot",i)
    x <- readRDS(f)
    s <- x$status
    cfg <- square_config("pilot",plan[i,])
    z <- square_primary(x$targets)
    resource <- read.delim(sprintf("runs/pilot/resources/%s.%d.tsv",job,i))
    stopifnot(identical(src,x$source),identical(cfg,x$config),s$job==job,s$task==i,
              s$elapsed>0,s$fit_seed==square_seed("pilot",1,cfg$cell),
              s$data_seed==square_seed("pilot",1),s$passed==all(z$passed),
              resource$exit==0,resource$job==job,resource$task==i,
              identical(square_blocks(x$blocks,cfg),x$rates))
    worst <- function(x,fun) if(all(is.finite(x))) fun(x) else NA_real_
    data.frame(cfg[c("cell","truth","input","estimator","arm","iter")],
               job,task=i,fit_seconds=s$elapsed,elapsed=max(s$elapsed,resource$seconds),
               passed=s$passed,min_bulk=worst(z$bulk,min),min_tail=worst(z$tail,min),
               max_rhat=worst(z$rhat,max),md5=unname(tools::md5sum(f)))
  }))
}

# A single pilot informs a conservative tier, without assuming that ESS
# extrapolates linearly or omitting slow chains. All four arms use that tier.
square_select <- function(pilots) {
  stopifnot(nrow(pilots)==32L,all(pilots$iter==120000L),all(pilots$elapsed>0),
            !anyDuplicated(pilots[c("cell","arm")]),
            setequal(pilots$cell,1:8),setequal(pilots$arm,square_arms$arm))
  x <- pilots
  x$pilot_iter <- pilots$iter
  for(cell in 1:8) {
    i <- x$cell==cell
    good <- function(rhat,ess) isTRUE(all(x$max_rhat[i]<rhat & x$min_bulk[i]>=ess & x$min_tail[i]>=ess))
    x$iter[i] <- if(good(1.03,100)) 600000L else if(good(1.10,20)) 2400000L else 4000000L
  }
  # Pool timing across like tasks to guard against unusually fast pilot hosts.
  x$seconds <- pmax(x$elapsed,ave(x$elapsed,x$input,x$arm,FUN=median))
  x$allowance <- ceiling(1.5*x$seconds*x$iter/x$pilot_iter+60)
  x[order(x$cell,x$arm),]
}

square_budget <- function(selected,submitted,now=Sys.time()) {
  stamp <- function(t) format(t,"%Y-%m-%dT%H:%M:%SZ",tz="UTC")
  start <- as.POSIXct(submitted,format="%Y-%m-%dT%H:%M:%SZ",tz="UTC")
  end <- start+72*3600
  seconds <- as.numeric(difftime(end,now,units="secs"))
  stopifnot(seconds>0,seconds<=72*3600,nrow(selected)==32L)
  costs <- selected$allowance+150
  # List scheduling bound on eight always-busy four-core slots. The additional
  # margin accounts for delays between calibration and login-host submission.
  available <- seconds-12*3600-600
  n <- min(9999L,floor((available-7/8*max(costs))*8/sum(costs)))
  if(n<1L) stop("Insufficient time for one matched replication")
  bound <- n*sum(costs)/8+7/8*max(costs)
  stopifnot(bound<=available)
  data.frame(first_submission_utc=submitted,planned_utc=stamp(now),deadline_utc=stamp(end),
             requested_concurrency=16L,budgeted_concurrency=8L,safety_factor=1.5,
             startup_seconds=60,task_overhead_seconds=150,queue_collection_hours=12,
             dispatch_margin_seconds=600,replications=n,tasks=32L*n,compute_hours=bound/3600,
             worst_rate_mcse=sqrt(.25/n),parameter_update="joint",shock_update="current",
             shock_structure="square",shocks=2L,r=2L)
}

if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  if(identical(args,"pilot")) {
    write.table(square_schedule(1L),"runtime/pilot.tsv",sep="\t",quote=FALSE,row.names=FALSE)
  } else {
    j <- read.delim("launch/jobs.tsv")
    stopifnot(identical(args,"report"),j$controller==Sys.getenv("JOB_ID"))
    pilots <- square_pilots(j$pilot)
    selected <- square_select(pilots)
    budget <- square_budget(selected,j$first_submission_utc)
    plan <- square_schedule(budget$replications,selected)
    stopifnot(nrow(plan)==budget$tasks,budget$deadline_utc==j$deadline_utc,dir.create("plans"))
    write.csv(budget,"plans/budget.csv",row.names=FALSE)
    write.csv(pilots,"plans/pilots.csv",row.names=FALSE)
    write.csv(selected,"plans/selected.csv",row.names=FALSE)
    write.table(plan,"plans/production.tsv",sep="\t",quote=FALSE,row.names=FALSE)
    saveRDS(square_source(),"plans/source.rds")
    print(budget,row.names=FALSE)
  }
}
