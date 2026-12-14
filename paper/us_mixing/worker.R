# One independent cold chain or one complete temperature ladder.
args <- commandArgs(TRUE)
source("us_mixing/run.R")
lib <- mixing_lib(args[1])
inputs <- readRDS(args[2])
plan <- readRDS(args[3])
heated <- args[4]=="heated"
job <- args[5]
task <- as.integer(args[6])
workers <- as.integer(args[7])
out <- args[8]
stopifnot(identical(names(inputs),targets),args[4]%in%c("cold","heated"),grepl("^[0-9]+$",job),
          task>=1L,task<=if(heated) 32L else 80L,workers==if(heated) 8L else 1L,
          dir.exists(out),!length(list.files(out)))
method <- methods_us[(if(heated) 7L else 2L)+(task-1L)%/%16L]
x <- inputs[[1L+((task-1L)%/%4L)%%4L]]
id <- design(x)
chain <- 1L+(task-1L)%%4L
seed <- x$seeds[chain]
powers <- if(heated) plan$ladders[[paste(x$target,method,sep="_")]] else 1
schedule <- plan$schedule
stopifnot(length(powers)==if(heated) 96L else 1L,all(diff(powers)<0),powers[1]==1)
meta <- list(job=job,task=task,method=method,target=x$target,chain=chain,seed=seed,
             schedule=schedule,workers=workers,powers=powers,host=Sys.info()[["nodename"]],
             series=ncol(x$y),quarters=nrow(x$y),scales=id$scales)
publish_file(meta,file.path(out,"setup.rds"))
step <- schedule["thin"]*schedule["block"]
blocks <- (schedule["iter"]-schedule["warmup"])%/%step
t0 <- proc.time()["elapsed"]
cat(format(Sys.time(),tz="UTC"),method,x$target,chain,seed,schedule,workers,"workers\n")
publish <- function(batch,info) {
  k <- as.integer((info$iteration-schedule["warmup"])/step)
  stopifnot(k>=0L,k<=blocks,length(batch)==if(k==0L) 0L else schedule["block"])
  snap <- snapshot(batch,info,id)
  snap$info$elapsed <- unname(proc.time()["elapsed"]-t0)
  if (k>0L) {
    publish_file(snap$draws,file.path(out,sprintf("draws-%02d.rds",k)))
    snap$draws <- NULL
  }
  publish_file(snap,file.path(out,sprintf("block-%02d.rds",k)))
  cat(format(Sys.time(),tz="UTC"),"iteration",info$iteration,"elapsed",snap$info$elapsed,
      "trips",info$trips,"switches",info$changes,
      "means",if(k>0L) round(colMeans(snap$trace[,1:2]),4),"\n")
  flush.console()
}
result <- run_ladder(lib,id,method,seed,schedule,powers,workers,publish)
stopifnot(length(list.files(out,"^block-[0-9]+.rds$"))==blocks+1L,
          length(list.files(out,"^draws-[0-9]+.rds$"))==blocks)
publish_file(result[c("final","factor","seed")],file.path(out,"final.rds"))
receipt <- c(result[c("exchanges","elapsed","cpu")],list(job=job,task=task,blocks=blocks))
publish_file(receipt,file.path(out,"complete.rds"))
cat(format(Sys.time(),tz="UTC"),"finished",method,x$target,chain,result$elapsed,"seconds\n")
