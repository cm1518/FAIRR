# Rscript plan.R ROOT PILOT_JOB SUBMITTED_UTC [AS_OF_UTC]
source("validation/impact_crc/design.R")
impact_plan <- function(root,pilot,submitted,now=Sys.time(),limit=16L) {
  utc <- function(t) format(t,"%Y-%m-%dT%H:%M:%SZ",tz="UTC")
  parse <- function(t) as.POSIXct(t,format="%Y-%m-%dT%H:%M:%SZ",tz="UTC")
  start <- parse(submitted)
  deadline <- start+72*3600
  remaining <- as.numeric(difftime(deadline,now,units="secs"))
  stopifnot(remaining>0,remaining<=72*3600)
  files <- list.files(file.path(root,"runs/pilot"),pattern="[.]rds$",recursive=TRUE,full.names=TRUE)
  records <- lapply(files,readRDS)
  src <- if(length(records)) records[[1]]$source else stop("No returned timing pilots")
  timing <- lapply(seq_along(records),function(i) {
    x <- records[[i]]
    cfg <- x$config; s <- x$status
    stopifnot(s$job_id==pilot,s$task_id==cfg$cell,cfg$stage=="pilot",cfg$replication==1,
      identical(x$source,src),s$fit_seed==impact_chain_seed("pilot",1,cfg$cell),
      all(unlist(cfg[names(impact_dim)])==impact_dim),cfg$cores==4,s$elapsed>0,
      cfg$iter %in% c(120000L,600000L,2400000L,4000000L),
      cfg$warmup==cfg$iter/2L,cfg$thin*cfg$retained==cfg$warmup,
      identical(s$passed,impact_quality(x$targets,cfg$estimator)))
    resource <- file.path(root,"runs/pilot/resources",sprintf("%s.%s.%d.tsv",pilot,s$task_id,cfg$iter))
    z <- read.delim(resource)
    stopifnot(z$exit==0L,z$job==as.numeric(pilot),z$task==cfg$cell,z$cell==cfg$cell,z$iter==cfg$iter)
    targets <- subset(x$targets,role %in% c("target_impact","target_lag","cross_impact") &
      kind=="contrast" & !constant)
    data.frame(cfg[c("cell","truth","input","estimator","iter")],job=s$job_id,task=s$task_id,
      elapsed=max(s$elapsed,z$end-z$begin),passed=s$passed,
      min_bulk=min(targets$bulk),min_tail=min(targets$tail),max_rhat=max(targets$rhat),
      md5=unname(tools::md5sum(files[i])))
  })
  timing <- do.call(rbind,timing)
  stopifnot(!anyDuplicated(timing[c("cell","iter")]),setequal(timing$cell,impact_cells$cell))
  # Use the shortest tier passing the prespecified checks, otherwise the longest
  # completed tier within the pilot limit. Preserve all failures in reports.
  chosen <- do.call(rbind,lapply(split(timing,timing$cell),function(z) {
    passing <- which(z$passed)
    i <- if(length(passing)) passing[which.min(z$iter[passing])] else which.max(z$iter)
    z[i,,drop=FALSE]
  }))
  chosen <- chosen[order(chosen$cell),]
  chosen$allowance <- ceiling(1.5*chosen$elapsed+60)
  width <- max(1L,floor(limit/2L))
  reserve <- 12*3600
  # List-scheduling bound for heterogeneous jobs on width always-busy slots.
  bound <- function(n) n*sum(chosen$allowance)/width+(1-1/width)*max(chosen$allowance)
  n <- which(vapply(1:100,function(i) bound(i)<=remaining-reserve,logical(1)))
  if(!length(n)) stop("Insufficient calendar time for all 12 matched cells")
  n <- max(n)
  plan <- expand.grid(cell=impact_cells$cell,replication=seq_len(n))
  plan <- data.frame(task=seq_len(nrow(plan)),plan,iter=chosen$iter[plan$cell],allowance=chosen$allowance[plan$cell])
  budget <- data.frame(pilot_job=pilot,first_submission_utc=submitted,as_of_utc=utc(now),
    deadline_utc=utc(deadline),requested_concurrency=limit,budgeted_concurrency=width,
    safety_factor=1.5,startup_seconds=60,queue_collection_hours=12,replications=n,
    tasks=nrow(plan),compute_hours=bound(n)/3600,worst_rate_mcse=sqrt(.25/n),
    pilot_qualified=sum(chosen$passed),pilot_cells=nrow(chosen))
  out <- file.path(root,"plans")
  dir.create(out,showWarnings=FALSE)
  results <- c("production.tsv","budget.csv","pilots.csv","selected.csv","source.rds")
  if(any(file.exists(file.path(out,results)))) stop("Existing plan would be overwritten")
  write.table(plan,file.path(out,"production.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  write.csv(budget,file.path(out,"budget.csv"),row.names=FALSE)
  write.csv(timing,file.path(out,"pilots.csv"),row.names=FALSE)
  write.csv(chosen,file.path(out,"selected.csv"),row.names=FALSE)
  saveRDS(src,file.path(out,"source.rds"))
  print(budget,row.names=FALSE)
  invisible(budget)
}
if(sys.nframe()==0L) {
  a <- commandArgs(TRUE);stopifnot(length(a) %in% 3:4)
  now <- if(length(a)==4L) as.POSIXct(a[4],format="%Y-%m-%dT%H:%M:%SZ",tz="UTC") else Sys.time()
  impact_plan(a[1],a[2],a[3],now)
}
