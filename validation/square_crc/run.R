# Rscript --vanilla validation/square_crc/run.R STAGE TASK
source("validation/square_crc/design.R")

# A task's output is immutable, including on an array restart.
square_source <- function() {
  loadNamespace("FAIRR")
  native <- getLoadedDLLs()[["FAIRR"]][["path"]]
  files <- c("campaign.sha256","runtime/native.sha256")
  sig <- if(all(file.exists(files))) tools::md5sum(files) else NULL
  c(sig,native=unname(tools::md5sum(native)))
}

square_config <- function(stage,row,p=245L,T=271L,retained=400L,cores=4L) {
  cfg <- square_cells[row$cell,]
  opts <- square_arms[match(row$arm,square_arms$arm),]
  iter <- row$iter
  stopifnot(stage %in% c("pilot","report"),cfg$cell==row$cell,opts$arm==row$arm,
            iter%%(2*retained)==0,retained>=4L,cores %in% 1:4)
  data.frame(stage,task=row$task,replication=row$replication,cfg,opts,
             p,T,r=2L,shocks=2L,H=8L,chains=4L,cores,iter,warmup=iter%/%2L,
             thin=iter%/%(2L*retained),retained,shock_structure="square",
             shock_update="current",parameter_update="joint",row.names=NULL)
}

square_blocks <- function(blocks,cfg) {
  n <- cfg$iter-cfg$warmup
  counts <- c(parameter_blocks=4*n,column_blocks=2*n,
              transport_blocks=ceiling(cfg$iter/5)-ceiling(cfg$warmup/5))
  enabled <- c(TRUE,cfg$column_update,cfg$transport_update)
  stopifnot(identical(names(blocks),names(counts)[enabled]))
  do.call(rbind,lapply(names(blocks),function(k) {
    stopifnot(length(blocks[[k]])==4L)
    do.call(rbind,lapply(seq_along(blocks[[k]]),function(i) {
      x <- blocks[[k]][[i]]
      stopifnot(sum(x$attempted)==counts[k],length(x$accepted)==length(x$attempted),
                length(x$nonfinite)>0L,all(x$nonfinite==0),all(x$accepted>=0 & x$accepted<=x$attempted))
      tally <- function(field) if(is.null(x[[field]])) NA_real_ else sum(x[[field]])
      data.frame(block=k,chain=i,attempted=sum(x$attempted),accepted=sum(x$accepted),
                 nonfinite=sum(x$nonfinite),rejected=tally("rejected"),sign_rejections=tally("sign_rejections"),
                 orientation_rejections=tally("orientation_rejections"),singular_rejections=tally("singular_rejections"),
                 sign_proposed=tally("sign_proposed"),sign_accepted=tally("sign_accepted"),
                 flips_proposed=tally("flips_proposed"),flips_accepted=tally("flips_accepted"))
    }))
  }))
}

square_run <- function(stage,row,dest,p=245L,T=271L,retained=400L,cores=4L) {
  cfg <- square_config(stage,row,p,T,retained,cores)
  src <- square_source()
  id <- Sys.getenv("JOB_ID")
  seed <- square_seed(stage,cfg$replication,cfg$cell)
  if(file.exists(dest)) {
    x <- readRDS(dest)
    stopifnot(identical(x$config,cfg),identical(x$source,src),x$status$job==id)
    return(invisible(x))
  }
  d <- square_data(cfg$truth,cfg$replication,stage,p,T)
  z <- if(cfg$input=="observed") d$shocks[,1] else
    FAIRR::fair_proxy(d$m,reliability_prior=c(1,1),center=0,scale=1)
  start <- proc.time()
  fit <- FAIRR::factorfair(d$Y,z,r=2L,anchors=1:2,H=8L,asym=TRUE,chains=4L,
      iter=cfg$iter,warmup=cfg$warmup,thin=cfg$thin,cores=cores,seed=seed,keep_draws=TRUE,
      impact=square_impact(cfg$estimator),shock_structure="square",parameter_update="joint",
      shock_update="current",column_update=cfg$column_update,transport_update=cfg$transport_update)
  elapsed <- proc.time()-start
  opts <- c("shock_structure","parameter_update","shock_update","column_update","transport_update")
  for(k in opts) stopifnot(identical(fit$data[[k]],cfg[[k]]))
  stopifnot(identical(fit$data$chain_seeds,as.integer(seed+0:3)),length(fit$draws)==4L,
            is.null(fit$diagnostics$shock_blocks))
  blocks <- Filter(Negate(is.null),list(parameter_blocks=fit$diagnostics$parameter_blocks,
    column_blocks=fit$diagnostics$column_blocks,transport_blocks=fit$diagnostics$transport_blocks))
  rates <- square_blocks(blocks,cfg)
  score <- square_response(d,fit,cfg$input,cfg$estimator)
  score$paths <- square_paths(d,fit,cfg$input)
  if(cfg$input=="two_weak") {
    a <- fit$proxy$measurement
    score$reliability <- a[a$parameter=="reliability",c("proxy","mean","low","high")]
    stopifnot(nrow(score$reliability)==2L)
  }
  status <- data.frame(job=id,task=row$task,host=Sys.info()[["nodename"]],
      fit_seed=seed,data_seed=d$data_seed,elapsed=unname(elapsed["elapsed"]),
      cpu=sum(elapsed[c("user.self","sys.self","user.child","sys.child")],na.rm=TRUE),
      passed=all(square_primary(score$targets)$passed))
  x <- c(list(config=cfg,source=src,status=status,blocks=blocks,rates=rates),score)
  dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
  tmp <- tempfile(tmpdir=dirname(dest))
  on.exit(unlink(tmp))
  saveRDS(x,tmp,version=2L)
  if(!file.link(tmp,dest)) stop("Could not publish checkpoint ",dest)
  print(cbind(cfg[c("cell","arm","iter","replication")],status),row.names=FALSE)
  invisible(x)
}

square_file <- function(stage,task) sprintf("runs/%s/checkpoints/task-%05d.rds",stage,task)
if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stage <- args[1]; task <- as.integer(args[2])
  stopifnot(length(args)==2L,stage %in% c("pilot","report"),task==as.integer(Sys.getenv("SGE_TASK_ID")))
  plan <- read.delim(if(stage=="pilot") "runtime/pilot.tsv" else "plans/production.tsv")
  stopifnot(plan$task[task]==task)
  square_run(stage,plan[task,],square_file(stage,task))
}
