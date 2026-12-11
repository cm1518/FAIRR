# Run one public factorfair fit from the repository root:
# Rscript --vanilla validation/large_panel_crc/run.R STAGE OUTDIR TRUTH METHOD REP ITER WARMUP THIN CORES [P T]
source("validation/large_panel_crc/design.R")
source("validation/large_panel_crc/score.R")

large_source <- function() {
  ns <- asNamespace("FAIRR")
  funcs <- ls(ns,all.names=TRUE)
  funcs <- sort(funcs[grepl("^(factorfair$|fair_factor|fair_proxy|fair_fieller|fair_integer|fair_series)",funcs)])
  tmp <- tempfile()
  on.exit(unlink(tmp))
  for(n in funcs) {
    obj <- get(n,ns,inherits=FALSE)
    if(is.function(obj)) cat(n,deparse(formals(obj)),deparse(body(obj)),file=tmp,sep="\n",append=TRUE)
  }
  scripts <- c("validation/factor_fair/mc_design.R",file.path("validation/large_panel_crc",c("design.R","run.R","score.R")))
  dll <- getLoadedDLLs()[["FAIRR"]][["path"]]
  if(is.null(dll) || !file.exists(dll)) stop("Could not identify the installed FAIRR native library.")
  stats::setNames(unname(tools::md5sum(c(scripts,tmp,dll))),c(scripts,"installed factor functions","installed native library"))
}

large_run <- function(args) {
  if(!length(args) %in% c(9L,11L)) stop("Expected STAGE OUTDIR TRUTH METHOD REP ITER WARMUP THIN CORES [P T].")
  stage <- match.arg(args[1L],large_stage)
  out <- args[2L]
  truth <- match.arg(args[3L],large_truths)
  method <- match.arg(args[4L],large_methods)
  values <- as.numeric(args[5:9])
  stopifnot(all(is.finite(values)),all(values==trunc(values)),all(values>=1),values[1L]<=999L,
            values[2L]>values[3L],(values[2L]-values[3L])%%values[4L]==0,values[5L]<=4L)
  rep <- as.integer(values[1L])
  size <- if(length(args)==11L) as.numeric(args[10:11]) else c(large_p,large_T)
  stopifnot(all(is.finite(size)),all(size==as.integer(size)))
  cfg <- data.frame(p=as.integer(size[1L]),T=as.integer(size[2L]),H=large_H,r=2L,K=1L,chains=4L,
                    iter=as.integer(values[2L]),warmup=as.integer(values[3L]),thin=as.integer(values[4L]),
                    cores=as.integer(values[5L]),asym=TRUE)
  cfg$retained <- (cfg$iter-cfg$warmup)%/%cfg$thin
  stopifnot(cfg$retained>=4L)
  dir.create(file.path(out,"checkpoints"),showWarnings=FALSE,recursive=TRUE)
  dir.create(file.path(out,"failed"),showWarnings=FALSE,recursive=TRUE)
  key <- sprintf("%s-%s-%03d",truth,method,rep)
  dest <- file.path(out,"checkpoints",paste0(key,".rds"))
  src <- large_source()
  d <- large_data(truth,rep,stage,cfg$p,cfg$T)
  seed <- large_fit_seed(d,method)
  compatible <- function(existing) {
    s <- existing$status
    isTRUE(s$returned) && identical(stage,s$stage) && identical(truth,s$truth) &&
      identical(method,s$method) && identical(rep,s$rep) && identical(seed,s$fit_seed) &&
      identical(d$data_seed,s$data_seed) &&
      identical(cfg,existing$config) && identical(src,existing$source)
  }
  if(file.exists(dest)) {
    if(!compatible(readRDS(dest))) stop("Incompatible existing checkpoint: ",dest)
    message("Using completed checkpoint ",dest)
    return(invisible(TRUE))
  }
  at <- proc.time()
  fit_seconds <- score_seconds <- NA_real_
  warning_text <- character()
  value <- tryCatch(withCallingHandlers({
    reading <- if(method=="oracle") d$target else
      FAIRR::fair_proxy(d$m,reliability_prior=c(1,1),center=0,scale=1)
    fit <- FAIRR::factorfair(d$Y,reading,r=cfg$r,anchors=colnames(d$Y)[1:2],H=cfg$H,K=cfg$K,
       asym=cfg$asym,chains=cfg$chains,iter=cfg$iter,warmup=cfg$warmup,thin=cfg$thin,cores=cfg$cores,
       seed=seed,keep_draws=TRUE,impact="legacy")
    fit_seconds <- unname((proc.time()-at)["elapsed"])
    stopifnot(identical(fit$data$chain_seeds,as.integer(seed+0:3)))
    result <- large_score(fit,d,method)
    score_seconds <- unname((proc.time()-at)["elapsed"])-fit_seconds
    result
  }, warning=function(w) {
    warning_text <<- unique(c(warning_text,conditionMessage(w)))
    invokeRestart("muffleWarning")
  }),error=identity)
  duration <- proc.time()-at
  ok <- !inherits(value,"error")
  status <- data.frame(stage,truth,method,rep,data_seed=d$data_seed,fit_seed=seed,
    elapsed=unname(duration["elapsed"]),fit_seconds,score_seconds,
    cpu_seconds=sum(duration[c("user.self","sys.self","user.child","sys.child")],na.rm=TRUE),
    returned=ok,error=if(ok) "" else conditionMessage(value),warning=paste(warning_text,collapse=" | "),
    job_id=Sys.getenv("JOB_ID"),task_id=Sys.getenv("SGE_TASK_ID"),host=Sys.info()[["nodename"]],
    R=as.character(getRversion()),package=as.character(utils::packageVersion("FAIRR")))
  record <- c(list(status=status,config=cfg,source=src),if(ok) value else list())
  if(!ok) dest <- tempfile(paste0(key,"-"),tmpdir=file.path(out,"failed"),fileext=".rds")
  tmp <- tempfile(tmpdir=dirname(dest))
  on.exit(unlink(tmp))
  saveRDS(record,tmp,version=2L)
  # Atomic publication without replacing a successful concurrent attempt.
  if(!file.link(tmp,dest) && !(ok && file.exists(dest) && compatible(readRDS(dest)))) {
    stop("Could not publish checkpoint ",dest)
  }
  if(!ok) stop("Fit failed (",dest,"): ",status$error)
  message(sprintf("%s  %d x %d, %.1f wall seconds, %.1f CPU seconds; %s",
                  key,cfg$p,cfg$T,status$elapsed,status$cpu_seconds,dest))
  invisible(TRUE)
}

if(sys.nframe()==0L) large_run(commandArgs(trailingOnly=TRUE))
