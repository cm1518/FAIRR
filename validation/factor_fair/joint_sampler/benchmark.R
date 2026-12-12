# Rscript --vanilla validation/factor_fair/joint_sampler/benchmark.R <scratch> [arm] [cores]
# Run from the repository root on Unix. Use a fresh scratch directory for each build.
library(FAIRR)
source("validation/impact_crc/design.R")
source("validation/factor_fair/impact_recovery/run.R")

bench_arms <- c("current","shocks","parameters","both")
bench_cases <- rbind(
  expand.grid(size="small", input=c("observed","proxy"), model=c("symmetric","dense"),
              replication=1:3, stringsAsFactors=FALSE),
  expand.grid(size="wide", input=c("observed","proxy"), model=c("symmetric","dense"),
              replication=1L, stringsAsFactors=FALSE),
  data.frame(size="delayed", input="observed", model="recursive", replication=1L)
)

bench_inputs <- function(k) {
  row <- bench_cases[k,]
  p <- if (row$size=="wide") 245L else 12L
  T <- if (row$size=="wide") 271L else 144L
  rep_id <- row$replication + 4L*(p==245L)
  if (row$size=="delayed") {
    delayed <- recovery_data(row$replication, recovery_settings)
    # Replay the standard normals used by recovery_data() to score background shocks.
    set.seed(813200L+row$replication)
    u <- matrix(rnorm(2L*(T+5L)), ncol=2L)[5L+seq_len(T), ]
    stopifnot(identical(u[,1], delayed$Z))
    return(list(Y=delayed$Y, target=delayed$Z, background=u[,2,drop=FALSE],
                kernel=array(delayed$target, c(6L,2L)), H=5L, data_seed=813200L+row$replication))
  }
  if (row$model=="dense") impact_data("dense",90L+rep_id,"pilot",p,T) else
    large_data("symmetric",900L+rep_id,"pilot",p,T)
}

bench_run <- function(k, arm, out, cores, binary) {
  row <- bench_cases[k,]
  dst <- file.path(out,sprintf("bench-%02d-%s.rds",k,arm))
  if (file.exists(dst)) {
    old <- readRDS(dst)
    stopifnot(old$meta$binary==binary, old$meta$cores==cores, old$meta$ok)
    return(invisible(NULL))
  }
  d <- bench_inputs(k)
  delayed <- row$size=="delayed"
  asym <- row$model!="symmetric"
  model <- if (row$model=="dense") impact_model("dense") else "recursive"
  r <- ncol(d$background)
  Z <- if (row$input=="observed") d$target else
    fair_proxy(d$m, reliability_prior=c(1,1), center=0, scale=1)
  args <- list(Y=d$Y, Z=Z, r=r, anchors=seq_len(r), H=d$H, asym=asym, impact=model,
               iter=if (delayed) 120000L else 16000L, warmup=if (delayed) 40000L else 6000L,
               thin=switch(row$size, small=10L, wide=25L, delayed=40L),
               seed=if (delayed) 912014L else 83200000L+k*10L,
               chains=4L, cores=cores, keep_draws=TRUE)
  if (arm!="current") {
    args$shock_update <- if (arm %in% c("shocks","both")) "joint" else "current"
    args$parameter_update <- if (arm %in% c("parameters","both")) "joint" else "current"
  }
  meta <- data.frame(case=k, row, arm, p=ncol(d$Y), T=nrow(d$Y), H=d$H, r=r,
                     data_seed=d$data_seed, seed=args$seed, iter=args$iter, warmup=args$warmup,
                     thin=args$thin, chains=4L, cores=cores, binary=binary,
                     FAIRR=as.character(packageVersion("FAIRR")), posterior=as.character(packageVersion("posterior")),
                     R=as.character(getRversion()), platform=R.version$platform)
  timing <- file.path(out, sprintf("time-%02d-%s-",k,arm))
  Sys.setenv(FAIRR_BENCH_TIME=timing)
  gc()
  start <- proc.time()
  fit <- tryCatch(do.call(factorfair,args),error=identity)
  used <- proc.time()-start
  meta$elapsed <- unname(used["elapsed"])
  meta$cpu <- sum(used[c("user.self","sys.self","user.child","sys.child")], na.rm=TRUE)
  meta$ok <- !inherits(fit,"error")
  meta$error <- if (meta$ok) "" else conditionMessage(fit)
  meta$chain_seconds <- NA_real_
  if (meta$ok) {
    stopifnot(identical(fit$data$chain_seeds,seq.int(args$seed,length.out=4L)))
    times <- vapply(fit$data$chain_seeds, function(s) scan(paste0(timing,s),quiet=TRUE), numeric(1))
    meta$chain_seconds <- mean(times)
    # Retain the small traces needed for independent scoring, including shock marginals.
    fit$draws <- lapply(fit$draws,function(z) {
      small <- z[intersect(names(z), c("full_impact","a","b","c","proxy_rho"))]
      small$u_mid <- z$u[ceiling(nrow(d$Y)/2),1,]
      if (!is.null(z[["target"]])) small$target_mid <- z[["target"]][ceiling(nrow(d$Y)/2),]
      small
    })
    fit <- fit[intersect(names(fit),c("draws","diagnostics","irf","innovations","proxy","data"))]
  } else fit <- NULL
  tmp <- tempfile(tmpdir=out)
  saveRDS(list(meta=meta,fit=fit),tmp,compress=FALSE)
  stopifnot(file.rename(tmp,dst))
  message(sprintf("case %02d %s %s %s, elapsed %.2fs, mean chain %.2fs %s",
                  k,arm,row$model,row$input,meta$elapsed,meta$chain_seconds,meta$error))
}

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(length(args)>=1L)
  out <- args[1L]
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  arms <- if (length(args)>=2L) strsplit(args[2],",",fixed=TRUE)[[1L]] else bench_arms
  cores <- if (length(args)>=3L) as.integer(args[3]) else 4L
  stopifnot(all(arms %in% bench_arms), cores %in% 1:4)
  binary <- unname(tools::md5sum(getLoadedDLLs()[["FAIRR"]][["path"]]))
  # Record wall time in each chain process before the public R summaries are built.
  invisible(trace("fair_factor_one_chain",where=asNamespace("FAIRR"),print=FALSE,
      tracer=quote(chain_start <- proc.time()[["elapsed"]]),
      exit=quote(writeLines(as.character(proc.time()[["elapsed"]]-chain_start),
                            paste0(Sys.getenv("FAIRR_BENCH_TIME"),chain_seed)))))
  # Rotate arm order within each matched panel to limit timing artifacts.
  for (k in seq_len(nrow(bench_cases))) {
    order <- 1L+(c(0L,1L,3L,2L)+k+bench_cases$replication[k]-2L)%%4L
    for (arm in intersect(bench_arms[order],arms)) bench_run(k,arm,out,cores,binary)
  }
}
