# Rscript run.R STAGE CELL REP ITER OUTFILE [P T CORES DRAWS] [PARAMETER_UPDATE]
source("validation/impact_crc/design.R")
impact_source <- function() {
  files <- c("R/factorfair.R","R/fair-impact.R","R/RcppExports.R","R/fair-proxy.R",
     "R/fair-fit.R","R/fair-proxy-moment.R","src/factorfair.cpp","src/factorimpact.h",
     "src/factorshocks.h","src/factorparameters.h","src/factorblocks.h","src/factorellipse.h","src/factortempering.h","src/RcppExports.cpp","validation/factor_fair/mc_design.R",
     "validation/large_panel_crc/design.R","validation/large_panel_crc/score.R",
     "validation/impact_crc/design.R","validation/impact_crc/run.R")
  fun <- ls(asNamespace("FAIRR"),all.names=TRUE)
  fun <- sort(fun[grepl("^(factorfair$|fair_impact|fair_factor|fair_proxy|fair_fieller|fair_integer|fair_series)",fun)])
  fingerprint <- tempfile()
  on.exit(unlink(fingerprint))
  writeLines(unlist(lapply(fun,function(f) {
    x <- get(f,asNamespace("FAIRR"))
    if(is.function(x)) c(f,deparse(formals(x)),deparse(body(x))) else f
  })),fingerprint)
  native <- getLoadedDLLs()[["FAIRR"]][["path"]]
  stopifnot(file.exists(native),all(file.exists(files)))
  setNames(unname(tools::md5sum(c(files,fingerprint,native))),
           c(files,"installed factor functions","installed FAIRR library"))
}

impact_run <- function(stage,cell,rep,iter,dest,p=245L,T=271L,cores=4L,retained=400L,
                       parameter_update="current") {
  row <- impact_cells[cell,,drop=FALSE]
  stopifnot(parameter_update %in% c("current","joint"),
            stage %in% c("report","pilot"),cell %in% impact_cells$cell,rep %in% 1:100,
            iter%%(2L*retained)==0L,cores %in% 1:4,retained>=4L)
  warmup <- as.integer(iter/2L); thin <- as.integer(warmup/retained)
  cfg <- data.frame(stage,cell,replication=rep,truth=row$truth,input=row$input,estimator=row$estimator,
                    p,T,H=8L,r=2L,chains=4L,cores,iter,warmup,thin,retained)
  if(parameter_update=="joint") {
    cfg$parameter_update <- parameter_update
    cfg$shock_update <- "current"
  }
  src <- impact_source()
  seed <- impact_chain_seed(stage,rep,cell)
  d <- impact_data(row$truth,rep,stage,p,T)
  if(file.exists(dest)) {
    x <- readRDS(dest)
    stopifnot(identical(x$config,cfg),identical(x$source,src),
              identical(x$status$fit_seed,seed),identical(x$status$data_seed,d$data_seed))
    return(invisible(x))
  }
  dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
  start <- proc.time()
  z <- if(row$input=="oracle") d$target else FAIRR::fair_proxy(d$m,reliability_prior=c(1,1),center=0,scale=1)
  fit <- FAIRR::factorfair(d$Y,z,r=2L,anchors=colnames(d$Y)[1:2],H=d$H,
     impact=impact_model(row$estimator),asym=TRUE,chains=4L,cores=cores,iter=iter,
     warmup=warmup,thin=thin,seed=seed,keep_draws=TRUE,
     parameter_update=parameter_update,shock_update="current")
  stopifnot(identical(fit$data$chain_seeds,as.integer(seed+0:3)))
  score <- impact_score(fit,d,row$input)
  used <- proc.time()-start
  status <- data.frame(fit_seed=seed,data_seed=d$data_seed,
    job_id=Sys.getenv("JOB_ID"),task_id=Sys.getenv("SGE_TASK_ID"),host=Sys.info()[["nodename"]],
    elapsed=unname(used["elapsed"]),cpu=sum(used[c("user.self","sys.self","user.child","sys.child")],na.rm=TRUE),
    passed=impact_quality(score$targets,row$estimator))
  x <- c(list(config=cfg,status=status,source=src),score)
  if(parameter_update=="joint") {
    blocks <- fit$diagnostics$parameter_blocks
    stopifnot(fit$data$parameter_update=="joint",fit$data$shock_update=="current",
              is.null(fit$diagnostics$shock_blocks),length(blocks)==4L)
    for(b in blocks) stopifnot(identical(dim(b$attempted),c(2L,3L)),
      all(b$attempted==iter-warmup),all(b$accepted<=b$attempted),all(b$nonfinite==0))
    x$parameter_blocks <- blocks
  }
  tmp <- tempfile(tmpdir=dirname(dest))
  on.exit(unlink(tmp))
  saveRDS(x,tmp,version=2L)
  if(!file.link(tmp,dest)) stop("Checkpoint already published: ",dest)
  print(cbind(cfg[c("stage","cell","replication","iter")],status),row.names=FALSE)
  invisible(x)
}
if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(length(args) %in% c(5L,6L,9L,10L))
  update <- if(length(args) %in% c(6L,10L)) tail(args,1) else "current"
  extras <- if(length(args)>=9L) as.integer(args[6:9]) else c(245L,271L,4L,400L)
  impact_run(args[1],as.integer(args[2]),as.integer(args[3]),as.integer(args[4]),args[5],
             extras[1],extras[2],extras[3],extras[4],update)
}
