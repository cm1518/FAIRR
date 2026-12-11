# From the repository root:
# Rscript --vanilla validation/factor_fair/mc_run.R STAGE DIRECTORY ITER WARMUP THIN WORKERS
# STAGE is pilot (two independent pairs) or report (64). A completed checkpoint
# is one dataset and retains a public-call failure if the estimator failed.
source("validation/factor_fair/mc_design.R")

factor_mc_grid <- function() {
  expand.grid(series=factor_mc_names, shock=factor_mc_shocks, sign=factor_mc_signs,
              horizon=0:12, KEEP.OUT.ATTRS=FALSE, stringsAsFactors=FALSE)
}

factor_mc_irfs <- function(fit, sample) {
  table <- factor_mc_grid()
  units <- fit$irf$unit_response
  dims <- dim(sample$truth$units)
  check <- function(x) {
    stopifnot(identical(as.integer(dim(x)),as.integer(dims)), all(is.finite(x)))
    if (!is.null(dimnames(x))) for (k in 1:3) {
      if (!is.null(dimnames(x)[[k]])) stopifnot(identical(dimnames(x)[[k]],dimnames(sample$truth$units)[[k]]))
    }
  }
  lapply(units[c("mean","low","high")], check)
  table$truth <- as.vector(sample$truth$units)
  table$estimate <- as.vector(units$mean)
  table$low <- as.vector(units$low)
  table$high <- as.vector(units$high)
  # The recursive impact restriction exactly sets this response to zero at both signs.
  table$fixed <- with(table, series=="series01" & shock=="latent2" & horizon==0L)
  stopifnot(all(table$low<=table$high), all(abs(table$estimate[table$fixed])<1e-12))
  table
}

factor_mc_contrasts <- function(fit, sample) {
  x <- factor_mc_targets
  ix <- cbind(match(x$series,factor_mc_names),match(x$shock,factor_mc_shocks),x$horizon+1L)
  marginal <- fit$irf$asymmetry
  x$truth <- sample$truth$delta[ix]
  x$estimate <- marginal$mean[ix]
  x$low <- marginal$low90[ix]
  x$high <- marginal$high90[ix]
  stopifnot(all(is.finite(c(x$estimate,x$low,x$high))),all(x$low<=x$high))
  x
}

factor_mc_paths <- function(fit, sample) {
  rows <- seq.int(sample$truth$H+1L,sample$truth$T)
  stopifnot(identical(as.integer(fit$data$likelihood_rows),rows))
  compute <- function(est,truth,j) {
    value <- est$mean[,j]
    low <- est$low[,j]
    high <- est$high[,j]
    stopifnot(length(value)==length(truth),all(is.finite(c(value,low,high))),all(low<=high))
    data.frame(correlation=cor(value,truth), mse=mean((value-truth)^2),
               coverage=mean(low<=truth & truth<=high))
  }
  est <- fit$innovations
  stopifnot(identical(as.integer(dim(est$mean)),as.integer(dim(sample$innovations))))
  dated <- lapply(est[c("mean","low","high","prob_positive")], function(m) m[rows,,drop=FALSE])
  latent <- lapply(1:2, function(j) {
    truth <- sample$innovations[rows,j]
    score <- compute(dated,truth,j)
    prob <- dated$prob_positive[,j]
    stopifnot(all(is.finite(prob)),all(prob>=0 & prob<=1))
    cbind(data.frame(shock=factor_mc_shocks[j+1],dates=length(rows)),score,
          sign_accuracy=mean((prob>=.5)==(truth>=0)), brier=mean((prob-as.numeric(truth>=0))^2))
  })
  factors <- lapply(1:2, function(j) {
    cbind(data.frame(factor=paste0("factor",j),dates=length(rows)),
          compute(fit$factors,sample$factors[rows,j],j))
  })
  l <- expand.grid(series=factor_mc_names,factor=paste0("factor",1:2),KEEP.OUT.ATTRS=FALSE)
  l$truth <- as.vector(sample$truth$loadings)
  l$estimate <- as.vector(fit$loadings$mean)
  l$low <- as.vector(fit$loadings$low)
  l$high <- as.vector(fit$loadings$high)
  l$fixed <- l$series %in% factor_mc_names[1:2]
  list(shocks=do.call(rbind,latent),factors=do.call(rbind,factors),loadings=l)
}

factor_mc_diagnostics <- function(fit) {
  diagnostics <- fit$diagnostics$summary
  stopifnot(all(c("term","group","rhat","ess_bulk","ess_tail") %in% names(diagnostics)))
  entries <- c(split(diagnostics,diagnostics$group),list(all=diagnostics))
  do.call(rbind, lapply(names(entries),function(g) {
    d <- entries[[g]]
    finite <- is.finite(d$rhat)&is.finite(d$ess_bulk)&is.finite(d$ess_tail)
    bound <- function(x,fn) if (any(is.finite(x))) fn(x[is.finite(x)]) else NA_real_
    data.frame(group=g,terms=nrow(d),nonfinite=sum(!finite),max_rhat=bound(d$rhat,max),
               min_bulk=bound(d$ess_bulk,min),min_tail=bound(d$ess_tail,min),
               rhat_flag=any(!is.finite(d$rhat)|d$rhat>=1.01),
               ess_flag=any(!is.finite(d$ess_bulk)|!is.finite(d$ess_tail)|d$ess_bulk<400|d$ess_tail<400))
  }))
}

factor_mc_target_mixing <- function(fit, sample, contrast) {
  # Rebuild just the five prespecified ordinates from each chain's public draws.
  # Multiplying a loading mean by a kernel mean would lose posterior dependence.
  do.call(rbind,lapply(seq_len(nrow(factor_mc_targets)),function(i) {
    t <- factor_mc_targets[i,]
    p <- match(t$series,factor_mc_names)
    j <- match(t$shock,factor_mc_shocks)
    traces <- lapply(fit$draws,function(d) {
      nd <- dim(d$a)[4L]
      slopes <- vapply(1:2,function(s) {
        kernel <- if (t$horizon==0L && j>1L) {
          matrix(d$impact[,j-1L,s,],2L,nd)
        } else {
          a <- matrix(d$a[,j,s,],2L,nd)
          b <- matrix(d$b[,j,s,],2L,nd)
          c <- matrix(d$c[,j,s,],2L,nd)
          a * exp(-.5*((t$horizon-b)/c)^2)
        }
        colSums(matrix(d$loadings[p,,],2L,nd) * kernel)
      },numeric(nd))
      cbind(positive=slopes[,1],negative=-slopes[,2],contrast=slopes[,1]-slopes[,2])
    })
    do.call(rbind,lapply(c("positive","negative","contrast"),function(kind) {
      trace <- do.call(cbind,lapply(traces,function(x) x[,kind]))
      ref <- if (kind=="contrast") contrast$estimate[i] else
        fit$irf$unit_response$mean[p,j,match(kind,factor_mc_signs),t$horizon+1L]
      stopifnot(abs(mean(trace)-ref)<1e-9)
      cbind(t,kind,rhat=posterior::rhat(trace),ess_bulk=posterior::ess_bulk(trace),
            ess_tail=posterior::ess_tail(trace))
    }))
  }))
}

factor_mc_fit <- function(sample, config) {
  FAIRR::factorfair(Y=sample$Y,Z=sample$Z,r=2L,anchors=1:2,H=12L,K=1L,asym=TRUE,
                    chains=config$chains,iter=config$iter,warmup=config$warmup,thin=config$thin,
                    seed=sample$fit_seed,cores=1L,keep_draws=TRUE,impact="legacy")
}

factor_mc_run <- function(design, id, config, dir) {
  sample <- factor_mc_data(design,id,pilot=config$stage=="pilot")
  start <- proc.time()[["elapsed"]]
  warnings <- character()
  fit <- tryCatch(withCallingHandlers(factor_mc_fit(sample,config), warning=function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error=identity)
  elapsed <- proc.time()[["elapsed"]]-start
  failed <- inherits(fit,"error")
  status <- data.frame(design,replication=id,data_seed=sample$data_seed,fit_seed=sample$fit_seed,elapsed,
                       returned=!failed,error=if(failed) conditionMessage(fit) else "",
                       warning=paste(unique(warnings),collapse=" | "))
  out <- list(status=status)
  if (!failed) {
    contrast <- factor_mc_contrasts(fit,sample)
    data <- c(list(irfs=factor_mc_irfs(fit,sample),contrasts=contrast,
                   target_mixing=factor_mc_target_mixing(fit,sample,contrast),
                   diagnostics=factor_mc_diagnostics(fit)),factor_mc_paths(fit,sample))
    weave <- fit$diagnostics$interweaving
    if (length(weave)) {
      data$interweaving <- do.call(rbind,lapply(seq_along(weave),function(chain) {
        counts <- as.data.frame(weave[[chain]])
        stopifnot(all(counts$attempted==config$iter-config$warmup),
                  all(counts$attempted==counts$accepted+counts$rejected+counts$nonfinite))
        cbind(chain,move=rownames(counts),counts)
      }))
    }
    key <- status[c("design","replication","data_seed","fit_seed")]
    out <- c(out,lapply(data,function(x) cbind(key[rep(1L,nrow(x)),,drop=FALSE],x)))
    if (id==1L && design=="asymmetric") {
      fit$draws <- NULL
      saveRDS(list(sample=sample,fit=fit,config=config), file.path(dir,"worked_example.rds"))
    }
  }
  final <- file.path(dir,"checkpoints",sprintf("%s-%03d.rds",design,id))
  tmp <- tempfile(tmpdir=dirname(final))
  saveRDS(out,tmp)
  stopifnot(file.rename(tmp,final))
  message(sprintf("%s %03d returned=%s elapsed=%.1fs",design,id,!failed,elapsed))
  TRUE
}

factor_mc_main <- function(args) {
  if (length(args)!=6L) stop("Expected STAGE DIRECTORY ITER WARMUP THIN WORKERS.")
  stage <- match.arg(args[1],c("pilot","report"))
  dir <- args[2]
  controls <- as.integer(args[3:6])
  stopifnot(all(controls>0),controls[2]<controls[1],(controls[1]-controls[2])%%controls[3]==0L)
  workers <- controls[4]
  n <- if(stage=="pilot") 2L else 64L
  loadNamespace("FAIRR")
  if (!"factorfair" %in% getNamespaceExports("FAIRR")) stop("Install the package with factorfair first.")
  dir.create(file.path(dir,"checkpoints"),recursive=TRUE,showWarnings=FALSE)
  config <- data.frame(stage,T=200L,P=12L,r=2L,H=12L,K=1L,asym=TRUE,replications=n,chains=4L,
                       iter=controls[1],warmup=controls[2],thin=controls[3],
                       package=as.character(packageVersion("FAIRR")),R=R.version.string)
  write_checked <- function(x,name) {
    path <- file.path(dir,name)
    if (file.exists(path)) {
      stopifnot(identical(read.csv(path,colClasses="character"),data.frame(lapply(x,as.character))))
    } else write.csv(x,path,row.names=FALSE)
  }
  write_checked(config,"configuration.csv")
  code <- c("validation/factor_fair/mc_design.R","validation/factor_fair/mc_run.R",
            list.files("R","factor",full.names=TRUE,ignore.case=TRUE),
            list.files("src","factor.*[.](cpp|cc|h|hpp)$",full.names=TRUE,ignore.case=TRUE))
  md <- tools::md5sum(code)
  # The binary fingerprint also prevents resuming a directory against a differently built native sampler.
  write_checked(data.frame(file=c(names(md),"installed FAIRR native library"),
       md5=c(unname(md),unname(tools::md5sum(getLoadedDLLs()[["FAIRR"]][["path"]])))),"source_id.csv")
  pending <- expand.grid(design=factor_mc_designs,replication=seq_len(n),stringsAsFactors=FALSE)
  names <- file.path(dir,"checkpoints",sprintf("%s-%03d.rds",pending$design,pending$replication))
  pending <- pending[!file.exists(names),,drop=FALSE]
  if (nrow(pending)) {
    done <- parallel::mclapply(seq_len(nrow(pending)),function(i)
       factor_mc_run(pending$design[i],pending$replication[i],config,dir),
       mc.cores=min(workers,nrow(pending)),mc.preschedule=FALSE,mc.set.seed=FALSE)
    if (!all(vapply(done,isTRUE,logical(1)))) stop("A harness worker failed; see the log and resume its missing checkpoint.")
  }
}

if (sys.nframe()==0L) factor_mc_main(commandArgs(TRUE))
