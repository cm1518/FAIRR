# Rscript --vanilla validation/large_panel_crc/summarize.R PLAN.tsv RUN_DIRECTORY OUT_DIRECTORY [report|pilot]
# For a combined pilot plan pass the parent containing pilot_<iter> directories.
source("validation/large_panel_crc/design.R")

large_bind <- function(x) {
  x <- Filter(function(z) !is.null(z) && NROW(z)>0L,x)
  if(length(x)) do.call(rbind,x) else NULL
}
large_groups <- function(tab,keys,fn) {
  if(is.null(tab) || !nrow(tab)) return(NULL)
  ix <- split(seq_len(nrow(tab)),interaction(tab[keys],drop=TRUE,lex.order=TRUE))
  large_bind(lapply(ix,function(i) {
    result <- fn(tab[i,,drop=FALSE])
    cbind(tab[rep(i[1L],nrow(result)),keys,drop=FALSE],result)
  }))
}
large_se <- function(x) {
  if(length(x)>1L && all(is.finite(x))) sd(x)/sqrt(length(x)) else NA_real_
}
large_rmse <- function(mse) {
  r <- sqrt(mean(mse))
  data.frame(rmse=r,rmse_mcse=if(r>0) large_se(mse)/(2*r) else 0)
}
large_pass <- function(rhat,bulk,tail) {
  is.finite(rhat) & is.finite(bulk) & is.finite(tail) & rhat<1.01 & bulk>=400 & tail>=400
}

large_benchmark <- function(d) {
  t <- (d$H+1L):d$T
  # Two independent readings with loading 1/2 and error variance 3/4.
  # Conditional shock precision is 1 + 2*(.5^2/.75) = 5/3.
  mu <- .4*rowSums(d$m[t,,drop=FALSE])
  p <- pnorm(mu/sqrt(.6))
  s <- d$target[t]
  data.frame(path="two_readings_known_calibration",dates=length(s),correlation=cor(mu,s),
    mse=mean((mu-s)^2),coverage=mean(abs(s-mu)<=qnorm(.975)*sqrt(.6)),
    brier=mean((p-(s>0))^2),accuracy=mean((p>=.5)==(s>0)))
}

large_check_record <- function(x,p,stage) {
  s <- x$status
  cfg <- x$config
  stopifnot(identical(s$stage,stage),s$returned,s$truth==p$truth,s$method==p$method,
    s$rep==p$replication,all(as.numeric(cfg[1,c("iter","warmup","thin","cores")])==
                              as.numeric(p[1,c("iter","warmup","thin","cores")])),
    cfg$r==2L,cfg$chains==4L,cfg$H==8L,
    length(x$source)>0L,all(nchar(x$source)==32L),cfg$retained*cfg$thin==cfg$iter-cfg$warmup)
  d <- large_data(s$truth,s$rep,stage,cfg$p,cfg$T)
  if(stage=="report") stopifnot(cfg$p==large_p,cfg$T==large_T)
  stopifnot(s$data_seed==d$data_seed,s$fit_seed==large_fit_seed(d,s$method))
  z <- x$selected
  idx <- cbind(match(z$series,colnames(d$Y)),match(z$shock,c("target","latent1","latent2")))
  hi <- z$horizon+1L
  positive <- d$slopes[cbind(idx,1L,hi)]
  negative <- -d$slopes[cbind(idx,2L,hi)]
  true <- ifelse(z$kind=="positive",positive,ifelse(z$kind=="negative",negative,positive+negative))
  stopifnot(max(abs(z$truth-true))<1e-12,all(x$panel_irf$ordinates==cfg$p-2L),
            all(x$paths$dates==cfg$T-cfg$H))
  pri <- subset(x$targets,role=="primary" & kind=="contrast")
  tr <- x$primary_draws
  diag <- c(posterior::rhat(tr),posterior::ess_bulk(tr),posterior::ess_tail(tr))
  stopifnot(nrow(pri)==1L,identical(dim(tr),c(cfg$retained,4L)),
    isTRUE(all.equal(diag,as.numeric(pri[c("rhat","ess_bulk","ess_tail")]),tolerance=1e-9)),
    max(abs(c(mean(tr),quantile(tr,c(.05,.95)))-c(pri$estimate,pri$low,pri$high)))<1e-9)
  if(s$method!="oracle") x$paths <- rbind(x$paths,large_benchmark(d))
  x
}

large_resources <- function(dirs) {
  files <- unique(unlist(lapply(dirs,function(path) {
    list.files(file.path(path,"resources"),pattern="[.]tsv$",full.names=TRUE)
  })))
  large_bind(lapply(files,function(f) {
    x <- read.delim(f,stringsAsFactors=FALSE)
    tf <- sub("[.]tsv$",".time",f)
    mem <- if(file.exists(tf)) grep("Maximum resident set size",readLines(tf,warn=FALSE),value=TRUE)
    x$maxrss_kib <- if(length(mem)) as.numeric(sub(".*: *","",mem[1L])) else NA_real_
    x
  }))
}

large_summary <- function(plan_file,run,out,stage="report") {
  stage <- match.arg(stage,large_stage)
  p <- read.delim(plan_file,stringsAsFactors=FALSE)
  req <- c("task_id","truth","method","replication","iter","warmup","thin","cores")
  stopifnot(nrow(p)>0L,all(req %in% names(p)),!anyDuplicated(p$task_id),
            all(p$truth %in% large_truths),all(p$method %in% large_methods),
            !anyDuplicated(p[c("truth","method","replication","iter","warmup","thin","cores")]))
  if(stage=="report") stopifnot(!anyDuplicated(p[c("truth","method","replication")]))
  p$design <- p$truth
  p$budget <- if(stage=="pilot") as.character(p$iter) else "report"
  dirs <- if(stage=="pilot" && !dir.exists(file.path(run,"checkpoints"))) file.path(run,paste0("pilot_",p$iter)) else rep(run,nrow(p))
  basename <- sprintf("%s-%s-%03d",p$truth,p$method,p$replication)
  path <- file.path(dirs,"checkpoints",paste0(basename,".rds"))
  actual <- unlist(lapply(unique(dirs),function(d) list.files(file.path(d,"checkpoints"),pattern="[.]rds$",full.names=TRUE)))
  if(length(setdiff(actual,path))) stop("Returned checkpoint outside the supplied manifest: ",setdiff(actual,path)[1L])
  events <- large_resources(unique(dirs))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  put <- function(tab,name,zip=FALSE) {
    if(is.null(tab)) return()
    if(zip) {
      con <- gzfile(file.path(out,paste0(name,".csv.gz")),"wt")
      on.exit(close(con))
    } else con <- file.path(out,paste0(name,".csv"))
    write.csv(tab,con,row.names=FALSE)
  }
  if(!is.null(events)) {
    stopifnot(all(events$stage==stage))
    resource_keys <- c("task_id","truth","method","replication","iter","warmup","thin","cores")
    keys_string <- function(x) do.call(paste,c(x[resource_keys],sep="/"))
    stopifnot(all(keys_string(events) %in% keys_string(p)))
    put(events,"scheduler_attempts")
  }
  group <- c("budget","design","method")
  keys <- c("task_id",group,"replication")
  status <- p
  status$result <- "missing"
  status$warning <- status$error <- ""
  status$scheduler_attempts <- status$fit_failure_attempts <- 0L
  for(k in c("elapsed","fit_seconds","score_seconds","cpu_seconds","data_seed","fit_seed","scheduler_elapsed","maxrss_kib"))
    status[[k]] <- NA_real_
  records <- vector("list",nrow(p))
  failures <- list()
  for(i in seq_len(nrow(p))) {
    if(!is.null(events)) {
      ev <- events[events$truth==p$truth[i] & events$method==p$method[i] &
        events$replication==p$replication[i] & events$iter==p$iter[i],]
      if(nrow(ev)) {
        status$scheduler_attempts[i] <- nrow(ev)
        ev <- ev[order(ev$end_epoch,decreasing=TRUE)[1L],]
        status$result[i] <- if(ev$status=="returned") "missing_checkpoint" else ev$status
        status$scheduler_elapsed[i] <- ev$elapsed
        status$maxrss_kib[i] <- ev$maxrss_kib
      }
    }
    bad <- list.files(file.path(dirs[i],"failed"),pattern=paste0("^",basename[i],"-.*[.]rds$"),full.names=TRUE)
    if(length(bad)) {
      failures[[i]] <- large_bind(lapply(bad,function(file) readRDS(file)$status))
      status$fit_failure_attempts[i] <- length(bad)
      status$error[i] <- paste(unique(failures[[i]]$error),collapse=" | ")
      if(status$result[i] %in% c("missing","missing_checkpoint")) status$result[i] <- "fit_error"
    }
    if(!file.exists(path[i])) next
    x <- large_check_record(readRDS(path[i]),p[i,],stage)
    status$result[i] <- "returned"
    status$error[i] <- ""
    fields <- c("warning","elapsed","fit_seconds","score_seconds","cpu_seconds","data_seed","fit_seed")
    status[i,fields] <- x$status[1L,fields]
    records[[i]] <- x
  }
  put(status,"status")
  put(large_bind(failures),"failed_attempts")
  attempts <- large_groups(status,group,function(x) data.frame(planned=nrow(x),returned=sum(x$result=="returned"),
    failed=sum(x$result %in% c("fit_error","timeout","error","invalid_slots")),missing=sum(x$result=="missing"),
    other_unreturned=sum(!x$result %in% c("returned","fit_error","timeout","error","invalid_slots","missing")),
    tasks_with_scheduler_record=sum(x$scheduler_attempts>0L),scheduler_attempts=sum(x$scheduler_attempts),
    prior_or_terminal_fit_errors=sum(x$fit_failure_attempts),
    warned=sum(nzchar(x$warning)),median_elapsed=median(x$elapsed,na.rm=TRUE)))
  put(attempts,"attempts")
  put(large_groups(status,c(group,"result"),function(x) data.frame(fits=nrow(x))),"outcomes")
  stack <- function(name) large_bind(lapply(seq_along(records),function(i) {
    z <- records[[i]][[name]]
    if(!is.null(z) && nrow(z)) cbind(p[rep(i,nrow(z)),keys,drop=FALSE],z)
  }))
  if(!any(status$result=="returned")) return(invisible(attempts))
  if(stage=="report") {
    present <- which(status$result=="returned")
    ref <- records[[present[1L]]]$source
    stopifnot(all(vapply(present,function(i) identical(records[[i]]$source,ref),logical(1L))))
  }
  fingerprint <- large_bind(lapply(which(status$result=="returned"),function(i) {
    src <- records[[i]]$source
    cbind(p[rep(i,length(src)),keys,drop=FALSE],file=names(src),md5=unname(src))
  }))
  put(fingerprint,"source_id")
  package_info <- large_bind(lapply(which(status$result=="returned"),function(i) {
    x <- records[[i]]
    cbind(p[i,keys,drop=FALSE],x$config,x$status[c("R","package","host","job_id")])
  }))
  put(package_info,"configuration")
  targets <- stack("targets")
  panel <- stack("panel_irf")
  paths <- stack("paths")
  param <- stack("parameters")
  measure <- stack("measurement")
  mixing <- stack("diagnostics")
  for(n in c("targets","panel","paths","param","measure","mixing")) put(get(n),paste0(n,"_replications"),TRUE)
  put(stack("selected"),"selected_replications",TRUE)
  denom <- attempts[c(group,"planned")]
  with_n <- function(x) if(!is.null(x)) merge(x,denom,by=group)
  by_target <- large_groups(targets,c(group,"role","series","shock","horizon","kind"),function(x) {
    e <- x$estimate-x$truth
    pass <- with(x,large_pass(rhat,ess_bulk,ess_tail))
    covered <- x$low<=x$truth & x$truth<=x$high
    detect <- x$low>0 | x$high<0
    ci <- binom.test(sum(detect),length(detect))$conf.int
    cbind(data.frame(returned=nrow(x),truth=x$truth[1L],mean_estimate=mean(x$estimate),
       bias=mean(e),bias_mcse=large_se(e),coverage=mean(covered),coverage_mcse=large_se(covered),
       width=mean(x$high-x$low),detected=sum(detect),positive_detections=sum(x$low>0),
       negative_detections=sum(x$high<0),detection=mean(detect),detection_mcse=large_se(detect),
       detection_low=ci[1L],detection_high=ci[2L],qualified=sum(pass),
       coverage_qualified=if(any(pass)) mean(covered[pass]) else NA_real_,
       rmse_qualified=if(any(pass)) sqrt(mean(e[pass]^2)) else NA_real_,
       median_rhat=median(x$rhat,na.rm=TRUE),median_bulk=median(x$ess_bulk,na.rm=TRUE),
       median_tail=median(x$ess_tail,na.rm=TRUE)),large_rmse(e^2))
  })
  put(with_n(by_target),"target_recovery")
  aggregate_metrics <- function(x) cbind(data.frame(returned=nrow(x),ordinates=x$ordinates[1L],
    bias=mean(x$bias),bias_mcse=large_se(x$bias),coverage=mean(x$coverage),
    coverage_mcse=large_se(x$coverage),width=mean(x$width)),large_rmse(x$mse))
  put(with_n(large_groups(panel,c(group,"shock","kind","horizon"),aggregate_metrics)),"panel_horizons")
  curves <- large_groups(panel,c(keys,"shock","kind"),function(x) {
    data.frame(ordinates=sum(x$ordinates),bias=mean(x$bias),mse=mean(x$mse),coverage=mean(x$coverage),width=mean(x$width))
  })
  put(with_n(large_groups(curves,c(group,"shock","kind"),aggregate_metrics)),"panel_curves")
  put(with_n(large_groups(param,c(group,"parameter"),aggregate_metrics)),"parameter_recovery")
  put(with_n(large_groups(paths,c(group,"path"),function(x) {
    cbind(data.frame(returned=nrow(x),dates=x$dates[1L],correlation=mean(x$correlation),
        correlation_mcse=large_se(x$correlation),brier=mean(x$brier),brier_mcse=large_se(x$brier),
        accuracy=mean(x$accuracy),accuracy_mcse=large_se(x$accuracy),coverage=mean(x$coverage),
        coverage_mcse=large_se(x$coverage)),large_rmse(x$mse))
  })),"path_recovery")
  put(with_n(large_groups(measure,c(group,"proxy","parameter"),function(x) {
    e <- x$mean-x$truth
    cv <- x$low<=x$truth & x$truth<=x$high
    cbind(data.frame(returned=nrow(x),truth=x$truth[1L],mean_estimate=mean(x$mean),bias=mean(e),
        bias_mcse=large_se(e),coverage=mean(cv),coverage_mcse=large_se(cv)),large_rmse(e^2))
  })),"measurement")
  put(with_n(large_groups(mixing,c(group,"group"),function(x) data.frame(returned=nrow(x),terms=x$terms[1L],
      fits_all_passed=sum(x$passed==x$terms),mean_share_passed=mean(x$passed/x$terms),
      nonfinite_terms=sum(x$nonfinite),median_rhat=median(x$median_rhat,na.rm=TRUE),
      median_bulk=median(x$median_bulk,na.rm=TRUE)))),"diagnostics")
  large_paired(targets,paths,p,put)
  invisible(attempts)
}

large_paired <- function(targets,paths,plan,put) {
  contrast <- targets[targets$role=="primary" & targets$kind=="contrast",]
  contrast$mse <- (contrast$estimate-contrast$truth)^2
  contrast$detection <- as.integer(contrast$low>0 | contrast$high<0)
  mk <- function(tab,left,right,by,metrics,label) {
    z <- merge(tab[left,c(by,"replication",metrics)],tab[right,c(by,"replication",metrics)],
               by=c(by,"replication"),suffixes=c("_a","_b"))
    if(!nrow(z)) return(NULL)
    large_groups(z,by,function(x) large_bind(lapply(metrics,function(k){
      diff <- x[[paste0(k,"_a")]]-x[[paste0(k,"_b")]]
      data.frame(comparison=label,metric=k,pairs=length(diff),difference=mean(diff),paired_mcse=large_se(diff))
    })))
  }
  a <- mk(contrast,contrast$method=="two_weak_estimated",contrast$method=="oracle",
          c("budget","design"),c("mse","detection"),"joint minus oracle")
  b <- mk(contrast,contrast$design=="asymmetric",contrast$design=="symmetric",
          c("budget","method"),"detection","asymmetric minus symmetric")
  z <- paths[paths$method=="two_weak_estimated",]
  c <- mk(z,z$path=="target",z$path=="two_readings_known_calibration",
          c("budget","design"),c("mse","brier","accuracy","correlation"),"joint minus two readings only")
  if(!is.null(c)) c$method <- "two_weak_estimated"
  bind_common <- function(x) {
    if(is.null(x)) return(NULL)
    for(k in c("design","method")) if(!k %in% names(x)) x[[k]] <- "both"
    x[c("budget","design","method","comparison","metric","pairs","difference","paired_mcse")]
  }
  paired <- large_bind(lapply(list(a,b,c),bind_common))
  if(!is.null(paired)) {
    paired$planned_pairs <- vapply(seq_len(nrow(paired)),function(i) {
      row <- paired[i,]
      p <- plan[plan$budget==row$budget,]
      if(row$comparison=="asymmetric minus symmetric") {
        p <- p[p$method==row$method,]
        return(length(intersect(p$replication[p$design=="asymmetric"],p$replication[p$design=="symmetric"])))
      }
      p <- p[p$design==row$design,]
      if(row$comparison=="joint minus oracle")
        return(length(intersect(p$replication[p$method=="oracle"],p$replication[p$method=="two_weak_estimated"])))
      length(unique(p$replication[p$method=="two_weak_estimated"]))
    },integer(1L))
    put(paired,"paired")
  }
}

if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  stopifnot(length(args) %in% 3:4)
  large_summary(args[1L],args[2L],args[3L],if(length(args)==4L) args[4L] else "report")
}
