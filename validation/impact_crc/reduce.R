# Rscript reduce.R CAMPAIGN_ROOT PRODUCTION_JOB_ID DESTINATION
source("validation/impact_crc/design.R")

impact_aggregate <- function(x,by,fun) {
  if(!nrow(x)) return(data.frame())
  groups <- split(x,interaction(x[by],drop=TRUE,lex.order=TRUE))
  rows <- lapply(groups,function(z) cbind(z[1L,by,drop=FALSE],fun(z)))
  out <- do.call(rbind,rows); rownames(out) <- NULL; out
}
impact_mcse <- function(x) if(length(x)>1L) stats::sd(x)/sqrt(length(x)) else NA_real_
impact_rates <- function(z) {
  e <- z$estimate-z$truth
  cov <- z$low<=z$truth & z$truth<=z$high
  detection <- z$low>0 | z$high<0
  rmse <- sqrt(mean(e^2))
  pass <- !z$constant & is.finite(z$rhat) & z$rhat<1.01 & is.finite(z$bulk) & z$bulk>=400 & is.finite(z$tail) & z$tail>=400
  data.frame(n=nrow(z),truth_value=z$truth[1],mean=mean(z$estimate),bias=mean(e),bias_mcse=impact_mcse(e),
    rmse,rmse_mcse=if(nrow(z)<2L) NA_real_ else if(rmse==0) 0 else impact_mcse(e^2)/(2*rmse),
    coverage=mean(cov),coverage_mcse=impact_mcse(cov),excluded_zero=mean(detection),
    detection_mcse=impact_mcse(detection),estimated=sum(!z$constant),pass=sum(pass))
}
impact_paths_summary <- function(z) {
  mn <- function(x) if(all(is.na(x))) NA_real_ else mean(x,na.rm=TRUE)
  data.frame(n=nrow(z),correlation=mn(z$correlation),brier=mn(z$brier),brier_mcse=impact_mcse(z$brier),
             accuracy=mn(z$accuracy),coverage=mn(z$coverage),rmse=sqrt(mn(z$mse)))
}
impact_pairs <- function(x) {
  results <- list()
  for(pair in list(c("recursive","legacy"),c("dense","recursive"),c("dense","legacy"))) {
    by <- c("truth_design","input","replication","role","kind")
    a <- subset(x,estimator==pair[1]); b <- subset(x,estimator==pair[2])
    z <- merge(a[c(by,"truth","estimate")],b[c(by,"truth","estimate")],by=by)
    if(!nrow(z)) next
    stopifnot(all(z$truth.x==z$truth.y))
    z$diff <- (z$estimate.x-z$truth.x)^2-(z$estimate.y-z$truth.y)^2
    agg <- impact_aggregate(z,setdiff(by,"replication"),function(q)
      data.frame(n=nrow(q),mse_difference=mean(q$diff),paired_mcse=impact_mcse(q$diff)))
    results[[length(results)+1L]] <- cbind(first=pair[1],second=pair[2],agg)
  }
  if(length(results)) return(do.call(rbind,results))
  data.frame(first=character(),second=character(),truth_design=character(),
             input=character(),role=character(),kind=character(),n=integer(),
             mse_difference=numeric(),paired_mcse=numeric())
}
impact_resources <- function(root,job) {
  path <- file.path(root,"runs/report/resources")
  fs <- list.files(path,pattern=paste0("^",job,"[.][0-9]+[.][0-9]+[.]tsv$"),full.names=TRUE)
  rows <- lapply(fs,function(f) {
    x <- read.delim(f)
    stem <- sub("[.]tsv$","",f)
    tx <- if(file.exists(paste0(stem,".time"))) readLines(paste0(stem,".time")) else character()
    rss <- grep("Maximum resident set size",tx,value=TRUE)
    m <- if(file.exists(paste0(stem,".memory"))) read.delim(paste0(stem,".memory")) else NULL
    x$single_rss_mib <- if(length(rss)==1L) as.numeric(sub(".*: *","",rss))/1024 else NA_real_
    x$tree_pss_mib <- if(!is.null(m) && nrow(m) && any(is.finite(m$pss_kib))) max(m$pss_kib,na.rm=TRUE)/1024 else NA_real_
    x
  })
  if(length(rows)) return(do.call(rbind,rows))
  data.frame(stage=character(),job=integer(),task=integer(),cell=integer(),
             replication=integer(),iter=integer(),begin=numeric(),end=numeric(),
             exit=integer(),host=character(),single_rss_mib=numeric(),tree_pss_mib=numeric())
}
impact_reduce <- function(root,job,out) {
  plan <- read.delim(file.path(root,"plans/production.tsv"))
  b <- read.csv(file.path(root,"plans/budget.csv"))
  selected <- read.csv(file.path(root,"plans/selected.csv"))
  src <- readRDS(file.path(root,"plans/source.rds"))
  stopifnot(nrow(plan)==b$tasks,b$tasks==12*b$replications,identical(plan$task,seq_len(nrow(plan))),
    !anyDuplicated(plan[c("cell","replication")]),identical(sort(unique(plan$cell)),1:12),
    all(table(plan$replication)==12),all(plan$iter==selected$iter[match(plan$cell,selected$cell)]))
  status <- merge(plan,impact_cells,by="cell",sort=FALSE)
  status <- status[order(status$task),]
  status$state <- "missing"; status$fit_seconds <- status$cpu_seconds <- NA_real_
  status$data_seed <- status$fit_seed <- NA_integer_
  status$passed <- NA
  joint <- identical(b$parameter_update,"joint")
  if(joint) {
    stopifnot(identical(b$shock_update,"current"))
    status$parameter_update <- "joint"
    status$shock_update <- "current"
    status$block_attempts <- status$block_accepts <- NA_real_
  }
  resources <- impact_resources(root,job)
  if(nrow(resources)) {
    stopifnot(!anyDuplicated(resources$task),all(resources$task %in% plan$task),
      all(resources$job==as.numeric(job)),all(resources$stage=="report"),
      all(resources$end>=resources$begin),all(resources$cell==plan$cell[resources$task]),
      all(resources$replication==plan$replication[resources$task]),
      all(resources$iter==plan$iter[resources$task]))
    status$state[resources$task[resources$exit!=0]] <- "failed"
  }
  raw <- list(targets=list(),panel=list(),paths=list())
  files <- list.files(file.path(root,"runs/report/checkpoints"),pattern="[.]rds$",full.names=TRUE)
  for(f in files) {
    x <- readRDS(f); cfg <- x$config; s <- x$status
    t <- as.integer(s$task_id)
    stopifnot(length(t)==1L,!is.na(t),t %in% plan$task,s$job_id==job,
      cfg$stage=="report",identical(src,x$source),status$state[t]=="missing",
      all(unlist(cfg[names(impact_dim)])==impact_dim),cfg$cores==4L,cfg$warmup==cfg$iter/2L,
      cfg$thin*cfg$retained==cfg$warmup,cfg$iter==plan$iter[t],cfg$cell==plan$cell[t],
      cfg$replication==plan$replication[t],cfg$truth==status$truth[t],cfg$input==status$input[t],
      cfg$estimator==status$estimator[t],s$elapsed>0,
      s$data_seed==51200000L+400L+cfg$replication,s$fit_seed==impact_chain_seed("report",cfg$replication,cfg$cell),
      identical(basename(f),sprintf("cell-%02d-rep-%03d.rds",cfg$cell,cfg$replication)),
      identical(s$passed,impact_quality(x$targets,cfg$estimator)))
    if(joint) {
      stopifnot(identical(cfg$parameter_update,"joint"),identical(cfg$shock_update,"current"),
                length(x$parameter_blocks)==4L)
      for(block in x$parameter_blocks)
        stopifnot(identical(dim(block$attempted),c(2L,3L)),all(block$attempted==cfg$iter-cfg$warmup),
                  all(block$accepted<=block$attempted),all(block$nonfinite==0))
      count <- function(field) sum(vapply(x$parameter_blocks,function(z) sum(z[[field]]),numeric(1)))
      status$block_attempts[t] <- count("attempted")
      status$block_accepts[t] <- count("accepted")
    } else stopifnot(is.null(cfg$parameter_update))
    for(i in seq_len(nrow(x$targets))) {
      z <- x$targets[i,]; tr <- x$traces[[z$role]]
      stopifnot(identical(dim(tr),c(cfg$retained,3L,4L)))
      d <- matrix(tr[,z$kind,],ncol=4L)
      prob <- if(z$kind=="contrast") c(.05,.95) else c(.025,.975)
      stopifnot(max(abs(c(mean(d),quantile(d,prob))-c(z$estimate,z$low,z$high)))<1e-8,
                identical(z$constant,all(d==d[1])))
      if(!z$constant) {
        measured <- c(posterior::rhat(d),posterior::ess_bulk(d),posterior::ess_tail(d))
        stopifnot(isTRUE(all.equal(measured,as.numeric(z[c("rhat","bulk","tail")]),tolerance=1e-8)))
      }
    }
    status$state[t] <- "returned"; status$passed[t] <- s$passed
    status$fit_seconds[t] <- s$elapsed; status$cpu_seconds[t] <- s$cpu
    status$data_seed[t] <- s$data_seed; status$fit_seed[t] <- s$fit_seed
    key <- data.frame(task=t,cell=cfg$cell,truth_design=cfg$truth,input=cfg$input,
                      estimator=cfg$estimator,replication=cfg$replication)
    for(field in names(raw)) raw[[field]][[length(raw[[field]])+1L]] <- cbind(key,x[[field]])
  }
  stopifnot(sum(status$state=="returned")==length(files))
  if(nrow(resources)) stopifnot(identical(sort(resources$task[resources$exit==0]),sort(status$task[status$state=="returned"])))
  ids <- na.omit(status$fit_seed)
  stopifnot(!anyDuplicated(as.vector(outer(ids,0:3,"+"))))
  if(dir.exists(out)) stop("Results destination already exists")
  dir.create(out,recursive=TRUE)
  write <- function(x,file) write.csv(x,file.path(out,file),row.names=FALSE)
  write(status,"status.csv"); write(resources,"resource_attempts.csv")
  for(f in c("budget.csv","pilots.csv","selected.csv","production.tsv","source.rds"))
    stopifnot(file.copy(file.path(root,"plans",f),out))
  jobs <- file.path(root,"plans/jobs.tsv")
  if(file.exists(jobs)) stopifnot(file.copy(jobs,out))
  by <- c("cell","truth_design","input","estimator")
  if(length(files)) {
    for(field in names(raw)) {
      raw[[field]] <- do.call(rbind,raw[[field]])
      con <- gzfile(file.path(out,paste0(field,"_datasets.csv.gz")),"wt")
      tryCatch(write.csv(raw[[field]],con,row.names=FALSE),finally=close(con))
    }
    write(impact_aggregate(raw$targets,c(by,"role","kind"),impact_rates),"recovery.csv")
    write(impact_aggregate(raw$paths,c(by,"path"),impact_paths_summary),"paths.csv")
    write(impact_pairs(raw$targets),"paired.csv")
    curve <- impact_aggregate(raw$panel,c(by,"shock","kind","horizon"),function(z) {
      data.frame(n=nrow(z),series=z$ordinates[1],bias=mean(z$bias),rmse=sqrt(mean(z$mse)),
                 coverage=mean(z$coverage),coverage_mcse=impact_mcse(z$coverage))
    })
    write(curve,"panel.csv")
  }
  details <- status
  details$single_rss_mib <- details$tree_pss_mib <- NA_real_
  if(nrow(resources)) {
    details$single_rss_mib[resources$task] <- resources$single_rss_mib
    details$tree_pss_mib[resources$task] <- resources$tree_pss_mib
  }
  nums <- function(x,fun) if(any(is.finite(x))) fun(x[is.finite(x)]) else NA_real_
  write(impact_aggregate(details,c("cell","truth","input","estimator"),function(z) {
    data.frame(planned=nrow(z),returned=sum(z$state=="returned"),failed=sum(z$state=="failed"),
      missing=sum(z$state=="missing"),passed=sum(z$passed,na.rm=TRUE),
      median_elapsed_seconds=nums(z$fit_seconds,median),cpu_hours=nums(z$cpu_seconds,sum)/3600,
      max_process_rss_mib=nums(z$single_rss_mib,max),max_sampled_tree_pss_mib=nums(z$tree_pss_mib,max))
  }),"resources.csv")
  invisible(status)
}
if(sys.nframe()==0L) {
  args <- commandArgs(TRUE); stopifnot(length(args)==3L)
  impact_reduce(args[1],args[2],args[3])
}
