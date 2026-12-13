# Rscript --vanilla validation/square_crc/reduce.R PRODUCTION DESTINATION
# Safe for an interim snapshot. Only atomic publications from this array enter.
source("validation/square_crc/plan.R")

square_group <- function(x,by,fn) {
  if(!nrow(x)) return(data.frame())
  groups <- split(x,interaction(x[by],drop=TRUE,lex.order=TRUE))
  out <- do.call(rbind,lapply(groups,function(z) {
    values <- fn(z)
    data.frame(z[rep.int(1L,nrow(values)),by,drop=FALSE],values,row.names=NULL)
  }))
  rownames(out) <- NULL
  out
}
square_mcse <- function(x) if(length(x)>1L) sd(x)/sqrt(length(x)) else NA_real_
square_valid <- function(x,fn=mean) if(any(is.finite(x))) fn(x[is.finite(x)]) else NA_real_
square_recovery <- function(z) {
  e <- z$estimate-z$truth
  covered <- z$low<=z$truth & z$truth<=z$high
  rmse <- sqrt(mean(e^2))
  data.frame(n=nrow(z),truth=z$truth[1],mean=mean(z$estimate),bias=mean(e),
    bias_mcse=square_mcse(e),rmse,rmse_mcse=if(rmse>0) square_mcse(e^2)/(2*rmse) else NA_real_,
    coverage=mean(covered),coverage_mcse=square_mcse(covered),
    estimated=sum(!z$fixed),passed=sum(z$passed,na.rm=TRUE),severe=sum(z$severe,na.rm=TRUE),
    median_rhat=square_valid(z$rhat,median),median_bulk=square_valid(z$bulk,median),
    median_tail=square_valid(z$tail,median),median_bulk_sec=square_valid(z$bulk_sec[z$passed],median),
    median_tail_sec=square_valid(z$tail_sec[z$passed],median))
}

# Each reported effect is measured on the same four returned fits. Arm order
# is baseline, column, transport, both. The interaction is a difference of
# differences, or the corresponding log-ratio for throughput and runtime.
square_pairs <- function(targets) {
  z <- subset(targets,kind=="contrast" & !fixed)
  if(!nrow(z)) return(data.frame())
  by <- c("cell","truth_design","estimator","input","role")
  comps <- rbind(column=c(-1,1,0,0),transport=c(-1,0,1,0),
                 both=c(-1,0,0,1),interaction=c(1,-1,-1,1))
  square_group(z,by,function(x) {
    ids <- names(which(table(x$replication)==4L))
    x <- x[x$replication %in% ids,]
    x <- x[order(x$replication,match(x$arm,square_arms$arm)),]
    stopifnot(!anyDuplicated(x[c("replication","arm")]))
    eligible <- if(length(ids)) colSums(matrix(x$passed,4))==4L else logical()
    coverage <- x$low<=x$truth & x$truth<=x$high
    do.call(rbind,lapply(rownames(comps),function(effect) {
      diff <- function(a) as.numeric(comps[effect,,drop=FALSE] %*% matrix(as.numeric(a),nrow=4))
      rate <- diff(x$passed)
      mse <- diff((x$estimate-x$truth)^2)
      cov <- diff(coverage)
      clock <- diff(log(x$elapsed))
      bulk <- diff(log(x$bulk_sec))[eligible]
      tail <- diff(log(x$tail_sec))[eligible]
      data.frame(effect,n=length(ids),pass_change=square_valid(rate),pass_mcse=square_mcse(rate),
          mse_change=square_valid(mse),mse_mcse=square_mcse(mse),
          coverage_change=square_valid(cov),coverage_mcse=square_mcse(cov),
          seconds_ratio=exp(square_valid(clock)),log_seconds_mcse=square_mcse(clock),
          qualified=sum(eligible),bulk_sec_ratio=exp(square_valid(bulk)),log_bulk_mcse=square_mcse(bulk),
          tail_sec_ratio=exp(square_valid(tail)),log_tail_mcse=square_mcse(tail))
    }))
  })
}

square_summary <- function(x) {
  by <- c("cell","truth_design","estimator","input","arm")
  out <- list()
  out$fits <- square_group(x$status,by,function(z) {
    done <- z$state=="returned"
    data.frame(planned=nrow(z),returned=sum(done),failed=sum(z$state=="failed"),
      missing=sum(z$state=="missing"),passed=sum(z$passed,na.rm=TRUE),
      median_seconds=square_valid(z$elapsed,median),cpu_hours=sum(z$cpu,na.rm=TRUE)/3600)
  })
  if(!nrow(x$targets)) return(out)
  out$recovery <- square_group(x$targets,c(by,"role","kind"),square_recovery)
  out$paired <- square_pairs(x$targets)
  out$paths <- square_group(x$paths,c(by,"path"),function(z) {
    data.frame(n=nrow(z),rmse=sqrt(mean(z$mse)),correlation=square_valid(z$correlation),
      coverage=mean(z$coverage),accuracy=square_valid(z$accuracy),
      brier=square_valid(z$brier),brier_mcse=square_mcse(z$brier))
  })
  out$panel <- square_group(x$panel,c(by,"shock","horizon","kind"),function(z) {
    data.frame(n=nrow(z),bias=mean(z$bias),rmse=sqrt(mean(z$mse)),
      coverage=mean(z$coverage),coverage_mcse=square_mcse(z$coverage))
  })
  if(nrow(x$reliability)) {
    out$reliability <- square_group(x$reliability,c(by,"proxy"),function(z) {
      err <- z$mean-.25
      data.frame(n=nrow(z),truth=.25,bias=mean(err),bias_mcse=square_mcse(err),
                 rmse=sqrt(mean(err^2)),coverage=mean(z$low<=.25 & z$high>=.25))
    })
  }
  out$acceptance <- square_group(x$rates,c(by,"block"),function(z) {
    data.frame(chains=nrow(z),attempted=sum(z$attempted),accepted=sum(z$accepted),
               rate=sum(z$accepted)/sum(z$attempted),nonfinite=sum(z$nonfinite),
               sign_rejections=sum(z$sign_rejections),orientation_rejections=sum(z$orientation_rejections),
               singular_rejections=sum(z$singular_rejections),
               sign_proposed=sum(z$sign_proposed),sign_accepted=sum(z$sign_accepted),
               flips_proposed=sum(z$flips_proposed),flips_accepted=sum(z$flips_accepted))
  })
  out
}

square_check_trace <- function(x) {
  cfg <- x$config
  z <- x$targets
  stopifnot(nrow(z)==18L,!anyDuplicated(z[c("role","kind")]),
            all(z$role %in% square_targets$role),sum(z$fixed)==3L*(cfg$estimator=="recursive"),
            nrow(x$panel)==54L,nrow(x$paths)==3L+(cfg$input=="two_weak"),
            if(cfg$input=="two_weak") nrow(x$reliability)==2L else is.null(x$reliability),
            all(square_primary(z)$passed)==x$status$passed,
            identical(square_blocks(x$blocks,cfg),x$rates))
  K <- square_kernel(cfg$truth)
  for(i in seq_len(nrow(z))) {
    row <- z[i,]
    full <- x$traces[[row$role]]
    stopifnot(identical(dim(full),c(cfg$retained,3L,4L)))
    trace <- full[,row$kind,]
    prob <- if(row$kind=="contrast") c(.05,.95) else c(.025,.975)
    stat <- square_trace(trace,prob)
    pair <- K[row$series,row$shock,,row$horizon+1L]
    truth <- switch(row$kind,positive=pair[1],negative=-pair[2],contrast=pair[1]-pair[2])
    fixed <- cfg$estimator=="recursive" && row$role=="activity_other"
    if(fixed) {
      stopifnot(all(trace==0))
      stat$passed <- stat$severe <- NA
    }
    stopifnot(abs(row$truth-truth)<1e-12,row$fixed==fixed,
              isTRUE(all.equal(row[names(stat)],stat,check.attributes=FALSE,tolerance=1e-8)))
  }
  invisible(TRUE)
}

square_reduce <- function(job,out,sizes=list(),snapshot=FALSE) {
  plan <- read.delim("plans/production.tsv")
  jobs <- read.delim("plans/jobs.tsv")
  b <- read.csv("plans/budget.csv")
  selected <- read.csv("plans/selected.csv")
  src <- readRDS("plans/source.rds")
  if(snapshot) {
    files <- c("campaign.sha256","runtime/native.sha256")
    stopifnot(identical(src[files],tools::md5sum(files)))
  } else stopifnot(identical(src,square_source()))
  stopifnot(jobs$production==job,nrow(plan)==b$tasks,
            nrow(plan)==32L*b$replications,identical(plan$task,seq_len(nrow(plan))),
            isTRUE(all.equal(plan,square_schedule(b$replications,selected),check.attributes=FALSE)))
  status <- cbind(plan,square_cells[plan$cell,c("truth","estimator","input")])
  names(status)[names(status)=="truth"] <- "truth_design"
  status$state <- "missing"
  status$host <- NA_character_
  status$passed <- NA
  status$elapsed <- status$cpu <- status$data_seed <- status$fit_seed <- status$exit <- NA_real_
  raw <- list(targets=list(),panel=list(),paths=list(),rates=list(),reliability=list())
  for(i in plan$task) {
    file <- square_file("report",i)
    receipt <- sprintf("runs/report/resources/%s.%d.tsv",job,i)
    if(file.exists(receipt)) {
      rc <- read.delim(receipt)
      stopifnot(rc$job==job,rc$task==i)
      status$host[i] <- rc$host
      status$exit[i] <- rc$exit
      if(rc$exit!=0L) {
        status$state[i] <- "failed"
        next
      }
    }
    if(!file.exists(file)) next
    x <- readRDS(file)
    cfg <- do.call(square_config,c(list("report",plan[i,]),sizes))
    s <- x$status
    stopifnot(identical(cfg,x$config),identical(x$source,src),s$job==job,s$task==i,
              s$fit_seed==square_seed("report",cfg$replication,cfg$cell),
              s$data_seed==square_seed("report",cfg$replication),s$elapsed>0)
    square_check_trace(x)
    status$state[i] <- "returned"
    fields <- c("host","passed","elapsed","cpu","data_seed","fit_seed")
    status[i,fields] <- s[fields]
    id <- status[i,c("task","cell","truth_design","estimator","input","replication","arm","elapsed")]
    x$targets$bulk_sec <- x$targets$bulk/s$elapsed
    x$targets$tail_sec <- x$targets$tail/s$elapsed
    for(field in names(raw)) if(!is.null(x[[field]])) {
      raw[[field]][[length(raw[[field]])+1L]] <- data.frame(id,x[[field]],row.names=NULL)
    }
  }
  raw <- lapply(raw,function(xs) if(length(xs)) do.call(rbind,xs) else data.frame())
  raw$status <- status
  stopifnot(dir.create(out,recursive=TRUE))
  saveRDS(raw,file.path(out,"datasets.rds"),version=2L)
  write.csv(status,file.path(out,"status.csv"),row.names=FALSE)
  tables <- square_summary(raw)
  for(f in names(tables)) write.csv(tables[[f]],file.path(out,paste0(f,".csv")),row.names=FALSE)
  for(f in c("budget.csv","pilots.csv","selected.csv","source.rds","production.tsv","jobs.tsv"))
    stopifnot(file.copy(file.path("plans",f),out))
  square_report(raw,tables,out)
  invisible(status)
}

square_report <- function(raw,tables,out) {
  s <- raw$status
  lines <- c("# Two factors and two structural shocks","",
    sprintf("The campaign returned **%d of %d** four-chain fits. %d failed and %d had no published checkpoint at collection.",
      sum(s$state=="returned"),nrow(s),sum(s$state=="failed"),sum(s$state=="missing")),"",
    "A fit passes when every free impact contrast and both lag-three target contrasts have R-hat below 1.01 and bulk and tail ESS of at least 400. The denominator includes every scheduled fit. The recursive estimator fixes the activity response to shock 2 at zero. Under dense truth this restriction is false.","",
    "| Truth | Fit | Input | Sampler | Returned | Passed / planned | Median fit seconds |",
    "|---|---|---|---|---:|---:|---:|")
  f <- tables$fits
  lines <- c(lines,sprintf("| %s | %s | %s | %s | %d | %d / %d | %.1f |",
      f$truth_design,f$estimator,f$input,f$arm,f$returned,f$passed,f$planned,f$median_seconds))
  if(nrow(raw$targets)) {
    z <- subset(tables$paired,estimator=="dense" & role=="activity_other")
    lines <- c(lines,"","## Activity response to shock 2 on impact","",
      "The true asymmetry is 0.16 under dense truth and zero under recursive truth. Changes use matched four-way returns. Geometric mean throughput ratios use only quartets in which all four samplers passed for this contrast. Values above one favor the new sampler. The interaction is the combined effect beyond the separate changes on the additive or log scale.","",
      "| Truth | Input | Change | Quartets | Pass rate change | Qualified | Bulk ESS/s ratio | Tail ESS/s ratio |",
      "|---|---|---|---:|---:|---:|---:|---:|",
      sprintf("| %s | %s | %s | %d | %.3f | %d | %.3f | %.3f |",z$truth_design,z$input,
              z$effect,z$n,z$pass_change,z$qualified,z$bulk_sec_ratio,z$tail_sec_ratio),"",
      "See [all paired comparisons](paired.csv), [response recovery](recovery.csv), [path recovery](paths.csv), [panel responses](panel.csv) and [proposal acceptance](acceptance.csv).")
    if(nrow(raw$reliability)) lines <- c(lines,"[Instrument reliability estimates](reliability.csv) use a true reliability of 0.25 for each reading.")
  }
  writeLines(lines,file.path(out,"RESULTS.md"))
}

square_verify <- function(out) {
  raw <- readRDS(file.path(out,"datasets.rds"))
  plan <- read.delim(file.path(out,"production.tsv"))
  b <- read.csv(file.path(out,"budget.csv"))
  s <- raw$status
  stopifnot(nrow(s)==b$tasks,nrow(s)==32L*b$replications,all(s$state %in% c("returned","failed","missing")),
    isTRUE(all.equal(s[names(plan)],plan,check.attributes=FALSE)),
    nrow(raw$targets)==18L*sum(s$state=="returned"),nrow(raw$panel)==54L*sum(s$state=="returned"),
    nrow(raw$reliability)==2L*sum(s$state=="returned" & s$input=="two_weak"))
  tables <- square_summary(raw)
  tables$status <- s
  for(k in names(tables)) {
    y <- read.csv(file.path(out,paste0(k,".csv")))
    stopifnot(identical(names(tables[[k]]),names(y)))
    for(field in names(y)) {
      v <- tables[[k]][[field]]
      if(all(is.na(v))) stopifnot(all(is.na(y[[field]]))) else {
        stopifnot(isTRUE(all.equal(v,y[[field]],check.attributes=FALSE,tolerance=1e-8)))
      }
    }
  }
  invisible(s)
}
if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(length(args) %in% c(2L,3L))
  if(length(args)==3L) setwd(args[3])
  if(args[1]!="verify") square_reduce(args[1],args[2],snapshot=length(args)==3L)
  s <- square_verify(args[2])
  print(table(s$state))
}
