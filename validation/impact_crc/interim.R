# Recompute an interim release from complete matched production replications.
# The collector supplies the successful Grid Engine tasks and their SHA-256 digests.
source("validation/impact_crc/reduce.R")

interim_selection <- function(plan, inventory) {
  stopifnot(identical(plan$task,seq_len(nrow(plan))), !anyDuplicated(plan[c("cell","replication")]),
            setequal(plan$cell,impact_cells$cell), all(table(plan$replication)==12L))
  if(!file.info(inventory)$size) return(plan[FALSE,])
  arrivals <- read.table(inventory,header=FALSE,col.names=c("task","cell","replication","iter"))
  stopifnot(!anyDuplicated(arrivals$task), all(arrivals$task %in% plan$task))
  for(field in c("cell","replication","iter")) stopifnot(all(arrivals[[field]]==plan[[field]][arrivals$task]))
  count <- table(arrivals$replication)
  plan[plan$replication %in% as.integer(names(count)[count==12L]),]
}
interim_file <- function(plan) sprintf("cell-%02d-rep-%03d.rds",plan$cell,plan$replication)

interim_report <- function(plan, files, cache, records, out) {
  jobs <- read.delim(file.path(records,"production-jobs.tsv"))
  budget <- read.csv(file.path(records,"planning/budget.csv"))
  source_id <- readRDS(file.path(records,"planning/source.rds"))
  published_pilot <- file.path(dirname(dirname(records)),"pilot_results/source.rds")
  stopifnot(nrow(jobs)==1, nrow(budget)==1, identical(source_id,readRDS(published_pilot)),
    jobs$pilot==budget$pilot_job,budget$replications*12==nrow(plan),jobs$deadline_utc==budget$deadline_utc)
  receipt <- read.table(files,col.names=c("sha256","checkpoint"),colClasses="character")
  receipt$checkpoint <- basename(receipt$checkpoint)
  task <- match(receipt$checkpoint,interim_file(plan))
  stopifnot(length(task)>0, !anyNA(task), !anyDuplicated(task), all(grepl("^[a-f0-9]{64}$",receipt$sha256)))
  sel <- plan[task,,drop=FALSE]
  stopifnot(all(table(sel$replication)==12L))
  dgp <- lapply(c("recursive","dense"),impact_data,rep=1L,stage="report")
  names(dgp) <- c("recursive","dense")
  rows <- list()
  for(i in seq_along(task)) {
    p <- sel[i,]; id <- impact_cells[p$cell,]
    z <- readRDS(file.path(cache,receipt$checkpoint[i]))
    s <- z$status; cfg <- z$config
    stopifnot(identical(z$source,source_id),s$job_id==jobs$production,s$task_id==p$task,
      cfg$stage=="report",cfg$cell==p$cell,cfg$replication==p$replication,cfg$iter==p$iter,
      cfg$truth==id$truth,cfg$input==id$input,cfg$estimator==id$estimator,cfg$cores==4,
      all(unlist(cfg[names(impact_dim)])==impact_dim),cfg$warmup*2L==p$iter,
      cfg$thin*cfg$retained==cfg$warmup,s$fit_seed==impact_chain_seed("report",p$replication,p$cell),
      s$data_seed==51200400L+p$replication,identical(s$passed,impact_quality(z$targets,cfg$estimator)))
    a <- z$targets
    expected <- expand.grid(role=impact_targets$role,kind=c("positive","negative","contrast"))
    stopifnot(nrow(a)==nrow(expected),setequal(paste(a$role,a$kind),paste(expected$role,expected$kind)))
    for(k in seq_len(nrow(a))) {
      f <- a[k,]; trace <- z$traces[[f$role]][,f$kind,]
      spec <- impact_targets[match(f$role,impact_targets$role),]
      # Generating slopes are fixed across replications and the scored series are anchors.
      branch <- dgp[[cfg$truth]]$slopes[spec$series,spec$shock,,spec$horizon+1L]
      truth <- switch(f$kind,positive=branch[1],negative=-branch[2],contrast=branch[1]-branch[2])
      prob <- if(f$kind=="contrast") c(.05,.95) else c(.025,.975)
      stopifnot(identical(dim(trace),c(400L,4L)),all(is.finite(trace)),identical(f$constant,all(trace==trace[1])),
        max(abs(c(mean(trace),quantile(trace,prob),truth)-c(f$estimate,f$low,f$high,f$truth)))<1e-8)
    }
    rows[[i]] <- cbind(cell=p$cell,truth_design=cfg$truth,input=cfg$input,estimator=cfg$estimator,
                       replication=p$replication,task=p$task,passed=s$passed,a)
    receipt$task[i] <- p$task; receipt$cell[i] <- p$cell; receipt$replication[i] <- p$replication
    receipt$data_seed[i] <- s$data_seed; receipt$fit_seed[i] <- s$fit_seed
    receipt$job[i] <- as.character(jobs$production)
  }
  x <- do.call(rbind,rows); reps <- sort(unique(sel$replication)); n <- length(reps)
  summary <- impact_aggregate(x,c("cell","truth_design","input","estimator","role","kind"),impact_rates)
  pairs <- impact_pairs(x)
  stopifnot(all(summary$n==n),all(pairs$n==n),nrow(summary)==12*21,nrow(pairs)==4*3*21)
  write.csv(summary,file.path(out,"recovery.csv"),row.names=FALSE)
  write.csv(pairs,file.path(out,"paired.csv"),row.names=FALSE)
  write.csv(receipt,file.path(out,"checkpoints.csv"),row.names=FALSE)
  con <- gzfile(file.path(out,"targets.csv.gz"),"wt")
  tryCatch(write.csv(x,con,row.names=FALSE),finally=close(con))
  pick <- function(role_name,sign_name) summary[summary$role==role_name & summary$kind==sign_name,]
  impact <- pick("target_impact","positive"); impact <- impact[order(impact$cell),]
  lag <- pick("target_lag","contrast"); lag <- lag[match(impact$cell,lag$cell),]
  cross <- pick("cross_impact","positive"); cross <- cross[match(impact$cell,cross$cell),]
  fi <- unique(x[c("task","cell","passed")])
  pass <- as.integer(tapply(fi$passed,fi$cell,sum)[as.character(impact$cell)])
  text <- function(x) ifelse(is.finite(x),sprintf("%.3f",x),"unavailable")
  measured <- function(x) ifelse(x=="oracle","observed","two readings")
  stats <- data.frame(impact[c("cell","truth_design","input","estimator")],sets=n,passed=pass,
                      target_mean=impact$mean,target_rmse=impact$rmse,target_rmse_mcse=impact$rmse_mcse,
                      lag_rmse=lag$rmse,lag_covered=round(n*lag$coverage),cross_rmse=cross$rmse)
  write.csv(stats,file.path(out,"summary.csv"),row.names=FALSE)
  key <- sprintf("matched-%02d",n)
  writeLines(c("# Interim CRC recovery on complete matched datasets","",
    sprintf("Production job %s has returned all 12 fits for **%d of %d planned matched datasets**. This interim analysis uses %d fits. Replication IDs are %s.",jobs$production,n,budget$replications,n*12,paste(reps,collapse=", ")),
    "",sprintf("Verified %s UTC. The production computation cutoff is %s.",format(Sys.time(),"%Y-%m-%d %H:%M",tz="UTC"),jobs$deadline_utc),
    "", "Each replication fits three estimators to two generating impact structures, with a known target or two noisy readings. Each panel has 245 series and 271 quarters. Eligibility depends on completion of all 12 cells. The final report uses every returned fit and records failures and missing tasks.",
    "",sprintf("The true positive target impact is zero. The true horizon-three signed-slope contrast is %.3f. The background cross-impact is zero under recursive truth and 0.48 under dense truth.",lag$truth_value[1]),"",
    "| Truth | Target | Estimator | Target impact RMSE | RMSE MCSE | Lag-3 contrast RMSE | 90% intervals covering lag truth | Cross-impact RMSE | Fits passing mixing |",
    "|---|---|---|---:|---:|---:|---:|---:|---:|",
    sprintf("| %s | %s | %s | %.3f | %s | %.3f | %d/%d | %.3f | %d/%d |",impact$truth_design,measured(impact$input),impact$estimator,impact$rmse,text(impact$rmse_mcse),lag$rmse,stats$lag_covered,n,cross$rmse,pass,n),
    "", if(n==1L) "For one dataset, RMSE is its absolute estimation error. Monte Carlo standard errors require at least two independent datasets." else "Monte Carlo standard errors use the independent matched dataset as the sampling unit. Early completion can affect interim estimates.",
    "", "A fit passes when each prespecified contrast has split R-hat below 1.01 and both bulk and tail ESS of at least 400. Each estimate enters the table regardless of this diagnostic.",
    "",sprintf("[Recovery for 21 response ordinates](snapshots/%s/recovery.csv) · [Paired differences in squared errors with MCSE](snapshots/%s/paired.csv) · [Replication-level estimates and posterior intervals](snapshots/%s/targets.csv.gz) · [Task IDs, seeds and SHA-256 digests](snapshots/%s/checkpoints.csv)",key,key,key,key)),
    file.path(out,"RESULTS.md"))
  proxy <- which(impact$input=="two_weak_estimated")
  writeLines(c("\\begin{frame}{Interim recovery on complete matched panels}",
    sprintf("CRC job %s has returned all twelve fits for %d of %d planned matched datasets. The table shows the two-reading specification.\\par\\medskip", jobs$production,n,budget$replications),
    "\\centering\\small\\begin{tabular}{llrrrr}\\toprule",
    "Truth & Estimator & Target $h=0$ & Gap $h=3$ & Cross $h=0$ & Passed \\\\",
    "\\midrule",sprintf("%s & %s & %.2f & %.2f & %.2f & %d/%d \\\\",impact$truth_design[proxy],impact$estimator[proxy],impact$rmse[proxy],lag$rmse[proxy],cross$rmse[proxy],pass[proxy],n),
    "\\bottomrule\\end{tabular}\\par\\medskip\\raggedright\\footnotesize",
    "Columns give RMSE for the positive target impact, lag-three target sign contrast and positive background cross-impact. Passed counts fits meeting the predeclared mixing thresholds.\\par",
    if(n==1L) "One matched dataset gives absolute errors. Sampling uncertainty across datasets is unavailable." else "Interim estimates use every complete twelve-cell replication. The report includes paired Monte Carlo standard errors.",
    "\\end{frame}"),file.path(out,"slides.tex"))
}
if(sys.nframe()==0L) {
  a <- commandArgs(TRUE)
  plan <- read.delim(file.path(a[2],"planning/production.tsv"))
  if(a[1]=="select" && length(a)==4L) {
    writeLines(interim_file(interim_selection(plan,a[3])),a[4])
  } else if(a[1]=="report" && length(a)==5L) {
    interim_report(plan,a[3],a[4],a[2],a[5])
  } else stop("Use select RECORDS INVENTORY OUTPUT or report RECORDS HASHES CACHE OUTPUT_DIR.")
}
