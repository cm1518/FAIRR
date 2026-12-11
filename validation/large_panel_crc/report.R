# Rscript --vanilla validation/large_panel_crc/report.R TABLES BUDGET.csv RESULTS.md [SUBMISSION_UTC] [LINK_BASE]
# SUBMISSION_UTC is an ISO UTC timestamp or @file containing it. LINK_BASE
# defaults to the final repository location of the tables relative to RESULTS.md.
large_report <- function(dir,budget_file,dest,submitted=NULL,link="results") {
  read <- function(name,optional=FALSE) {
    path <- file.path(dir,paste0(name,".csv"))
    if(optional && !file.exists(path)) return(NULL)
    read.csv(path,stringsAsFactors=FALSE)
  }
  linkfile <- function(text,name) sprintf("[%s](%s/%s.csv)",text,link,name)
  number <- function(x,n=2L) ifelse(is.finite(x),sprintf(paste0("%.",n,"f"),x),"—")
  percent <- function(x) ifelse(is.finite(x),paste0(number(100*x,1),"%"),"—")
  frac <- function(x,n) ifelse(is.finite(x)&is.finite(n),paste0(x,"/",n),"—")
  utc <- function(x) if(length(x)==1L && is.finite(x)) {
    format(as.POSIXct(x,origin="1970-01-01",tz="UTC"),"%Y-%m-%d %H:%M:%S UTC",tz="UTC")
  } else "unavailable"
  max_known <- function(x) if(any(is.finite(x))) max(x[is.finite(x)]) else NA_real_
  min_known <- function(x) if(any(is.finite(x))) min(x[is.finite(x)]) else NA_real_
  med <- function(x) if(any(is.finite(x))) median(x[is.finite(x)]) else NA_real_
  message_lines <- character()
  add <- function(...) message_lines <<- c(message_lines,...)
  format_table <- function(header,rows) {
    row <- function(v) paste0("| ",paste(v,collapse=" | ")," |")
    add(row(header),row(rep("---",length(header))))
    for(i in seq_len(nrow(rows))) add(row(unlist(rows[i,,drop=FALSE],use.names=FALSE)))
    add("")
  }
  design_name <- function(x) ifelse(x=="symmetric","Symmetric","Asymmetric")
  method_name <- function(x) ifelse(x=="oracle","Observed shock","Two weak readings")
  attempt <- read("attempts")
  s <- read("status")
  b <- read.csv(budget_file,stringsAsFactors=FALSE)
  stopifnot(nrow(b)==1L,all(s$budget=="report"),b$fits==nrow(s),all(s$cores==4L))
  n <- sum(attempt$returned)
  total <- sum(attempt$planned)
  done <- n==total
  stopifnot(n==sum(s$result=="returned"),total==nrow(s))
  add("# Factor FAIR on a FRED-QD-sized simulated panel","")
  if(done) add(sprintf("All **%d planned four-chain fits returned**, covering %d matched replication%s under each truth.",
                      n,b$replications_per_cell,if(b$replications_per_cell==1L) "" else "s"),"")
  else add(sprintf("**Partial results.** %d of %d planned four-chain fits returned. The manifest contains %d matched replication%s per truth. The tables use the available fits and show their denominators. %s",
       n,total,b$replications_per_cell,if(b$replications_per_cell==1L) "" else "s",linkfile("Task outcomes","outcomes")),"")
  add("Each dataset contains 245 indicators observed for 271 quarters. Two factors respond to one target shock and two background innovations. All four fits in a replication share the same shocks and measurement errors. The oracle observes the target. The other estimator infers it from the panel and two readings with true reliability 0.25 each.","")
  order_cell <- order(match(attempt$design,c("symmetric","asymmetric")),
                      match(attempt$method,c("oracle","two_weak_estimated")))
  cells <- attempt[order_cell,]
  if(n) {
    cfg <- read("configuration")
    stopifnot(all(cfg$p==245L & cfg$T==271L & cfg$r==2L & cfg$H==8L))
    q <- read("target_recovery")
    anchor <- subset(q,role=="primary" & kind=="contrast")
    take <- function(tab,cell,...) {
      z <- tab[tab$design==cell$design & tab$method==cell$method,,drop=FALSE]
      extra <- list(...)
      for(k in names(extra)) z <- z[z[[k]]==extra[[k]],,drop=FALSE]
      if(nrow(z)>1L) stop("Duplicate aggregate cell.")
      if(nrow(z)) z else tab[NA_integer_,,drop=FALSE]
    }
    add("## Can the estimator detect asymmetry?","",
      "The prespecified contrast is the positive minus negative signed target slope for the first anchor at horizon 3. Its true value is zero under symmetry and 0.743 under asymmetry. Excluding zero from the central 90% posterior interval is a false positive in the symmetric design and a detection in the asymmetric design.","")
    rows <- lapply(seq_len(nrow(cells)),function(i) {
      cell <- cells[i,]; z <- take(anchor,cell)
      c(design_name(cell$design),method_name(cell$method),frac(cell$returned,cell$planned),
        number(z$mean_estimate,3),number(z$rmse,3),percent(z$coverage),
        if(is.finite(z$detection)) sprintf("%s (%s)",frac(z$detected,z$returned),percent(z$detection)) else "—",percent(z$detection_mcse),
        frac(z$qualified,z$returned))
    })
    format_table(c("Truth","Shock input","Returned/planned","Mean","RMSE","Coverage","Excluded zero","MCSE","Passed/returned"),
                 as.data.frame(do.call(rbind,rows)))
    add(sprintf("The pass count requires split R̂ below 1.01 and both bulk and tail effective sample sizes of at least 400 for this contrast. Monte Carlo standard errors use independent datasets. %s",linkfile("Target estimates and diagnostics","target_recovery")),"")
    weak <- anchor[anchor$design=="asymmetric" & anchor$method=="two_weak_estimated",]
    if(nrow(weak) && weak$qualified < weak$returned/2) {
      add("Most proxy fits under asymmetric truth failed the primary mixing threshold. Treat their reported detection rate and coverage as approximate at this chain length.","")
    }
    add("## Responses across the panel","",
      "Each cell shows RMSE / coverage over all 243 nonanchor indicators and horizons 0–8. Within each dataset the score weights every indicator and horizon equally. The +1 and −1 unit responses use 95% intervals. Adding those two responses gives the signed-slope difference, which uses a 90% interval.","")
    broad <- read("panel_curves")
    rows <- list()
    for(i in seq_len(nrow(cells))) for(shock in c("target","latent1","latent2")) {
      cell <- cells[i,]
      cols <- vapply(c("positive","negative","contrast"),function(kind) {
        z <- take(broad,cell,shock=shock,kind=kind)
        paste(number(z$rmse,3),percent(z$coverage),sep=" / ")
      },character(1L))
      rows[[length(rows)+1L]] <- c(design_name(cell$design),method_name(cell$method),
        c(target="Target",latent1="Background 1",latent2="Background 2")[[shock]],cols)
    }
    format_table(c("Truth","Shock input","Response to","+1","−1","Signed difference"),as.data.frame(do.call(rbind,rows)))
    add(paste(linkfile("Curve averages and Monte Carlo errors","panel_curves"),"·",
              linkfile("Estimates by horizon","panel_horizons")),"")
    add("## Factor and shock histories","",
      "Correlations compare posterior mean and true factor histories on the 263 likelihood dates. The Brier score averages squared errors in the probability of a positive shock. Lower values indicate greater accuracy. The supplied target has Brier score zero by construction.","")
    paths <- read("path_recovery")
    rows <- lapply(seq_len(nrow(cells)),function(i) {
      cell <- cells[i,]
      value <- function(path,field) take(paths,cell,path=path)[[field]]
      c(design_name(cell$design),method_name(cell$method),number(value("factor1","correlation"),3),
        number(value("factor2","correlation"),3),number(value("target","brier"),3),
        number(value("latent1","brier"),3),number(value("latent2","brier"),3),
        number(value("two_readings_known_calibration","brier"),3))
    })
    format_table(c("Truth","Shock input","Factor 1 corr.","Factor 2 corr.","Target Brier","Background 1 Brier",
                   "Background 2 Brier","Readings-only target Brier"),as.data.frame(do.call(rbind,rows)))
    add(paste("The readings-only benchmark uses the exact Gaussian conditional sign probability given both readings and their true calibration.",
              linkfile("History scores","path_recovery")),"")
    pairs <- read("paired",TRUE)
    if(!is.null(pairs)) {
      z <- subset(pairs,comparison=="joint minus two readings only" & metric=="brier")
      z <- z[match(c("symmetric","asymmetric"),z$design,nomatch=0L),]
      if(nrow(z)) {
        value <- sprintf("%s (MCSE %s) under %s truth",number(z$difference,3),number(z$paired_mcse,3),z$design)
        add(paste("The paired change in target Brier score from the readings-only benchmark to the fitted panel model was",
                  paste(value,collapse=" and "),"across the available datasets.",linkfile("Paired differences","paired")),"")
      }
    }
  }
  add("## CRC runtime and memory","")
  resources <- read("resource_usage",TRUE)
  if(is.null(resources)) resources <- read("scheduler_attempts",TRUE)
  if(is.null(resources)) resources <- data.frame()
  if(nrow(resources)) {
    fields <- c("task_id","truth","method","replication","iter","warmup","thin","cores")
    tag <- function(x) do.call(paste,c(x[fields],sep="/"))
    stopifnot(all(resources$stage=="report"),all(tag(resources) %in% tag(s)),
              !anyDuplicated(resources[c("job_id","task_id")]),
              all(resources$end_epoch>=resources$start_epoch))
  }
  if(nrow(resources) && !"peak_single_process_rss_mib" %in% names(resources))
    resources$peak_single_process_rss_mib <- resources$maxrss_kib/1024
  if(!"sampled_peak_pss_mib" %in% names(resources)) resources$sampled_peak_pss_mib <- rep(NA_real_,nrow(resources))
  first <- min_known(resources$start_epoch)
  last <- max_known(resources$end_epoch)
  submitted_epoch <- NA_real_
  if(!is.null(submitted)) {
    if(startsWith(submitted,"@")) submitted <- readLines(substring(submitted,2L),n=1L,warn=FALSE)
    submitted_epoch <- as.numeric(as.POSIXct(submitted,format="%Y-%m-%dT%H:%M:%SZ",tz="UTC"))
    if(!is.finite(submitted_epoch) || (is.finite(first) && submitted_epoch>first))
      stop("Invalid array submission time relative to observed job starts.")
  }
  returned <- s[s$result=="returned",]
  span_hours <- (last-first)/3600
  queue_hours <- (first-submitted_epoch)/3600
  deadline <- as.numeric(as.POSIXct(b$deadline_utc,format="%Y-%m-%dT%H:%M:%SZ",tz="UTC"))
  maxrss <- max_known(resources$peak_single_process_rss_mib)
  maxpss <- max_known(resources$sampled_peak_pss_mib)
  realized <- data.frame(planned=total,returned=n,resource_attempts=nrow(resources),
    tasks_with_resources=length(unique(resources$task_id)),
    distinct_hosts=length(unique(resources$host)),submission_utc=utc(submitted_epoch),
    first_worker_utc=utc(first),last_worker_exit_utc=utc(last),first_allocation_wait_hours=queue_hours,
    observed_worker_span_hours=span_hours,submission_to_last_exit_hours=(last-submitted_epoch)/3600,
    hours_from_last_worker_exit_to_cutoff=(deadline-last)/3600,
    returned_fit_cpu_hours=sum(returned$cpu_seconds)/3600,median_returned_fit_elapsed_seconds=med(returned$elapsed),
    single_process_rss_attempts=sum(is.finite(resources$peak_single_process_rss_mib)),peak_single_process_rss_mib=maxrss,
    pss_attempts=sum(is.finite(resources$sampled_peak_pss_mib)),peak_sampled_tree_pss_mib=maxpss,
    plan_as_of_utc=b$as_of_utc,plan_deadline_utc=b$deadline_utc,planned_compute_hours=b$planned_compute_hours)
  write.csv(realized,file.path(dir,"realized_resources.csv"),row.names=FALSE)
  add(sprintf("The plan budgeted %.2f hours of parallel computation before its cutoff of %s. The estimate allowed for %d simultaneous fits and the submitted array limit was %d.",
          b$planned_compute_hours,b$deadline_utc,b$concurrent_fits_budgeted,b$concurrent_fit_limit),"")
  if(is.finite(first)) {
    add(sprintf("The first recorded production task started at %s. The last recorded task exited at %s. The observed worker window was %.2f hours across %d compute host%s.",
                utc(first),utc(last),span_hours,realized$distinct_hosts,if(realized$distinct_hosts==1L) "" else "s"),"")
    if(is.finite(submitted_epoch)) add(sprintf("Grid Engine recorded array submission at %s. The first allocation took %.2f hours. Submission through the last recorded worker exit took %.2f hours.",
           utc(submitted_epoch),queue_hours,(last-submitted_epoch)/3600),"")
    else add("A scheduler submission timestamp was unavailable for estimating the initial queue wait.","")
    if(done && all(s$task_id %in% resources$task_id[resources$status=="returned"]) && last<=deadline)
      add(sprintf("The array finished %.2f hours before the campaign cutoff.",(deadline-last)/3600),"")
  } else add("Worker start and exit records were unavailable when these tables were generated.","")
  if(n) {
    add(sprintf("The %d returned fits consumed %.2f aggregate R CPU hours, including forked chains. Median elapsed time per returned fit, including public summaries and scoring, was %.1f seconds. Concurrent tasks overlap in calendar time.",
        n,realized$returned_fit_cpu_hours,realized$median_returned_fit_elapsed_seconds),"")
    cost <- lapply(c("oracle","two_weak_estimated"),function(m) {
      z <- returned[returned$method==m,]
      cost <- resources[resources$method==m,,drop=FALSE]
      c(method_name(m),nrow(z),number(med(z$elapsed),1),number(med(z$cpu_seconds),1),
        number(max_known(cost$peak_single_process_rss_mib),1),number(max_known(cost$sampled_peak_pss_mib),1))
    })
    format_table(c("Shock input","Fits","Median elapsed (s)","Median CPU (s)","Largest process RSS (MiB)","Largest tree PSS sample (MiB)"),as.data.frame(do.call(rbind,cost)))
  }
  rss_text <- if(is.finite(maxrss)) sprintf("GNU time recorded a maximum single-process RSS of %.1f MiB across %d task records.",
                                             maxrss,realized$single_process_rss_attempts) else "Single-process RSS was unavailable."
  pss_text <- if(is.finite(maxpss)) sprintf("The highest five-second sample of whole-process-tree PSS was %.1f MiB across %d task records.",
                                             maxpss,realized$pss_attempts) else "Whole-tree PSS samples were unavailable."
  add(paste(rss_text,pss_text,"PSS apportions shared pages across processes and can miss short-lived peaks. Summing RSS across forked chains counts shared pages repeatedly."),"")
  add(paste(linkfile("Realized compute resources","realized_resources"),"·",linkfile("Plan outcomes","attempts")))
  dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
  tmp <- tempfile(tmpdir=dirname(dest))
  on.exit(unlink(tmp))
  writeLines(message_lines,tmp,useBytes=TRUE)
  if(!file.rename(tmp,dest)) stop("Could not publish report: ",dest)
  invisible(realized)
}
if(sys.nframe()==0L) {
  a <- commandArgs(trailingOnly=TRUE)
  stopifnot(length(a) %in% 3:5)
  large_report(a[1L],a[2L],a[3L],if(length(a)>=4L) a[4L] else NULL,if(length(a)>=5L) a[5L] else "results")
}
