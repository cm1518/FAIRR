# From downloaded runs or the CRC campaign root:
# Rscript resources.R RUNS_DIR DEST_CSV JOB_ID [JOB_ID ...]
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args)>=3L, all(grepl("^[0-9]+$",args[-(1:2)])))
root <- args[1]
files <- list.files(root,pattern="^[0-9]+[.][0-9]+[.]tsv$",recursive=TRUE,full.names=TRUE)
job <- sub("[.].*","",basename(files))
files <- files[job %in% args[-(1:2)]]
if (!length(files)) stop("No completed resource records for the requested jobs")
utc <- function(epoch) format(as.POSIXct(epoch,origin="1970-01-01",tz="UTC"),"%Y-%m-%dT%H:%M:%SZ",tz="UTC")
one <- function(file) {
  row <- read.delim(file,stringsAsFactors=FALSE)
  base <- sub("[.]tsv$","",file)
  memfile <- paste0(base,".memory")
  timefile <- paste0(base,".time")
  row$start_utc <- utc(row$start_epoch)
  row$end_utc <- utc(row$end_epoch)
  row$sampled_peak_pss_mib <- row$sampled_peak_rss_mib <- row$peak_single_process_rss_mib <- NA_real_
  if (file.exists(memfile)) {
    m <- read.delim(memfile)
    if(nrow(m)) {
      if (all(is.finite(m$pss_kib))) row$sampled_peak_pss_mib <- max(m$pss_kib)/1024
      row$sampled_peak_rss_mib <- max(m$rss_kib)/1024
    }
  }
  if (file.exists(timefile)) {
    match <- grep("Maximum resident set size",readLines(timefile),value=TRUE)
    if (length(match)==1L) row$peak_single_process_rss_mib <- as.numeric(sub(".*: *","",match))/1024
  }
  label <- sprintf("%s-%s-%03d.rds",row$truth,row$method,row$replication)
  cp <- file.path(dirname(dirname(file)),"checkpoints",label)
  row$fit_elapsed <- row$cpu_seconds <- row$primary_rhat <- row$primary_ess_bulk <- row$primary_ess_tail <- NA_real_
  row$primary_estimate <- row$primary_low90 <- row$primary_high90 <- row$primary_chain_mean_range <- NA_real_
  if(file.exists(cp) && row$status=="returned") {
    x <- readRDS(cp)
    stopifnot(x$status$returned, x$status$job_id==row$job_id, x$status$task_id==row$task_id)
    row$fit_elapsed <- x$status$elapsed
    row$cpu_seconds <- x$status$cpu_seconds
    primary <- subset(x$targets,role=="primary" & kind=="contrast")
    stopifnot(nrow(primary)==1L)
    row$primary_rhat <- primary$rhat
    row$primary_ess_bulk <- primary$ess_bulk
    row$primary_ess_tail <- primary$ess_tail
    row$primary_estimate <- primary$estimate
    row$primary_low90 <- primary$low
    row$primary_high90 <- primary$high
    row$primary_chain_mean_range <- diff(range(colMeans(x$primary_draws)))
  }
  row
}
out <- do.call(rbind,lapply(files,one))
out <- out[order(out$job_id,out$task_id),]
write.csv(out,args[2],row.names=FALSE)
print(out[c("task_id","truth","method","iter","elapsed","sampled_peak_pss_mib","primary_rhat","primary_ess_bulk")],
      digits=4,row.names=FALSE)
