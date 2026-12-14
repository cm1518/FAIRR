# Audit interrupted tasks. No state or draw is ever carried over into a
# replacement. Compare all previously published diagnostic batches with the
# corresponding fresh outputs, including a check of the saved response paths.
compare_retries <- function(cache,jobs) {
  retry <- jobs[jobs$type=="retry",]
  do.call(rbind,lapply(seq_len(nrow(retry)),function(i) {
    x <- retry[i,]
    task <- x$replaces_task
    orig <- file.path(cache,"runs",x$replaces_job,task)
    next_run <- file.path(cache,"runs",x$job,task)
    load_pair <- function(name) lapply(c(orig,next_run),function(path) readRDS(file.path(path,name)))
    pair <- load_pair("setup.rds")
    design <- setdiff(names(pair[[1]]),c("job","host"))
    stopifnot(identical(pair[[1]][design],pair[[2]][design]),
              pair[[1]]$job==x$replaces_job,pair[[2]]$job==x$job,pair[[1]]$task==task,
              !file.exists(file.path(orig,"complete.rds")),
              file.exists(file.path(next_run,"diagnostic.sha256")))
    blocks <- list.files(orig,pattern="^block-[0-9]+[.]rds$")
    stopifnot(length(blocks)>0,identical(blocks,sprintf("block-%02d.rds",seq_along(blocks)-1L)))
    do.call(rbind,lapply(blocks,function(name) {
      z <- load_pair(name)
      a <- z[[1]]
      b <- z[[2]]
      stopifnot(a$info$iteration==b$info$iteration,identical(dim(a$trace),dim(b$trace)))
      # Runtimes depend on the compute node.
      a$info$elapsed <- b$info$elapsed <- NULL
      saved <- !is.null(a$trace)
      error <- if(saved) abs(a$trace[,c("GDPC1","UNRATE")]-b$trace[,c("GDPC1","UNRATE")])
      data.frame(job=x$replaces_job,task,replacement=x$job,target=pair[[1]]$target,
        chain=pair[[1]]$chain,seed=pair[[1]]$seed,through=a$info$iteration,
        draws=if(saved) nrow(a$trace) else 0L,identical_diagnostics=identical(a,b),
        identical_trace=if(saved) identical(a$trace,b$trace) else NA,
        max_gap_difference=if(saved) max(error) else NA_real_)
    }))
  }))
}
