# Optional local check of the original chain trajectories and conditional
# acceptance bound. Requires the four local *.rds archives from code/posterior.R.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 3:4)
source("us_crc/design.R")
source("us_crc/diagnose.R")
source("us_crc/geometry.R")
input <- readRDS(args[2])
runner <- load_observer(args[1L])
output <- args[3L]
dir.create(output,recursive=TRUE,showWarnings=FALSE)
schedule["iter"] <- 2400000L

one <- function(task) {
  target <- targets[1L+(task-1L)%/%4L]
  k <- 1L+(task-1L)%%4L
  x <- input[[target]]
  id <- design(x)
  orig <- readRDS(sprintf("cache/%s_observed_2400000.rds",target))
  ref <- orig$draws[[k]]
  seed <- x$seeds[k]
  stopifnot(seed==orig$data$chain_seeds[k], identical(orig$scales, id$scales))
  path <- file.path(output,paste0(seed,".rds"))
  stopifnot(!file.exists(path))
  trace <- geometry <- NULL
  report <- function(batch, info) {
    if (!length(batch)) return(invisible(NULL))
    z <- snapshot(batch, info, id)
    idx <- (info$iteration-warmup)%/%thin - rev(seq_along(batch)) + 1L
    for (key in names(z$draws)) {
      val <- matrix(ref[[key]], ncol=original)[,idx,drop=FALSE]
      stopifnot(identical(as.vector(val),as.vector(z$draws[[key]])))
    }
    trace <<- rbind(trace,z$trace)
    m <- t(vapply(seq_along(batch),function(i) impact_metric(batch[[i]],id,i==1L),numeric(9)))
    geometry <<- rbind(geometry,m)
    cat(format(Sys.time(),tz="UTC"),seed,"verified through",info$iteration,"\n")
    invisible(NULL)
  }
  set.seed(seed)
  last <- .Call(runner, id, unname(schedule), report)
  ref_trace <- responses(ref,orig$scales)
  stopifnot(nrow(trace)==original, nrow(geometry)==original,
            max(abs(ref_trace - trace[,colnames(ref_trace)])) < 1e-12)
  publish_file(list(target=target,chain=k,seed=seed,geometry=geometry),path)
  cat("Verified 1,200 draws of chain",seed,"\n")
  TRUE
}
tasks <- if (length(args)==4L) as.integer(args[4L]) else 1:16
stopifnot(all(tasks %in% 1:16))
ok <- parallel::mclapply(tasks,one,mc.cores=2L,mc.set.seed=FALSE,mc.preschedule=FALSE)
stopifnot(all(vapply(ok,isTRUE,TRUE)))
