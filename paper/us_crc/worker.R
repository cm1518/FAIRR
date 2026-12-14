args <- commandArgs(TRUE)
stopifnot(length(args) %in% 5:6)
source("us_crc/design.R")
runner <- load_observer(args[1])
panels <- readRDS(args[2])
job <- args[3]
task <- as.integer(args[4])
root <- args[5]
stopifnot(task %in% 1:16, identical(names(panels), targets),
          grepl("^[0-9]+$", job), !dir.exists(root), dir.create(root, recursive = TRUE))
if (length(args) == 6L) {
  stopifnot(args[6] == "smoke")
  study[] <- c(6000L,1200L,10L,60L)
}
index <- 1L + (task - 1L) %/% 4L
chain <- 1L + (task - 1L) %% 4L
x <- panels[[index]]
id <- design(x)
seed <- x$seeds[chain]
meta <- list(target = x$target, chain = chain, seed = seed, task = task, job = job,
             quarters = nrow(x$y), series = ncol(x$y), schedule = study,
             scales = id$scales, host = Sys.info()[["nodename"]])
stopifnot(seed == 912000L + 100L*index + chain - 1L)
cat(format(Sys.time(), tz = "UTC"), job, task, meta$target, chain, seed, study, "\n")
publish_file(meta, file.path(root, "setup.rds"))
t0 <- proc.time()[["elapsed"]]
step <- study["thin"] * study["block"]
publish <- function(batch, info) {
  snap <- snapshot(batch, info, id)
  k <- as.integer((info$iteration - study["warmup"]) / step)
  stopifnot(k >= 0L, length(batch) == if (k == 0L) 0L else study["block"],
            info$iteration == study["warmup"] + k * step)
  snap$info$elapsed <- proc.time()[["elapsed"]] - t0
  snap$meta <- meta[c("target","chain","seed","job","task")]
  path <- sprintf("block-%02d.rds", k)
  if (k > 0L) {
    # Only the compact diagnostics are needed on the local machine.
    publish_file(snap$draws, file.path(root, sprintf("draws-%02d.rds", k)))
    snap$draws <- NULL
  }
  publish_file(snap, file.path(root, path))
  cat(format(Sys.time(), tz="UTC"), "iteration", info$iteration, "seconds",
      round(snap$info$elapsed, 1), "negative", info$negative, "switches", info$changes,
      "means", if (k > 0L) round(colMeans(snap$trace[,1:2]), 4), "\n")
  flush.console()
  invisible(NULL)
}
set.seed(seed)
last <- .Call(runner, id, unname(study), publish)
n <- (study["iter"] - study["warmup"]) %/% step
stopifnot(length(list.files(root, "^block-[0-9]+.rds$")) == n + 1L,
          length(list.files(root, "^draws-[0-9]+.rds$")) == n)
publish_file(list(state = last, seed = .Random.seed, meta = meta), file.path(root, "final.rds"))
publish_file(list(job=job, task=task, blocks=n, elapsed=proc.time()[["elapsed"]]-t0),
             file.path(root,"complete.rds"))
cat(format(Sys.time(),tz="UTC"), "completed", task, "\n")
