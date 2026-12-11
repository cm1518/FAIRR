# Size a matched four-cell array from full-scale CRC confirmation pilots.
# Rscript --vanilla validation/large_panel_crc/plan.R PILOT_DIR PLANS_DIR \
#   DEADLINE_UTC ITER THIN CONCURRENT_FITS [AS_OF_UTC]
# ITER and THIN may be comma-separated pairs for observed and proxy fits.
# Supplying the recorded as-of time reproduces the original budget decision.
large_plan <- function(pilot_dir, plans_dir, deadline, iter, thin, slots, as_of) {
  stamp <- function(t) format(t, "%Y-%m-%dT%H:%M:%SZ", tz="UTC")
  methods <- c("oracle","two_weak_estimated")
  stopifnot(length(iter) %in% 1:2, length(thin) %in% 1:2)
  iter <- setNames(rep_len(iter,2L),methods)
  thin <- setNames(rep_len(thin,2L),methods)
  stopifnot(all(is.finite(iter)), all(iter == as.integer(iter)), all(iter > 0L),
            all(thin > 0L), all(iter %% (2L*thin) == 0L),
            slots >= 1L, slots == as.integer(slots), is.finite(as.numeric(as_of)),
            is.finite(as.numeric(deadline)))
  dirs <- file.path(pilot_dir,"checkpoints")
  if (!dir.exists(dirs)) dirs <- file.path(pilot_dir,paste0("pilot_",unique(iter)),"checkpoints")
  files <- list.files(dirs, pattern="[.]rds$",full.names=TRUE)
  records <- lapply(files,function(file) {
    x <- readRDS(file)
    cfg <- x$config
    s <- x$status
    if (!s$returned || !s$method %in% methods || !identical(s$stage,"pilot") || cfg$p != 245L || cfg$T != 271L ||
        cfg$r != 2L || cfg$H != 8L || cfg$chains != 4L || cfg$cores != 4L ||
        cfg$iter != iter[s$method] || cfg$warmup != cfg$iter/2 || cfg$thin != thin[s$method]) return(NULL)
    if (!all(c("job_id","task_id","host") %in% names(s)) ||
        !all(grepl("^[1-9][0-9]*$", c(s$job_id,s$task_id))) ||
        !nzchar(s$host) || !length(x$source) || anyNA(x$source)) {
      stop("Missing CRC run provenance for ",basename(file))
    }
    list(source=x$source,
         timing=cbind(s[c("truth","method","rep","elapsed","cpu_seconds","job_id","task_id","host")],
                      iter=cfg$iter,thin=cfg$thin,checkpoint=basename(file),md5=unname(tools::md5sum(file))))
  })
  records <- Filter(Negate(is.null),records)
  pilots <- do.call(rbind,lapply(records,"[[","timing"))
  accepted_sources <- lapply(records,"[[","source")
  truths <- c("symmetric","asymmetric")
  cells <- expand.grid(method=methods, truth=truths, stringsAsFactors=FALSE)
  if (is.null(pilots) || any(!is.finite(pilots$elapsed) | pilots$elapsed <= 0) ||
      nrow(merge(cells,unique(pilots[c("truth","method")]))) != nrow(cells)) {
    stop("A successful, matching full-size CRC timing is required for each of the four cells.")
  }
  if (anyDuplicated(pilots[c("job_id","task_id")]) ||
      !all(vapply(accepted_sources,identical,logical(1L),accepted_sources[[1L]]))) {
    stop("Confirmation pilots need distinct scheduler tasks and identical source fingerprints.")
  }
  # Use a worst-cell fit in every occupied slot. Allow 50% for node speed,
  # memory pressure and validation, plus a minute of task startup.
  conservative_fit <- ceiling(1.5*max(pilots$elapsed) + 60)
  seconds_left <- as.numeric(difftime(deadline,as_of,units="secs"))
  if (seconds_left <= 0 || seconds_left > 72*3600) {
    stop("Select a future cutoff within the three-day campaign budget.")
  }
  queue_reserve <- 12*3600
  # Only assume half the array throttle runs simultaneously. A queued job also
  # enforces the actual UTC deadline independently at the compute node.
  effective_width <- max(1L,floor(slots/2))
  waves <- floor(max(0,seconds_left - queue_reserve)/conservative_fit)
  precision_target <- 100L      # worst-case binomial Monte Carlo SE is 0.05
  reps <- min(precision_target, floor(waves*effective_width/nrow(cells)))
  if (reps < 1L) stop("Insufficient time for even one complete matched replication.")
  grid <- expand.grid(method=methods,truth=truths,replication=seq_len(reps),
                      stringsAsFactors=FALSE)
  grid <- data.frame(task_id=seq_len(nrow(grid)), truth=grid$truth, method=grid$method,
    replication=grid$replication, iter=unname(iter[grid$method]),
    warmup=as.integer(iter[grid$method]/2),thin=unname(thin[grid$method]),
    cores=4L,reserve_seconds=conservative_fit)
  budget <- data.frame(as_of_utc=stamp(as_of),deadline_utc=stamp(deadline),
    remaining_hours=seconds_left/3600,queue_and_collection_reserve_hours=queue_reserve/3600,
    pilot_max_seconds=max(pilots$elapsed),task_allowance_seconds=conservative_fit,
    concurrent_fit_limit=slots,concurrent_fits_budgeted=effective_width,
    planned_compute_hours=ceiling(nrow(grid)/effective_width)*conservative_fit/3600,
    replications_per_cell=reps,fits=nrow(grid),worst_case_mcse=sqrt(.25/reps))
  dir.create(plans_dir,recursive=TRUE,showWarnings=FALSE)
  paths <- file.path(plans_dir,c("production.tsv","budget.csv","confirmation_timings.csv"))
  if (any(file.exists(paths))) stop("Use a fresh plan directory to preserve the submitted configuration.")
  write.table(grid,paths[1L],sep="\t",quote=FALSE,row.names=FALSE)
  write.csv(budget,paths[2L],row.names=FALSE)
  write.csv(pilots,paths[3L],row.names=FALSE)
  print(budget,row.names=FALSE)
  invisible(grid)
}
if (sys.nframe()==0L) {
  a <- commandArgs(TRUE)
  stopifnot(length(a) %in% c(6L,7L))
  utc <- function(x) as.POSIXct(x,format="%Y-%m-%dT%H:%M:%SZ",tz="UTC")
  values <- function(x) as.integer(strsplit(x,",",fixed=TRUE)[[1]])
  large_plan(a[1],a[2],utc(a[3]),values(a[4]),values(a[5]),as.integer(a[6]),
             if(length(a)==7L) utc(a[7]) else Sys.time())
}
