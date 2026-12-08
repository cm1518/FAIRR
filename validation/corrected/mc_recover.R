# Rscript --vanilla validation/corrected/mc_recover.R [final_mc_dir] [recovery_dir] [workers]
# Refit K=2 calls that returned no complete results under the 180-second limit.
# Keep every default outcome intact and extend only the public timeout argument.
source("validation/corrected/mc_joint.R")
args <- commandArgs(trailingOnly = TRUE)
main_dir <- if (length(args)) args[1] else result_dir
out_dir <- if (length(args) >= 2L) args[2] else file.path(dirname(main_dir), "timeout_recovery")
workers <- if (length(args) >= 3L) as.integer(args[3]) else 2L
stopifnot(workers >= 1L)
check_build(FALSE, main_dir, "validation/corrected/mc_joint.R")
config <- read.csv(file.path(main_dir, "configuration.csv"))
iterations <- config$iterations
stopifnot(n == config$n, h == config$h, config$chains == 4L)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
status <- read.csv(file.path(main_dir, "status.csv"), stringsAsFactors = FALSE)
jobs <- status[status$design %in% c("two_humps", fifth) & !is.na(status$error) & nzchar(status$error), ]

recover <- function(i) {
  job <- jobs[i, ]
  sample <- make_sample(job$design, job$replication)
  stopifnot(sample$seed == job$data_seed, sample$K == 2L)
  # Call the original export explicitly with the default-run values and the extended timeout.
  method <- job$method
  fun <- getExportedValue("FAIRR", method)
  settings <- list(Y = sample$Y, Z = sample$Z, H = h, K = sample$K, asym = sample$asym,
                   iter = iterations, chains = config$chains, cores = 1L, adapt_delta = .95,
                   max_treedepth = 12L, sdpar = if (method == "exofair") 20 else 10, timeout = 900)
  if (method == "exofair") settings$priorvec <- c(.5, 2, 2, -.5, 7, 2)
  seed <- sample$seed + match(method, c("exofair","varfair"))
  stopifnot(seed == job$seed)
  set.seed(seed)
  fit <- NULL
  warnings <- character()
  start <- proc.time()[["elapsed"]]
  answer <- tryCatch(withCallingHandlers(do.call(fun, settings),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }, message = function(m) {
      if (startsWith(conditionMessage(m), "Estimation completed in ")) {
        frame <- which(vapply(seq_len(sys.nframe()), function(j) identical(sys.function(j), fun), logical(1)))
        if (length(frame)) fit <<- get("fit", sys.frame(tail(frame, 1)), inherits = FALSE)
      }
      invokeRestart("muffleMessage")
    }), error = identity)
  failed <- inherits(answer, "error")
  ans <- list(status = data.frame(method, side = "all", seed, elapsed = proc.time()[["elapsed"]] - start,
        error = if (failed) conditionMessage(answer) else "", warning = paste(unique(warnings), collapse = " | ")))
  if (!failed) {
    stopifnot(!is.null(fit))
    ans$detail <- joint_metrics(answer, fit, sample, method)
    ans$diagnostics <- joint_diagnostics(fit, method, sample)
    if (method == "varfair") {
      z <- answer$var$shocks$all
      observed <- tail(sample$Z, length(z))
      ans$shock <- data.frame(method, lag = n - length(z), correlation = cor(z, observed),
                              rmse = sqrt(mean((z - observed)^2)), recovered_sd = sd(z), observed_sd = sd(observed))
    }
  }
  keys <- job[c("design", "replication", "data_seed")]
  ans$status$default_error <- job$error
  ans$status$default_elapsed <- job$elapsed
  ans$status$default_timeout <- 180
  ans$status$recovery_timeout <- 900
  lapply(ans, function(x) if (!is.null(x)) cbind(keys[rep(1, nrow(x)), , drop = FALSE], x))
}
reports <- parallel::mclapply(seq_len(nrow(jobs)), recover, mc.cores = workers, mc.preschedule = FALSE,
                              mc.set.seed = FALSE)
if (any(vapply(reports, function(x) is.null(x) || inherits(x,"try-error"), logical(1)))) {
  stop("A recovery harness invocation failed before recording the public-call outcome.")
}
for (name in c("status", "detail", "diagnostics", "shock")) {
  x <- stack(reports, name)
  if (!is.null(x)) write.csv(x, file.path(out_dir, paste0(name, ".csv")), row.names = FALSE)
}
if (!nrow(jobs)) write.csv(jobs, file.path(out_dir, "status.csv"), row.names = FALSE)
if (nrow(jobs)) {
  original <- read.csv(file.path(main_dir, "estimates.csv"))
  extra <- stack(reports, "detail")
  affected <- unique(jobs[c("design","method")])
  rows <- list()
  for (i in seq_len(nrow(affected))) {
    label <- affected[i, ]
    select <- function(x) {
      if (is.null(x)) return(NULL)
      x[x$design == label$design & x$method == label$method & grepl("^h[0-9]+$", x$target) &
          x$side %in% c("positive", "negative", "symmetric"), ]
    }
    raw <- select(original)
    recovered <- select(extra)
    attempts <- sum(status$design == label$design & status$method == label$method)
    for (setting in c("primary_default", "supplemented_900s")) {
      full <- if (setting == "primary_default") raw else rbind(raw, recovered)
      for (side in unique(full$side)) {
        x <- full[full$side == side, ]
        np <- length(unique(x$replication))
        cover <- with(x, lower <= truth & truth <= upper)
        rows[[length(rows)+1L]] <- cbind(label, setting, side, attempted = attempts, returned = np,
            rmse_returned = sqrt(mean((x$estimate - x$truth)^2)),
            coverage_returned = mean(cover), covered_and_returned = mean(cover) * np / attempts)
      }
    }
  }
  if (length(rows)) write.csv(do.call(rbind, rows), file.path(out_dir, "sensitivity.csv"), row.names = FALSE)
}
