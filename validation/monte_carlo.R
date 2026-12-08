# Run from the checkout with the source-built FAIRR library on .libPaths().
# Rscript --vanilla validation/monte_carlo.R [replications per design] [workers]
# Run first with 8 replications and then with 64. Completed pairs are reused.
# Set FAIR_MC_ITER to override the package default of 2000 iterations per chain.
# FAIR_MC_DEADLINE is an optional absolute Unix time limit for launching pairs.
# FAIR_MC_DIR may override the output directory (e.g., for another configuration).

designs <- c("one_hump", "two_humps", "symmetric_split", "asymmetric_split")
n <- 200L
h <- 12L
iterations <- as.integer(Sys.getenv("FAIR_MC_ITER", "2000"))
result_dir <- Sys.getenv("FAIR_MC_DIR", "validation/results/mc")

basis <- function(par) {
  par[1] * exp(-0.5 * ((0:h - par[2]) / par[3])^2)
}

make_sample <- function(design, replication) {
  d <- match(design, designs)
  seed <- 175988L + 10000L * d + 4L * replication
  set.seed(seed)
  z <- rnorm(n + h)
  noise <- rnorm(n)
  first <- c(1, 3, 1.5)
  second <- c(-0.8, 8, 1.2)
  pos <- basis(first)
  if (d == 2L) pos <- pos + basis(second)
  neg <- if (d == 4L) basis(c(0.6, 6, 1.2)) else pos
  # Generate all dates including the first H responses with independent presample shocks.
  y <- vapply(seq_len(n), function(t) {
    lags <- z[h + t - 0:h]
    sum(pos * pmax(lags, 0) + neg * pmin(lags, 0))
  }, numeric(1)) + noise
  list(Y = y, Z = tail(z, n), positive = pos, negative = neg,
       positive_par = if (d == 2L) c(first, second) else first,
       negative_par = if (d == 4L) c(0.6, 6, 1.2) else first,
       K = if (d == 2L) 2L else 1L, asym = d >= 3L, seed = seed)
}

metrics <- function(target, truth, estimate, lower, upper) {
  data.frame(target, truth = unname(truth), estimate = unname(estimate),
             lower = unname(lower), upper = unname(upper), stringsAsFactors = FALSE)
}

summarize_draws <- function(target, truth, x) {
  limits <- quantile(x, c(.025, .975), names = FALSE)
  metrics(target, truth, mean(x), limits[1], limits[2])
}

fit_metrics <- function(summary, fit, sample, side) {
  negative <- side == "negative"
  sign <- if (negative) -1 else 1
  truth <- if (negative) -sample$negative else sample$positive
  psi <- summary$psi
  # Negative regressors carry their sign. Reverse interval endpoints for a -1 shock.
  lower <- if (negative) -psi$high else psi$low
  upper <- if (negative) -psi$low else psi$high
  horizon <- metrics(paste0("h", 0:h), truth, sign * psi$mean, lower, upper)
  p <- summary$params
  par_truth <- if (negative) sample$negative_par else sample$positive_par
  # Basis coefficients always refer to slopes per signed regressor unit.
  param <- metrics(names(p$mean), par_truth, p$mean, p$low, p$high)
  draws <- sign * rstan::extract(fit, pars = "psi")$psi
  peak <- max.col(abs(draws), ties.method = "first")
  true_peak <- which.max(abs(truth))
  rbind(horizon, param,
        summarize_draws("cumulative", sum(truth), rowSums(draws)),
        summarize_draws("peak_height", truth[true_peak], draws[cbind(seq_len(nrow(draws)), peak)]),
        summarize_draws("peak_horizon", true_peak - 1L, peak - 1L))
}

chain_diagnostics <- function(fit) {
  params <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  draws <- as.array(fit)
  measures <- posterior::summarise_draws(posterior::as_draws_array(draws),
    "rhat", "ess_bulk", "ess_tail", .cores = 1L)
  bound <- function(x, fun) if (all(is.finite(x))) fun(x) else NA_real_
  data.frame(chains = length(params), draws = sum(vapply(params, nrow, integer(1))),
             divergences = sum(vapply(params, function(p) sum(p[, "divergent__"]), numeric(1))),
             depth_hits = sum(vapply(params, function(p) sum(p[, "treedepth__"] >= 12L), numeric(1))),
             min_ebfmi = min(vapply(params, function(p) {
               mean(diff(p[, "energy__"])^2) / var(p[, "energy__"])
             }, numeric(1))),
             nonfinite_rhat = sum(!is.finite(measures$rhat)),
             nonfinite_bulk = sum(!is.finite(measures$ess_bulk)),
             nonfinite_tail = sum(!is.finite(measures$ess_tail)),
             max_rhat = bound(measures$rhat, max), min_bulk_ess = bound(measures$ess_bulk, min),
             min_tail_ess = bound(measures$ess_tail, min))
}

run_wrapper <- function(method, sample) {
  start <- proc.time()[["elapsed"]]
  warnings <- character()
  fits <- list()
  fun <- getExportedValue("FAIRR", method)
  args <- list(Y = sample$Y, Z = sample$Z, H = h, K = sample$K, asym = sample$asym,
               iter = iterations, chains = 4L, cores = 1L)
  if (method == "exofair" && sample$K == 2L) args$priorvec <- c(.5, 2, 2, -.5, 7, 2)
  seed <- sample$seed + match(method, c("exofair", "varfair"))
  set.seed(seed)
  # The exports discard their stanfit objects. Read them in a message handler
  # while the unmodified export is returning, before local bindings go out of scope.
  answer <- tryCatch(withCallingHandlers(do.call(fun, args),
    message = function(m) {
      if (startsWith(conditionMessage(m), "Estimation completed in ")) {
        i <- which(vapply(seq_len(sys.nframe()),
                          function(i) identical(sys.function(i), fun), logical(1)))
        if (length(i)) {
          frame <- sys.frame(tail(i, 1))
          names <- if (sample$asym) c(positive = "pfit", negative = "nfit") else c(symmetric = "fit")
          fits <<- lapply(names, get, envir = frame, inherits = FALSE)
        }
      }
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = identity)
  seconds <- proc.time()[["elapsed"]] - start
  if (inherits(answer, "error")) {
    return(list(status = data.frame(method, side = "all", seed, elapsed = seconds,
                error = conditionMessage(answer), warning = paste(unique(warnings), collapse = " | "))))
  }
  if (!length(fits)) stop("Successful wrapper returned without live stanfit capture")
  data <- if (sample$asym) answer$fair else list(symmetric = answer$fair)
  detail <- lapply(names(fits), function(side) {
    transform(fit_metrics(data[[side]], fits[[side]], sample, side), method = method, side = side)
  })
  diagnostic <- lapply(names(fits), function(side) {
    cbind(data.frame(method, side), chain_diagnostics(fits[[side]]))
  })
  # VAR coefficients are population responses to a one-SD innovation. Z has unit population variance.
  shock <- NULL
  if (method == "varfair") {
    recovered <- answer$var$shocks$all
    observed <- tail(sample$Z, length(recovered))
    shock <- data.frame(method, lag = n - length(recovered),
                        correlation = cor(recovered, observed), rmse = sqrt(mean((recovered - observed)^2)),
                        recovered_sd = sd(recovered), observed_sd = sd(observed))
  }
  list(status = data.frame(method, side = "all", seed, elapsed = seconds, error = "",
                           warning = paste(unique(warnings), collapse = " | ")),
       diagnostics = do.call(rbind, diagnostic), detail = do.call(rbind, detail),
       shock = shock)
}

joint_benchmark <- function(sample) {
  # Independent, unrestricted OLS of Y on both signed lag blocks and an intercept.
  # Use identical complete lag windows to exofair; supply the true observed shocks.
  z <- embed(sample$Z, h + 1L)
  x <- cbind(1, pmax(z, 0), pmin(z, 0))
  fit <- lm.fit(x, tail(sample$Y, nrow(x)))
  stopifnot(fit$rank == ncol(x))
  coef <- fit$coefficients
  s <- sqrt(crossprod(fit$residuals)[1] / fit$df.residual)
  se <- s * sqrt(diag(chol2inv(chol(crossprod(x)))))
  width <- qt(.975, fit$df.residual) * se
  out <- lapply(c("positive", "negative"), function(side) {
    positive <- side == "positive"
    idx <- 2L + 0:h + if (positive) 0L else h + 1L
    estimate <- if (positive) coef[idx] else -coef[idx]
    truth <- if (positive) sample$positive else -sample$negative
    transform(metrics(paste0("h", 0:h), truth, estimate, estimate - width[idx], estimate + width[idx]),
              method = "joint_ols", side = side)
  })
  list(detail = do.call(rbind, out))
}

stack <- function(parts, name) do.call(rbind, lapply(parts, "[[", name))

checkpoint <- function(design, replication) {
  file.path(result_dir, "checkpoints", sprintf("%s-%03d.rds", design, replication))
}

run_pair <- function(design, replication) {
  sample <- make_sample(design, replication)
  fits <- lapply(c("exofair", "varfair"), run_wrapper, sample = sample)
  if (sample$asym) fits[[3]] <- joint_benchmark(sample)
  out <- lapply(c("status", "detail", "diagnostics", "shock"), function(name) {
    rows <- stack(fits, name)
    if (!is.null(rows)) cbind(data.frame(design, replication, data_seed = sample$seed)[
                         rep(1L, nrow(rows)), , drop = FALSE], rows)
  })
  names(out) <- c("status", "detail", "diagnostics", "shock")
  path <- checkpoint(design, replication)
  tmp <- tempfile(tmpdir = dirname(path))
  saveRDS(out, tmp)
  stopifnot(file.rename(tmp, path))
  TRUE
}

aggregate_results <- function() {
  paths <- list.files(file.path(result_dir, "checkpoints"), pattern = "\\.rds$", full.names = TRUE)
  if (!length(paths)) return(invisible(NULL))
  pairs <- lapply(paths, readRDS)
  output <- function(x, name) {
    if (!is.null(x)) write.csv(x, file.path(result_dir, paste0(name, ".csv")), row.names = FALSE)
  }
  for (name in c("status", "diagnostics", "shock")) output(stack(pairs, name), name)
  detail <- stack(pairs, "detail")
  if (is.null(detail)) return(invisible(NULL))
  output(detail, "estimates")
  groups <- split(detail, interaction(detail$design, detail$method, detail$side, detail$target, drop = TRUE))
  summary <- lapply(groups, function(x) {
    e <- x$estimate - x$truth
    ok <- is.finite(e) & is.finite(x$lower) & is.finite(x$upper)
    if (!all(ok)) stop("Nonfinite estimates or interval endpoints in a successful fit")
    covered <- x$lower <= x$truth & x$truth <= x$upper
    ci <- binom.test(sum(covered), nrow(x))$conf.int
    rmse <- sqrt(mean(e^2))
    cbind(x[1, c("design", "method", "side", "target", "truth")],
          n = nrow(x), bias = mean(e), bias_mcse = sd(e) / sqrt(length(e)), rmse = rmse,
          rmse_mcse = if (rmse > 0) sd(e^2) / (2 * rmse * sqrt(length(e))) else 0,
          coverage = mean(covered), coverage_lo = ci[1], coverage_hi = ci[2])
  })
  output(do.call(rbind, summary), "summary")
}

main <- function() {
  argv <- commandArgs(trailingOnly = TRUE)
  reps <- if (length(argv)) as.integer(argv[1]) else 8L
  workers <- if (length(argv) >= 2L) as.integer(argv[2]) else 4L
  stopifnot(reps >= 1L, workers >= 1L, iterations >= 4L)
  dir.create(file.path(result_dir, "checkpoints"), showWarnings = FALSE, recursive = TRUE)
  version <- function(p) as.character(utils::packageVersion(p))
  config <- data.frame(n, h, chains = 4L, iterations, FAIRR = version("FAIRR"),
                       rstan = version("rstan"), R = R.version.string,
                       runner_md5 = unname(tools::md5sum("validation/monte_carlo.R")))
  manifest <- file.path(result_dir, "configuration.csv")
  if (file.exists(manifest)) {
    stopifnot(identical(read.csv(manifest, colClasses = "character"), data.frame(lapply(config, as.character))))
  } else write.csv(config, manifest, row.names = FALSE)
  deadline <- as.numeric(Sys.getenv("FAIR_MC_DEADLINE", "Inf"))
  tasks <- expand.grid(design = designs, replication = seq_len(reps), stringsAsFactors = FALSE)
  tasks <- tasks[!file.exists(checkpoint(tasks$design, tasks$replication)), , drop = FALSE]
  # Load the compiled package before forking. Each worker runs its chains sequentially.
  loadNamespace("FAIRR")
  loadNamespace("posterior")
  if (nrow(tasks)) for (first in seq.int(1L, nrow(tasks), by = workers)) {
    if (as.numeric(Sys.time()) >= deadline) break
    ids <- seq.int(first, min(first + workers - 1L, nrow(tasks)))
    exits <- parallel::mclapply(ids, function(i) run_pair(tasks$design[i], tasks$replication[i]),
                                mc.cores = min(length(ids), workers), mc.set.seed = FALSE)
    if (any(vapply(exits, function(x) !isTRUE(x), logical(1)))) {
      stop("A worker failed before writing its checkpoint: ", paste(exits, collapse = " | "))
    }
    cat("Completed", paste(tasks$design[ids], tasks$replication[ids], collapse = ", "), "\n")
    flush.console()
  }
  aggregate_results()
}

if (sys.nframe() == 0L) main()
