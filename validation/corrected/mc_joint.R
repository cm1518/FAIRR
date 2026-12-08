# Rscript --vanilla validation/corrected/mc_joint.R 64 4
# Use the library containing the corrected package. FAIR_MC_DIR overrides the output.
source("validation/corrected/mc_designs.R")
designs <- c(original_designs, fifth)
result_dir <- Sys.getenv("FAIR_MC_DIR", "validation/corrected/results/final_mc")

assert_summary <- function(production, x) {
  actual <- c(production$mean, production$low, production$high)
  expected <- c(colMeans(x), apply(x, 2, quantile, .025), apply(x, 2, quantile, .975))
  stopifnot(isTRUE(all.equal(as.numeric(actual), as.numeric(expected), tolerance = 1e-9)))
}

joint_metrics <- function(answer, fit, sample, method) {
  post <- rstan::extract(fit, pars = c("psi", "a", "b", "c", "sigma"))
  sides <- if (sample$asym) c("positive", "negative") else "symmetric"
  stopifnot(identical(dim(post$psi)[2:3], c(length(sides), h + 1L)))
  out <- list()
  for (s in seq_along(sides)) {
    side <- sides[s]
    negative <- side == "negative"
    mult <- if (negative) -1 else 1
    slope <- if (negative) sample$negative else sample$positive
    truth <- mult * slope
    raw <- post$psi[, s, ]
    response <- mult * raw
    result <- if (sample$asym) answer$fair[[side]] else answer$fair
    assert_summary(result$psi, raw)
    if (sample$asym) assert_summary(result$unit_response, response)
    unit <- if (sample$asym) result$unit_response else result$psi
    horizon <- metrics(paste0("h", 0:h), truth, unit$mean, unit$low, unit$high)
    signed <- metrics(paste0("signed_h", 0:h), slope, result$psi$mean, result$psi$low, result$psi$high)
    p <- result$params
    param <- metrics(names(p$mean), if (negative) sample$negative_par else sample$positive_par,
                     p$mean, p$low, p$high)
    peak <- max.col(abs(response), ties.method = "first")
    true_peak <- which.max(abs(truth))
    out[[side]] <- transform(rbind(horizon, signed, param,
      summarize_draws("cumulative", sum(truth), rowSums(response)),
      summarize_draws("peak_height", truth[true_peak], response[cbind(seq_len(nrow(raw)), peak)]),
      summarize_draws("peak_horizon", true_peak - 1L, peak - 1L)), side = side)
  }
  out$shared <- transform(summarize_draws("sigma", 1, post$sigma), side = "shared")
  if (sample$asym) {
    delta <- post$psi[, 1, ] - post$psi[, 2, ]
    asymmetry <- answer$fair$asymmetry
    assert_summary(asymmetry$psi, delta)
    truth <- sample$positive - sample$negative
    out$contrast <- transform(metrics(paste0("h", 0:h), truth, asymmetry$psi$mean,
                                      asymmetry$psi$low, asymmetry$psi$high), side = "contrast")
    if (sample$K == 1L) {
      amplitude <- post$a[, 1, 1] - post$a[, 2, 1]
      peak <- asymmetry$peak
      q <- unname(quantile(amplitude, c(.05, .95)))
      stopifnot(isTRUE(all.equal(unname(c(peak$mean, peak$low90, peak$high90)),
                                 c(mean(amplitude), q), tolerance = 1e-9)))
      out$amplitude <- transform(metrics("amplitude_difference_90",
        sample$positive_par[1] - sample$negative_par[1], peak$mean, peak$low90, peak$high90),
        side = "contrast")
    }
  }
  transform(do.call(rbind, out), method = method)[c("target", "truth", "estimate", "lower", "upper", "method", "side")]
}

joint_diagnostics <- function(fit, method, sample) {
  diag <- chain_diagnostics(fit)
  assess <- function(pars) {
    a <- rstan::extract(fit, pars = pars, permuted = FALSE, inc_warmup = FALSE)
    draws <- posterior::summarise_draws(posterior::as_draws_array(a), "rhat", "ess_bulk", "ess_tail")
    c(rhat = max(draws$rhat), bulk = min(draws$ess_bulk), tail = min(draws$ess_tail))
  }
  psi <- assess("psi")
  components <- assess(c("a", "b", "c"))
  cbind(data.frame(method, side = if (sample$asym) "joint" else "symmetric"), diag,
        curve_rhat = psi[1], curve_bulk = psi[2], curve_tail = psi[3],
        component_rhat = components[1], component_bulk = components[2], component_tail = components[3])
}

run_wrapper <- function(method, sample) {
  args <- list(Y = sample$Y, Z = sample$Z, H = h, K = sample$K, asym = sample$asym,
               iter = iterations, chains = 4L, cores = 1L, adapt_delta = .95, max_treedepth = 12L,
               sdpar = if (method == "exofair") 20 else 10)
  if (method == "exofair" && sample$K == 2L) args$priorvec <- c(.5, 2, 2, -.5, 7, 2)
  fun <- getExportedValue("FAIRR", method)
  seed <- sample$seed + match(method, c("exofair", "varfair"))
  set.seed(seed)
  fit <- NULL
  warnings <- character()
  start <- proc.time()[["elapsed"]]
  answer <- tryCatch(withCallingHandlers(do.call(fun, args),
    message = function(m) {
      if (startsWith(conditionMessage(m), "Estimation completed in ")) {
        idx <- which(vapply(seq_len(sys.nframe()), function(i) identical(sys.function(i), fun), logical(1)))
        if (length(idx)) fit <<- get("fit", sys.frame(tail(idx, 1)), inherits = FALSE)
      }
      invokeRestart("muffleMessage")
    }, warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = identity)
  failed <- inherits(answer, "error")
  status <- data.frame(method, side = "all", seed, elapsed = proc.time()[["elapsed"]] - start,
                       error = if (failed) conditionMessage(answer) else "",
                       warning = paste(unique(warnings), collapse = " | "))
  if (failed) return(list(status = status))
  if (is.null(fit)) stop("Instrumentation did not capture the completed FAIRjoint fit.")
  shock <- NULL
  if (method == "varfair") {
    z <- answer$var$shocks$all
    observed <- tail(sample$Z, length(z))
    shock <- data.frame(method, lag = n - length(z), correlation = cor(z, observed),
                        rmse = sqrt(mean((z - observed)^2)), recovered_sd = sd(z), observed_sd = sd(observed))
  }
  list(status = status, detail = joint_metrics(answer, fit, sample, method),
       diagnostics = joint_diagnostics(fit, method, sample), shock = shock)
}

if (sys.nframe() == 0L) {
  check_build(FALSE, result_dir, "validation/corrected/mc_joint.R")
  args <- commandArgs(trailingOnly = TRUE)
  reps <- if (length(args)) as.integer(args[1]) else 64L
  workers <- if (length(args) > 1L) as.integer(args[2]) else 4L
  stopifnot(reps >= 1L, workers >= 1L, iterations >= 4L)
  config <- data.frame(n, h, chains = 4L, iterations, FAIRR = as.character(packageVersion("FAIRR")),
                       rstan = as.character(packageVersion("rstan")), R = R.version.string)
  manifest <- file.path(result_dir, "configuration.csv")
  if (file.exists(manifest)) {
    stopifnot(identical(read.csv(manifest, colClasses = "character"), data.frame(lapply(config, as.character))))
  } else write.csv(config, manifest, row.names = FALSE)
  dir.create(file.path(result_dir, "checkpoints"), showWarnings = FALSE, recursive = TRUE)
  queue <- expand.grid(design = designs, replication = seq_len(reps), stringsAsFactors = FALSE)
  queue <- queue[!file.exists(checkpoint(queue$design, queue$replication)), , drop = FALSE]
  if (nrow(queue)) {
    done <- parallel::mclapply(seq_len(nrow(queue)), function(i) {
      ok <- run_pair(queue$design[i], queue$replication[i])
      cat("Completed", queue$design[i], queue$replication[i], "\n")
      ok
    }, mc.preschedule = FALSE, mc.set.seed = FALSE, mc.cores = workers)
    stopifnot(all(vapply(done, isTRUE, logical(1))))
  }
  aggregate_results()
}
