# From the repository root, with FAIRR installed:
# Rscript --vanilla validation/proxy_fair/mc_longer_example.R [results_directory]
source("validation/proxy_fair/mc_fit.R")

args <- commandArgs(TRUE)
stopifnot(length(args) <= 1L)
directory <- if (length(args)) args[1L] else "validation/proxy_fair/results"
method <- "two_weak_estimated"
horizon <- 2L

contrast <- function(fit, family, example, multiplier) {
  cfg <- example$config
  series <- if (family == "scalar") "Y" else "series01"
  diag <- fit$proxy$contrast_diagnostics
  diag <- diag[diag$series == series & diag$horizon == horizon, ]
  stopifnot(nrow(diag) == 1L)
  if (family == "scalar") {
    values <- fit$fair$asymmetry$psi
    point <- function(x) x[horizon + 1L]
    divergences <- sum(fit$proxy$sampler_diagnostics$divergences)
  } else {
    values <- fit$irf$asymmetry
    point <- function(x) x[series, "target", as.character(horizon)]
    divergences <- NA_integer_
  }
  data.frame(family, method, design = "asymmetric", replication = 1L, series, horizon,
             data_seed = example$sample$data_seed, fit_seed = example$seed, multiplier,
             chains = cfg$chains, iter = cfg$iter * multiplier, warmup = cfg$warmup * multiplier,
             thin = cfg$thin, truth = example$sample$contrast[horizon + 1L],
             mean = point(values$mean), low90 = point(values$low90), high90 = point(values$high90),
             rhat = diag$rhat, ess_bulk = diag$ess_bulk, ess_tail = diag$ess_tail,
             divergences, row.names = NULL)
}

results <- lapply(c("scalar", "factor"), function(family) {
  example <- readRDS(file.path(directory, paste0("example-", family, ".rds")))
  cfg <- example$config
  stopifnot(identical(cfg$package, as.character(utils::packageVersion("FAIRR"))),
            cfg$stage == "report", cfg$chains == 4L, cfg$family == family,
            identical(example$sample, proxy_mc_data("asymmetric", 1L)),
            identical(example$seed, proxy_mc_seed(family, "asymmetric", 1L, method, FALSE)))
  baseline <- contrast(example$fit, family, example, 1L)
  fit <- proxy_mc_fit(example$sample, family, method, example$seed,
                      4L * cfg$iter, 4L * cfg$warmup, cfg$thin)
  extended <- contrast(fit, family, example, 4L)
  rbind(baseline, extended)
})
out <- do.call(rbind, results)
write.csv(out, file.path(directory, "longer_example.csv"), row.names = FALSE)
print(out[c("family", "multiplier", "mean", "low90", "high90", "rhat", "ess_bulk",
            "ess_tail", "divergences")], row.names = FALSE)
