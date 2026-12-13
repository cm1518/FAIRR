# Four-chain square factor FAIR estimate, one target at a time.
# Call as Rscript --vanilla code/posterior.R monetary [2400000] [observed|proxy]
source("code/panel.R")
suppressPackageStartupMessages(library(FAIRR))
args <- commandArgs(trailingOnly = TRUE)
target <- args[1]
sweeps <- if (length(args) > 1L) as.integer(args[2]) else 2400000L
mode <- if (length(args) > 2L) args[3] else "observed"
stopifnot(target %in% c(targets, "bs"), sweeps %% 2L == 0L, sweeps >= 100L,
          mode %in% c("observed", "proxy"))
p <- load_panel()
observed <- mode == "observed"
id <- which(is.finite(p$z[, target]))
z <- units(p$z[id, target])
y <- scale(p$y[id, ])
sy <- attr(y, "scaled:scale")
anchors <- c("GDPC1", "PCECTPI")
imp <- fair_impact("dense", sign = c("factor2:latent1:positive" = 1,
                                     "factor2:latent1:negative" = 1))
signal <- if (observed) z else fair_proxy(z, reliability = 0.5, center = 0, scale = 1)
seed <- as.integer(912000 + 100 * match(target, c(targets, "bs")) + 10 * !observed)
thin <- max(1L, as.integer(sweeps / 2400))
tag <- paste(target, mode, sweeps, sep = "_")
log_warning <- function(w) {
  # Thin chains can exceed the stable range of the spectral ESS estimator.
  if (identical(conditionMessage(w), "The ESS has been capped to avoid unstable estimates."))
    invokeRestart("muffleWarning")
}
cat("Starting", tag, "at", format(Sys.time(), tz = "UTC"), "UTC\n")
run <- system.time(fit <- withCallingHandlers(factorfair(
  Y = y, Z = signal, r = 2L, anchors = anchors, H = 8L, asym = TRUE, K = 1L,
  impact = imp, shock_structure = "square", parameter_update = "joint",
  shock_update = "current", column_update = FALSE, transport_update = FALSE,
  iter = sweeps, warmup = as.integer(sweeps / 2), thin = thin, chains = 4L,
  cores = 4L, seed = seed, keep_draws = TRUE), warning = log_warning))
cat("Elapsed", run["elapsed"], "\n")
stopifnot(length(fit$draws) == 4L, identical(fit$data$shock_structure, "square"),
          identical(fit$data$anchors, anchors))
# Keep a compact, local cache of draws for the responses that enter the tables.
# This avoids distributing histories of readings or fitted data.
extract <- function(d) {
  keep <- unique(c(outcomes, anchors))
  d$loadings <- d$loadings[keep, , , drop = FALSE]
  d[c("a", "b", "c", "full_impact", "loadings")]
}
saved <- list(draws = lapply(fit$draws, extract), scales = sy,
              orientation = fit$diagnostics$orientation, seed = seed, data = fit$data,
              target = target, mode = mode, sweeps = sweeps, thin = thin,
              reference = fit$irf$signed_slope$mean[outcomes, , , , drop = FALSE])
saveRDS(saved, file.path("cache", paste0(tag, ".rds")), compress = FALSE)
print(saved$orientation)
source("code/extract.R")
out <- withCallingHandlers(extract_posterior(saved), warning = log_warning)
print(subset(out, check == "primary", c("series", "h", "mean", "rhat", "bulk", "tail", "pass")))
dest <- if (sweeps == 2400000L) "results" else "cache"
write.csv(out, file.path(dest, paste0("posterior_", tag, ".csv")), row.names = FALSE)
write.csv(data.frame(target, mode, chain = 1:4, seed = saved$data$chain_seeds, sweeps, thin,
                     saved$orientation), file.path(dest, paste0("orientation_", tag, ".csv")),
          row.names = FALSE)
cat("Finished", tag, "at", format(Sys.time(), tz = "UTC"), "UTC\n")
