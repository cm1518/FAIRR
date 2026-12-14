# Run from the FAIRR repository root in a fresh R session.
#   source("paper/us_mixing/run-monetary.R")
#   monetary_results()         # read the archived estimates in the slides
#   fit <- run_monetary()      # short test after input preparation, see README.md
#
# The original CRC job used eight worker processes within each chain.
# In the package, cores parallelizes chains. A full run can take many hours.
#   fit <- run_monetary(production = TRUE, cores = 4L)
#   annual_gaps(fit)            # compute the two gaps from the new fit
#
# Use the optional project library when no installed FAIRR is available.
if (dir.exists("paper/cache/R-library") && !length(find.package("FAIRR", quiet = TRUE))) {
  .libPaths(c("paper/cache/R-library", .libPaths()))
}

monetary_results <- function() {
  tab <- read.csv("paper/slides/monetary/results/responses.csv")
  subset(tab, method == "tempered" & kind == "gap" & h == 3 &
           series %in% c("GDPC1", "UNRATE"),
         select = c(series, mean, lo, hi, rhat, bulk, tail))
}

run_monetary <- function(production = FALSE, cores = 1L, input = NULL) {
  stopifnot(is.logical(production), length(production) == 1L, !is.na(production))
  # Inputs used by the CRC study, with stationary and standardized series.
  if (is.null(input)) {
    paths <- file.path("paper/cache", c("us-input.rds", "mix-stage/input.rds",
                                        "new-us-stage/input.rds", "us-stage/input.rds"))
    input <- paths[file.exists(paths)][1L]
  }
  if (is.na(input) || !file.exists(input)) {
    stop("Prepare the monetary inputs as described in paper/us_mixing/README.md or supply input = <path to input.rds>.")
  }
  x <- readRDS(input)$monetary
  stopifnot(identical(dim(x$y), c(155L, 209L)), identical(rownames(x$y), names(x$z)))

  # Read the calibrated temperatures, preserving their exact binary values.
  grid <- read.csv("paper/us_mixing/results/temperatures.csv")
  g <- subset(grid, target == "monetary" & method == "tempered")
  beta <- c(g$cold_hex, tail(g$hot_hex, 1L))
  stopifnot(identical(g$edge, 1:95), length(beta) == 96L, all(diff(beta) < 0),
            beta[1] == 1, beta[96] == 0)

  # The monetary shock is observed. Normalize the second shock by requiring
  # both its impact slopes on the inflation factor to be positive.
  impact <- FAIRR::fair_impact("dense", sign = c(
    "factor2:latent1:positive" = 1, "factor2:latent1:negative" = 1
  ))
  if (!production) message("Short code check only. Use monetary_results() for the slide estimates.")
  sample_panel <- function() FAIRR::factorfair(
    Y = x$y, Z = x$z, r = 2L, anchors = c("GDPC1", "PCECTPI"),
    H = 8L, K = 1L, asym = TRUE, shock_structure = "square", impact = impact,
    impact_update = "elliptical", parameter_update = "coupled",
    inverse_temperatures = beta, chains = 4L, cores = cores,
    iter = if (production) 2400000L else 100L,
    warmup = if (production) 1200000L else 50L,
    thin = if (production) 1000L else 1L,
    seed = x$seeds[1], keep_draws = TRUE
  )
  # Only for the very short demonstration, report repeated warnings from
  # posterior::ess_* as one warning. Keep every warning in a production run.
  capped <- 0L
  fit <- withCallingHandlers(sample_panel(), warning = function(w) {
    if (!production && identical(conditionMessage(w),
        "The ESS has been capped to avoid unstable estimates.")) {
      capped <<- capped + 1L
      invokeRestart("muffleWarning")
    }
  })
  if (capped > 0L) {
    warning("Short demonstration only. Effective sample sizes were capped in ",
            capped, " diagnostic calculations. Do not use these draws for inference.",
            call. = FALSE)
  }
  stopifnot(identical(fit$data$chain_seeds, x$seeds),
            length(fit$diagnostics$tempering) == 4L,
            all(is.finite(fit$irf$unit_response$mean)))
  fit$data$series_sd <- attr(x$y, "scaled:scale")
  fit
}

annual_gaps <- function(fit) {
  # Use each draw's own loadings, sum horizons 0 to 3 and restore units.
  # The response to a negative unit shock is minus its signed slope.
  source("paper/code/extract.R", local = TRUE)
  series <- c("GDPC1", "UNRATE")
  scale <- fit$data$series_sd[series]
  stopifnot(length(scale) == 2L, all(is.finite(scale)), length(fit$draws) == 4L)
  values <- lapply(fit$draws, function(d) {
    d$loadings <- d$loadings[series, , , drop = FALSE]
    slopes <- one_kernel(d)
    gap <- slopes[, 1, 1, 1:4, ] - slopes[, 1, 2, 1:4, ]
    sweep(apply(gap, c(1, 3), sum), 1, scale, "*")
  })
  tab <- do.call(rbind, lapply(series, function(s) {
    mat <- do.call(cbind, lapply(values, function(v) v[s, ]))
    data.frame(series = s, posterior_summary(mat))
  }))
  tab[c("series", "mean", "lo", "hi", "rhat", "bulk", "tail", "pass")]
}
