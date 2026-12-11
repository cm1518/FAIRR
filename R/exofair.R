#' Estimate Gaussian FAIR models with observed or proxy-measured shocks
#'
#' Estimates a conditional distributed-lag model at horizons zero through H.
#' @param Y A finite univariate numeric outcome.
#' @param Z A finite univariate numeric shock aligned by date with Y, or a
#'   [fair_proxy()] specification for one standardized latent shock. The
#'   proxy likelihood uses the signed latent innovations and jointly estimates
#'   uncertainty about their signs, measurement scales and FAIR responses.
#' @param H Positive integer. Maximum lag, including the impact at horizon zero.
#' @param K Number of Gaussian basis functions, either one or two.
#' @param priorvec Finite prior centers in the order a, b, c for each basis
#'   function. Both signed slopes use these centers in an asymmetric fit.
#' @param detrend Use 0 for levels, 1 for log differences, or 2 for an intercept
#'   and linear trend. Log differences use shocks dated at the end of each
#'   difference. The trend is partialled from both outcome and lag regressors
#'   on the complete likelihood sample.
#' @param asym If TRUE, jointly fit positive and negative signed shock lags.
#' @param sdpar Positive prior standard deviation for Gaussian centers and widths.
#' @param cores Number of sampling cores, limited by the number of chains.
#' @param chains Number of Stan chains.
#' @param iter Total iterations per chain, including warmup.
#' @param adapt_delta Stan target acceptance probability.
#' @param max_treedepth Maximum Stan tree depth.
#' @param timeout Time limit in seconds for sampling.
#' @param keep_draws Include the post-warmup FAIR parameter and curve draws
#'   as an array indexed by iteration, chain and Stan parameter.
#' @return A list with posterior means and pointwise 95 percent intervals in
#'   `fair`, a Stan summary in `stan`, and the transformed series in `data`.
#'   An asymmetric fit returns `fair$positive` and `fair$negative` with
#'   coefficient and signed-slope summaries. Each contains `unit_response` for
#'   the effect of a +1 or -1 shock, respectively. `fair$asymmetry$psi` is the
#'   positive minus negative slope. For K=1, `fair$asymmetry$peak` gives the
#'   mean and 90 percent interval of the paired amplitude difference. The
#'   summaries in `positive.stan` and `negative.stan` refer to the same fit.
#'   Proxy fits also return `proxy` with the shock history in standard
#'   deviation units, sign probabilities and measurement summaries. The
#'   asymmetric proxy fit includes pointwise 90 percent slope-difference
#'   limits in `fair$asymmetry$psi` and per-horizon chain diagnostics.
#' @export
#' @import rstan
#' @importFrom R.utils withTimeout
#' @importMethodsFrom rstan extract
exofair <- function(Y, Z, H, K = 1, priorvec = c(1, 1, 1), detrend = 0,
                    asym = FALSE, sdpar = 20, cores = NA, chains = 4, iter = 2000,
                    adapt_delta = 0.95, max_treedepth = 12, timeout = 180,
                    keep_draws = FALSE) {
  start_time <- Sys.time()
  if (!is.logical(keep_draws) || length(keep_draws) != 1L || is.na(keep_draws))
    stop("keep_draws must be TRUE or FALSE.")
  if (inherits(Z, "fair_proxy")) {
    return(fair_exo_proxy(Y, Z, H, K, priorvec, detrend, asym, sdpar, cores,
                          chains, iter, adapt_delta, max_treedepth, timeout, keep_draws))
  }
  y <- fair_series(Y, "Y")
  shock <- fair_series(Z, "Z")
  fair_validate(y, shock, H, K, asym, sdpar)
  detrend <- fair_integer(detrend, "detrend", 0, 2)
  nuisance <- NULL
  if (detrend == 1L) {
    if (any(y <= 0)) stop("Log differences require strictly positive Y.")
    y <- diff(log(y))
    shock <- shock[-1L]
  }
  y_report <- y
  if (detrend == 2L) {
    nuisance <- cbind(1, seq_along(y))
    y_report <- stats::lm.fit(nuisance, y)$residuals
  }
  sdata <- fair_data(y, shock, H, K, asym, nuisance, priorvec, sdpar, stats::sd(y_report))
  fit <- fair_sample(sdata, chains, cores, iter, adapt_delta, max_treedepth, timeout)
  out <- fair_output(fit, sdata)
  out$data <- if (asym) list(Y = y_report, neg.Z = pmin(shock, 0), pos.Z = pmax(shock, 0)) else
    list(Y = y_report, Z = shock)
  if (asym) out <- out[c("fair", "negative.stan", "positive.stan", "data", "stan")]
  if (keep_draws) out$draws <- fair_scalar_draws(fit)
  message("Estimation completed in ", round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 2), " seconds.")
  out
}
