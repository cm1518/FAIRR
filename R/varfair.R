#' Estimate Gaussian FAIR models with a recursively identified VAR shock
#'
#' Fits a trend-only VAR ordered Z, X (if supplied), Y, with lag length
#' selected by AIC. The FAIR likelihood conditions on the estimated shocks
#' and on Gaussian prior centers estimated from the VAR response.
#' @inheritParams exofair
#' @param Z Finite observed series ordered first in the recursive VAR.
#' @param X Optional finite numeric control matrix with one row per date.
#'   FAIR adjusts for an intercept and these controls. Without X, it adjusts
#'   for an intercept and a linear time trend.
#' @param maxvarlag Maximum candidate VAR lag order.
#' @param varci Compute bootstrap intervals for the VAR impulse response.
#' @param varboot Number of VAR bootstrap replications when varci is TRUE.
#' @param spanloess Positive smoothing span for the VAR prior. Short IRFs use
#'   observed ordinates when a local quadratic fit is underdetermined. For K=2
#'   the prior requires two distinct signed extrema, including eligible ends.
#' @return The FAIR and Stan summaries described in [exofair()], together with
#'   `var` containing the orthogonalized IRF, its optional 95 percent bootstrap
#'   limits, identified shocks and prior centers. `data` holds the input series.
#' @export
#' @import rstan
#' @importFrom vars VAR VARselect irf
#' @importFrom R.utils withTimeout
#' @importMethodsFrom rstan extract
varfair <- function(Y, Z, X = NULL, H, K = 1, asym = FALSE, maxvarlag = 12,
                    varci = FALSE, varboot = 500, spanloess = 0.5, sdpar = 10,
                    cores = NA, chains = 4, iter = 2000, adapt_delta = 0.95,
                    max_treedepth = 12, timeout = 180) {
  start_time <- Sys.time()
  y <- fair_series(Y, "Y")
  z <- fair_series(Z, "Z")
  fair_validate(y, z, H, K, asym, sdpar)
  if (!is.logical(varci) || length(varci) != 1L || is.na(varci)) stop("varci must be TRUE or FALSE.")
  if (!is.numeric(spanloess) || length(spanloess) != 1L || !is.finite(spanloess) || spanloess <= 0) {
    stop("spanloess must be a positive finite number.")
  }
  if (varci) varboot <- fair_integer(varboot, "varboot", 1L)
  maxvarlag <- fair_integer(maxvarlag, "maxvarlag", 1L)
  if (is.null(X)) {
    nuisance <- cbind(1, seq_along(y))
  } else {
    X <- as.matrix(X)
    if (!is.numeric(X) || nrow(X) != length(y) || ncol(X) < 1L || any(!is.finite(X))) {
      stop("X must be a finite numeric matrix with one row per observation.")
    }
    colnames(X) <- paste0("X", seq_len(ncol(X)))
    nuisance <- cbind(1, X)
  }
  var_data <- as.data.frame(cbind(Z = z, X, Y = y))
  if (length(y) - maxvarlag <= maxvarlag * ncol(var_data) + 1) {
    stop("Too few observations to estimate the candidate VAR at maxvarlag.")
  }
  selection <- vars::VARselect(var_data, lag.max = maxvarlag, type = "trend")$selection
  p <- as.integer(selection["AIC(n)"])
  if (length(y) - p <= H) stop("The post-VAR sample must contain more than H observations.")
  svar <- vars::VAR(var_data, p = p, type = "trend")
  # vars bootstraps by reevaluating this call outside this stack frame.
  svar$call$p <- p
  sirf_obj <- vars::irf(svar, impulse = "Z", response = "Y", n.ahead = H,
                        ortho = TRUE, boot = varci, runs = varboot, ci = 0.95)
  irf <- sirf_obj$irf$Z[, "Y"]
  priorvec <- fair_var_priors(irf, K, spanloess)
  # Z is first in the recursive ordering. Only the first Cholesky diagonal
  # is needed to obtain this shock in exactly the units of the VAR IRF.
  impact <- vars::Psi(svar, nstep = 1L)[, , 1L]
  shock <- as.numeric(stats::residuals(svar)[, "Z"] / impact[1L, 1L])
  dates <- seq.int(p + 1L, length(y))
  y_report <- stats::lm.fit(nuisance, y)$residuals[dates]
  sdata <- fair_data(y[dates], shock, H, K, asym, nuisance[dates, , drop = FALSE],
                     priorvec, sdpar, stats::sd(y_report))
  fit <- fair_sample(sdata, chains, cores, iter, adapt_delta, max_treedepth, timeout)
  out <- fair_output(fit, sdata)
  shocks <- list(all = shock)
  if (asym) {
    shocks$positive <- pmax(shock, 0)
    shocks$negative <- pmin(shock, 0)
  }
  out$var <- list(irf = list(mean = irf, low = sirf_obj$Lower$Z[, "Y"],
                             high = sirf_obj$Upper$Z[, "Y"]),
                  shocks = shocks, priors = as.list(priorvec))
  out$data <- list(Y = as.matrix(Y), Z = as.matrix(Z), X = X)
  fields <- if (asym) c("fair", "var", "negative.stan", "positive.stan", "data", "stan") else
    c("fair", "var", "stan", "data")
  out <- out[fields]
  message("Estimation completed in ", round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 2), " seconds.")
  out
}

fair_var_priors <- function(irf, K, span) {
  grid <- seq_along(irf)
  smooth <- irf
  # Tricube LOESS gives zero weight to the most distant neighbor. A local
  # quadratic therefore needs at least four available points.
  if (length(irf) >= 4L && floor(length(irf) * span) >= 4L) {
    est <- stats::loess(irf ~ grid, span = span)
    candidate <- stats::fitted(est)
    if (all(is.finite(candidate))) smooth <- as.numeric(candidate)
  }
  if (K == 1L) {
    peaks <- which.max(abs(irf))
    width_series <- irf
  } else {
    # Collapse exact plateaus before identifying positive peaks and negative
    # troughs. Use one central date per plateau, retaining genuine endpoints.
    runs <- rle(smooth)
    v <- runs$values
    end <- cumsum(runs$lengths)
    middle <- end - runs$lengths %/% 2L
    left <- c(NA_real_, head(v, -1L))
    right <- c(tail(v, -1L), NA_real_)
    upper <- v > 0 & (is.na(left) | v > left) & (is.na(right) | v > right)
    lower <- v < 0 & (is.na(left) | v < left) & (is.na(right) | v < right)
    candidates <- middle[upper | lower]
    if (length(candidates) < 2L) stop("K=2 requires two distinct signed peaks in the VAR IRF.")
    strongest <- order(-abs(smooth[candidates]), candidates)
    peaks <- sort(candidates[strongest[1:2]])
    width_series <- smooth
  }
  widths <- vapply(peaks, function(i) {
    half <- abs(smooth[i]) / 2
    left <- which(abs(width_series[seq_len(i)]) <= half)
    right <- which(abs(width_series[i:length(irf)]) <= half)
    lo <- if (length(left)) max(left) else 1L
    hi <- if (length(right)) i + min(right) - 1L else length(irf)
    # A flat zero IRF has no identified width. Use one horizon unit.
    width <- (hi - lo) / (2 * sqrt(2 * log(2)))
    if (width > 0) width else 1
  }, numeric(1))
  values <- as.numeric(rbind(smooth[peaks], peaks - 1L, widths))
  names(values) <- if (K == 1L) c("a", "b", "c") else c("a1", "b1", "c1", "a2", "b2", "c2")
  values
}
