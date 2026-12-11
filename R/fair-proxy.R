#' Describe one or two noisy measurements of a structural shock
#'
#' Both [exofair()] and [factorfair()] accept this object as their Z argument.
#' The structural shock has unit variance. Proxy j has mean mu, total standard
#' deviation omega, loading direction * omega * sqrt(reliability) on the shock,
#' and independent Gaussian noise with variance omega^2 * (1 - reliability).
#' The shock and measurement errors are independent over time. Directions and
#' priors must refer to the same underlying shock for both readings.
#'
#' @param readings Numeric vector or matrix with dates in rows and one or two
#'   proxy series in columns. NA denotes an unavailable reading. A zero is
#'   an observed value. Rows must already be aligned with the macroeconomic data.
#' @param reliability Fixed signal variance share between zero and one
#'   (exclusive), scalar or one entry per proxy. NA denotes an estimated share.
#'   When omitted all shares are estimated. Supply numeric Z to either
#'   estimator when the shock itself is observed exactly.
#' @param reliability_prior Positive Beta shape parameters for estimated
#'   reliabilities, either a common pair or a matrix with one row per proxy
#'   and two columns (alpha, beta). Required for each estimated share.
#' @param direction One or two signs (+1 or -1) for the loadings on a positive
#'   structural shock, in the original measurement units.
#' @param center,scale Fixed reference locations and positive scales in the
#'   original proxy units. Defaults use each proxy's observed sample mean and
#'   standard deviation. In reference units the prior mean parameter is
#'   N(0, 2^2) and log total standard deviation is N(0, 1). Supply external
#'   references when a data-independent prior is desired.
#' @return A fair_proxy specification recording raw readings, calibration
#'   choices, priors, and reference units.
#' @examples
#' set.seed(123)
#' z <- rnorm(50)
#' p <- fair_proxy(z, reliability = 0.6)
#' p2 <- fair_proxy(cbind(first = z, second = z + rnorm(50)),
#'                  reliability = c(0.6, NA), reliability_prior = c(2, 2))
#' @export
fair_proxy <- function(readings, reliability = NULL, reliability_prior = NULL,
                       direction = 1, center = NULL, scale = NULL) {
  m <- as.matrix(readings)
  if (!is.numeric(m) || nrow(m) == 0L || !ncol(m) %in% 1:2 ||
      any(is.infinite(m) | is.nan(m))) {
    stop("readings must be a numeric vector or a one- or two-column matrix of finite values or NA.")
  }
  J <- ncol(m)
  if (any(colSums(!is.na(m)) == 0L)) stop("Each proxy needs at least one observed reading.")
  labels <- colnames(m)
  if (is.null(labels)) labels <- paste0("proxy", seq_len(J))
  if (anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels)) {
    stop("Proxy column names must be distinct and nonempty.")
  }
  colnames(m) <- labels
  expand <- function(x, field) {
    if (!is.numeric(x) || !is.null(dim(x)) || !length(x) %in% c(1L, J)) {
      stop(field, " must be a scalar or a numeric vector with one entry per proxy.")
    }
    stats::setNames(rep_len(as.numeric(x), J), labels)
  }
  direction <- expand(direction, "direction")
  if (any(!direction %in% c(-1, 1))) stop("Each proxy direction must be +1 or -1.")
  if (is.null(reliability)) reliability <- NA_real_
  if (is.logical(reliability) && all(is.na(reliability))) reliability <- as.numeric(reliability)
  rho <- expand(reliability, "reliability")
  if (any(is.nan(rho)) || any(rho <= 0 | rho >= 1, na.rm = TRUE)) {
    stop("Fixed reliability must be strictly between zero and one.")
  }
  shape <- matrix(1, J, 2L, dimnames = list(labels, c("alpha", "beta")))
  if (is.null(reliability_prior)) {
    if (anyNA(rho)) stop("Supply a Beta reliability_prior for estimated reliabilities.")
  } else {
    supplied <- reliability_prior
    if (is.numeric(supplied) && is.null(dim(supplied)) && length(supplied) == 2L) {
      supplied <- matrix(supplied, J, 2L, byrow = TRUE)
    }
    if (!is.numeric(supplied) || !identical(dim(supplied), c(J, 2L)) ||
        any(!is.finite(supplied)) || any(supplied <= 0)) {
      stop("reliability_prior must contain a positive (alpha, beta) pair or one pair per proxy row.")
    }
    shape[] <- supplied
  }
  if (is.null(center)) center <- colMeans(m, na.rm = TRUE)
  if (is.null(scale)) scale <- apply(m, 2L, stats::sd, na.rm = TRUE)
  center <- expand(center, "center")
  scale <- expand(scale, "scale")
  if (any(!is.finite(center))) stop("A finite reference center is required for each proxy.")
  if (any(!is.finite(scale) | scale <= 0)) {
    stop("Supply a finite positive reference scale for each proxy with insufficient sample variation.")
  }
  structure(list(readings = m, direction = direction, reliability = rho,
                 reliability_prior = shape, center = center, scale = scale),
            class = "fair_proxy")
}

fair_proxy_prepare <- function(Z) {
  if (!inherits(Z, "fair_proxy")) stop("Supply a specification from fair_proxy().")
  out <- unclass(Z)
  out$m <- sweep(sweep(Z$readings, 2L, Z$center, "-"), 2L, Z$scale, "/")
  out
}

fair_proxy_chain_diagnostics <- function(traces, terms) {
  values <- t(vapply(seq_along(terms), function(i) {
    chains <- do.call(cbind, lapply(traces, function(x) x[i, ]))
    c(rhat = posterior::rhat(chains), ess_bulk = posterior::ess_bulk(chains),
      ess_tail = posterior::ess_tail(chains))
  }, numeric(3L)))
  data.frame(term = terms, values, row.names = NULL)
}

fair_proxy_summary <- function(paths, means, omega, rho, design, dates) {
  summarize <- function(x) {
    packed <- do.call(cbind, x)
    bounds <- apply(packed, 1L, stats::quantile, probs = c(.025, .975), names = FALSE)
    data.frame(mean = rowMeans(packed), low = bounds[1L, ], high = bounds[2L, ], row.names = NULL)
  }
  shock <- data.frame(date = dates, summarize(paths),
                      prob_positive = rowMeans(do.call(cbind, paths) > 0), row.names = NULL)
  labels <- colnames(design$m)
  mu <- lapply(means, function(x) design$center + design$scale * x)
  total <- lapply(omega, function(x) design$scale * x)
  loading <- Map(function(w, r) design$direction * w * sqrt(r), total, rho)
  noise <- Map(function(w, r) w * sqrt(1-r), total, rho)
  params <- list(mean = mu, scale = total, reliability = rho, loading = loading, noise_sd = noise)
  measurement <- do.call(rbind, lapply(names(params), function(field) {
    data.frame(proxy = labels, parameter = field, summarize(params[[field]]), row.names = NULL)
  }))
  idx <- which(is.na(design$reliability))
  terms <- c(paste0("target[", dates, "]"), paste0("mean[", labels, "]"),
             paste0("scale[", labels, "]"))
  if (length(idx)) terms <- c(terms, paste0("reliability[", labels[idx], "]"))
  traces <- Map(function(s, m, w, r) rbind(s, m, w, r[idx, , drop = FALSE]), paths, mu, total, rho)
  specification <- data.frame(proxy = labels, direction = unname(design$direction),
                              center = unname(design$center), scale = unname(design$scale),
                              fixed_reliability = unname(design$reliability),
                              beta_alpha = design$reliability_prior[, 1L],
                              beta_beta = design$reliability_prior[, 2L],
                              readings = colSums(!is.na(design$m)), row.names = NULL)
  list(shock = shock, measurement = measurement, specification = specification,
       diagnostics = fair_proxy_chain_diagnostics(traces, terms))
}
