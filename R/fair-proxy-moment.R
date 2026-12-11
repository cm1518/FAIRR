#' Check a signed response using two independent proxy measurements
#'
#' For a standardized Gaussian shock, the signed-slope difference equals
#' twice the covariance of the proxy product and the outcome at horizon h,
#' divided by sqrt(2/pi)*Cov(m1,m2), using centered
#' readings. This identity assumes independent classical measurement errors,
#' correct dating, independent structural innovations, and representative
#' overlap. Calculate it on stationary, appropriately adjusted outcomes.
#'
#' @param Y Numeric vector or numeric panel in the outcome's original units.
#' @param Z A two-column matrix of raw proxy readings or a two-proxy
#'   [fair_proxy()] object, with rows aligned to Y. NA is permitted.
#' @param H Largest horizon, including zero.
#' @param level Coverage level of the asymptotic Fieller confidence set.
#' @param bandwidth Bartlett HAC lag bandwidth on the original time grid.
#'   By default, use the larger of H and floor(4*(n/100)^(2/9)), limited
#'   to the available time span. n is the overlap for the series and horizon.
#' @return A data frame for each series and horizon with the overlap n,
#'   centered empirical numerator and denominator in original units,
#'   their HAC standard errors and covariance, the signed-slope difference
#'   estimate, and the Fieller set. lo1,hi1 and lo2,hi2 delimit its intervals.
#'   A weak denominator can give a disjoint set or the whole real line. With
#'   fewer than four aligned triples the set is unavailable.
#' @export
fair_proxy_moment <- function(Y, Z, H, level = .95, bandwidth = NULL) {
  y <- as.matrix(Y)
  readings <- if (inherits(Z, "fair_proxy")) Z$readings else as.matrix(Z)
  if (!is.numeric(y) || !ncol(y) || !is.numeric(readings) || ncol(readings) != 2L ||
      nrow(y) != nrow(readings) || any(is.infinite(y) | is.nan(y)) ||
      any(is.infinite(readings) | is.nan(readings))) {
    stop("Use a numeric outcome panel and two date-aligned proxy readings with finite values or NA.")
  }
  H <- fair_integer(H, "H", 0L, nrow(y)-1L)
  if (!is.null(bandwidth)) bandwidth <- fair_integer(bandwidth, "bandwidth", 0L)
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
    stop("level must be strictly between zero and one.")
  }
  names_y <- colnames(y)
  if (is.null(names_y)) names_y <- if (ncol(y) == 1L) "Y" else paste0("Y", seq_len(ncol(y)))
  grid <- expand.grid(series = names_y, horizon = 0:H, stringsAsFactors = FALSE)
  cutoff <- stats::qnorm((1-level)/2, lower.tail = FALSE)
  convert <- 2/sqrt(2/pi)
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    j <- (i-1L) %% ncol(y)+1L
    h <- grid$horizon[i]
    t <- seq_len(nrow(y)-h)
    triples <- cbind(readings[t, , drop = FALSE], y[t+h, j])
    ok <- stats::complete.cases(triples)
    n <- sum(ok)
    out <- data.frame(n = n, bandwidth = NA_integer_, numerator = NA_real_,
                      denominator = NA_real_, se_numerator = NA_real_, se_denominator = NA_real_,
                      cov_num_den = NA_real_, estimate = NA_real_, weak_denominator = NA,
                      set = "unavailable", lo1 = NA_real_, hi1 = NA_real_, lo2 = NA_real_,
                      hi2 = NA_real_, level = level, stringsAsFactors = FALSE)
    if (n < 4L) return(out)
    z <- scale(triples[ok, , drop = FALSE], center = TRUE, scale = FALSE)
    # The Fieller discriminant is eighth order in a common proxy scale.
    # Work in bounded units through the HAC calculation and the inversion.
    units <- apply(abs(z), 2L, max)
    units[units == 0] <- 1
    a <- z[, 1L]/units[1L]
    b <- z[, 2L]/units[2L]
    c_y <- z[, 3L]/units[3L]
    numerator <- mean(a*b*c_y)
    denominator <- mean(a*b)
    # Account for estimation of all three means. Retain the calendar distance
    # between available observations when computing the long-run covariance.
    infl <- matrix(0, length(t), 2L)
    infl[ok, 1L] <- a*b*c_y - numerator - a*mean(b*c_y) - b*mean(a*c_y) - c_y*denominator
    infl[ok, 2L] <- a*b - denominator
    lag_count <- if (is.null(bandwidth)) max(H, floor(4*(n/100)^(2/9))) else bandwidth
    lag_count <- min(lag_count, length(t)-1L)
    V <- crossprod(infl)
    for (lag in seq_len(lag_count)) {
      first <- seq_len(length(t)-lag)
      cross <- crossprod(infl[first, , drop = FALSE], infl[first+lag, , drop = FALSE])
      V <- V + (1-lag/(lag_count+1))*(cross+t(cross))
    }
    V <- V/n^2
    fieller <- fair_fieller(numerator, denominator, V, cutoff)
    # Both proxy scales cancel from the ratio. Restore the original units
    # of the empirical moments and of the outcome in the confidence set.
    se_denominator <- sqrt(max(0, V[2L, 2L]))
    ratio_scale <- convert*units[3L]
    out$bandwidth <- lag_count
    out$numerator <- numerator*units[1L]*units[2L]*units[3L]
    out$denominator <- denominator*units[1L]*units[2L]
    out$se_numerator <- sqrt(max(0, V[1L, 1L]))*units[1L]*units[2L]*units[3L]
    out$se_denominator <- se_denominator*units[1L]*units[2L]
    out$cov_num_den <- V[1L, 2L]*units[1L]*units[2L]*units[1L]*units[2L]*units[3L]
    if (denominator != 0) out$estimate <- ratio_scale*numerator/denominator
    out$weak_denominator <- abs(denominator) <= cutoff*se_denominator
    out$set <- fieller$type
    out[c("lo1", "hi1", "lo2", "hi2")] <- as.list(ratio_scale*fieller$limits)
    out
  })
  cbind(grid, do.call(rbind, rows))
}

# Invert (N - x D)^2 <= z^2 Var(N - x D) on the real line.
fair_fieller <- function(N, D, V, z) {
  set <- function(type, a = NA_real_, b = NA_real_, c = NA_real_, d = NA_real_) {
    list(type = type, limits = c(a, b, c, d))
  }
  A <- D^2-z^2*V[2L, 2L]
  B <- -2*(N*D-z^2*V[1L, 2L])
  C <- N^2-z^2*V[1L, 1L]
  tol <- 32*.Machine$double.eps
  if (abs(A) <= tol*(D^2+z^2*V[2L, 2L])) {
    if (abs(B) <= 2*tol*(abs(N*D)+z^2*abs(V[1L, 2L]))) {
      if (C <= 0) return(set("all", -Inf, Inf))
      return(set("empty"))
    }
    if (B > 0) return(set("half_line", -Inf, -C/B))
    return(set("half_line", -C/B, Inf))
  }
  disc <- B^2-4*A*C
  if (abs(disc) <= tol*(B^2+abs(4*A*C))) disc <- 0
  if (disc <= 0) {
    if (A < 0) return(set("all", -Inf, Inf))
    if (disc == 0) return(set("bounded", -B/(2*A), -B/(2*A)))
    return(set("empty"))
  }
  # Use the product of the roots for the second root to avoid cancellation.
  q <- -.5*(B + if (B < 0) -sqrt(disc) else sqrt(disc))
  roots <- sort(c(q/A, C/q))
  if (A > 0) return(set("bounded", roots[1L], roots[2L]))
  set("disjoint", -Inf, roots[1L], roots[2L], Inf)
}
