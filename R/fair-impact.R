#' Specify contemporaneous responses in a factor FAIR model
#'
#' With separate impacts, the target and background shocks each have a free
#' slope per receiving factor and sign at horizon zero, subject to the chosen
#' restrictions. Their FAIR curves describe horizons one through H.
#'
#' @param mode `"recursive"` uses lower-triangular impacts with positive
#'   diagonals. `"dense"` allows all entries to be free. In a square model
#'   these restrictions include the target as column one. Otherwise they
#'   apply to the background block.
#'   `"legacy"` reproduces the historical recursive model whose target impact
#'   is the value of its lag curve at zero.
#' @param fixed Named numeric vector of exact coefficient values. A zero is an
#'   exclusion. For example, `c("factor1:target:positive" = 0)` excludes
#'   the positive target from the first anchor on impact.
#' @param sign Named numeric vector with values -1, 0, or 1 for strictly
#'   negative, unrestricted, or strictly positive slopes. Restrictions refer
#'   to signed slopes. The effect of a minus-one shock is minus its slope.
#' @param mean Unrestricted Gaussian prior means in anchor units. A single
#'   unnamed value applies to every free entry. A named vector overrides the
#'   default of zero for its entries.
#' @param covariance Positive-definite Gaussian prior covariance of the free
#'   entries before sign and invertibility restrictions. Supply a named square
#'   matrix for all or a subset of free entries. Other entries retain unit
#'   variances and zero covariance with the named block. A single unnamed
#'   positive number sets every free variance to that value.
#' @param initial Optional named numeric vector specifying a feasible starting
#'   value for every free entry. Fixed entries may also be supplied and must
#'   agree with their restrictions.
#' @details Keys have the form `factor1:target:positive` or
#'   `factor2:latent1:negative`. Factor numbers follow the supplied anchor
#'   order. Use `target` for either an observed or a proxied target shock.
#'   With `asym=FALSE`, use the branch name `shared`. An impact on an
#'   unanchored series is the loading-weighted sum of its factor impacts.
#'
#'   In `factorfair(..., shock_structure = "square")` the keys are
#'   `target` followed by `latent1` through `latent(r-1)`. The default
#'   structure has an additional background shock, `latent(r)`.
#'
#'   Dense matrices are restricted to draws for which every
#'   combination of positive- and negative-branch columns gives a nonsingular
#'   matrix with the same determinant sign. Given parameters, initial
#'   shocks and factors, this gives unique shock recovery for square systems.
#'   In the additional-target model it gives unique background shock
#'   recovery conditional on the target history as well. Shock labels
#'   depend on the analyst's restrictions and priors. An unobserved target
#'   measured with error continues to have posterior sign uncertainty.
#'
#'   Prior means and covariances apply to free coordinates after removing
#'   fixed entries. The sampler restricts this Gaussian distribution to the
#'   admissible region. With `mode="legacy"` the original priors apply.
#' @references Barnichon and Matthes (2018), Functional Approximation of
#'   Impulse Responses, [online appendix, section 4](https://cm1518.github.io/files/FAIR_OnlineAppendix.pdf).
#'   Murty (1972), On the number of solutions to the complementarity problem
#'   and spanning properties of complementary cones, [Linear Algebra and Its
#'   Applications](https://www.sciencedirect.com/science/article/pii/0024379572900195).
#' @return A specification for the `impact` argument of [factorfair()].
#' @examples
#' timing <- fair_impact(fixed = c("factor1:target:positive" = 0,
#'                                 "factor1:target:negative" = 0))
#' entries <- c("factor2:target:positive", "factor2:target:negative")
#' V <- matrix(c(1, .8, .8, 1), 2, dimnames = list(entries, entries))
#' belief <- fair_impact("dense", covariance = V,
#'                       sign = c("factor1:latent1:positive" = 1))
#' # For a panel Y with activity and prices as its first two columns:
#' # fit <- factorfair(Y, Z, r = 2, anchors = 1:2, H = 8, impact = timing)
#' # fit$impact$factor$mean["factor1", "observed", "positive"]
#' @export
fair_impact <- function(mode = c("recursive", "dense", "legacy"), fixed = NULL,
                        sign = NULL, mean = NULL, covariance = NULL, initial = NULL) {
  mode <- match.arg(mode)
  inputs <- list(fixed = fixed, sign = sign, mean = mean, covariance = covariance,
                 initial = initial)
  if (mode == "legacy" && any(!vapply(inputs, is.null, logical(1)))) {
    stop("The legacy model uses its original impact restrictions and priors.")
  }
  structure(c(list(mode = mode), inputs), class = "fair_impact")
}

fair_impact_prepare <- function(spec, r, asym, shock_structure = c("additional", "square")) {
  square <- match.arg(shock_structure) == "square"
  if (is.character(spec) && length(spec) == 1L) spec <- fair_impact(spec)
  if (!inherits(spec, "fair_impact")) stop("Supply a fair_impact() specification.")
  if (square && spec$mode == "legacy") stop("Square systems require separate target impacts.")
  backgrounds <- if (r > square) paste0("latent", seq_len(r - square)) else character()
  branches <- if (asym) c("positive", "negative") else "shared"
  coords <- expand.grid(factor = paste0("factor", seq_len(r)),
                        shock = c("target", backgrounds),
                        sign = branches, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  keys <- do.call(paste, c(coords, list(sep = ":")))
  fixed <- rep(NA_real_, length(keys))
  signs <- numeric(length(keys))
  factor_idx <- match(coords$factor, unique(coords$factor))
  shock_idx <- match(coords$shock, unique(coords$shock)) - as.integer(!square)
  if (spec$mode %in% c("recursive", "legacy")) {
    fixed[factor_idx < shock_idx] <- 0
    signs[factor_idx == shock_idx] <- 1
  }
  pack <- function(x) matrix(as.double(x), nrow = r)
  if (spec$mode == "legacy") return(list(mode = "legacy", fixed = pack(fixed)))
  # All restrictions and covariance rows use the same factor/shock/branch order.
  entries <- function(x, field, allowed = keys) {
    if (is.null(x)) return(integer())
    if (!is.numeric(x) || !is.null(dim(x)) || !length(x) || any(!is.finite(x)) ||
        is.null(names(x)) || anyNA(names(x)) || anyDuplicated(names(x)) ||
        !all(names(x) %in% allowed)) {
      stop("Invalid ", field, ". Supply finite values with distinct valid impact names.")
    }
    match(names(x), keys)
  }
  idx <- entries(spec$fixed, "fixed")
  if (any(!is.na(fixed[idx]) & spec$fixed != fixed[idx])) {
    stop("A recursive upper-triangular entry is fixed at zero.")
  }
  fixed[idx] <- spec$fixed
  idx <- entries(spec$sign, "sign")
  if (!all(spec$sign %in% c(-1, 0, 1)) ||
      any(signs[idx] != 0 & spec$sign != signs[idx])) {
    stop("Impact signs must be -1, 0, or 1 and respect positive recursive diagonals.")
  }
  signs[idx] <- spec$sign
  restricted <- !is.na(fixed) & signs != 0
  if (any(signs[restricted] * fixed[restricted] <= 0)) {
    stop("A fixed impact conflicts with its sign restriction.")
  }
  free <- which(is.na(fixed))
  centers <- numeric(length(keys))
  mu <- spec$mean
  if (is.numeric(mu) && is.null(dim(mu)) && length(mu) == 1L && is.null(names(mu)) && is.finite(mu)) {
    centers[free] <- mu
  } else {
    centers[entries(mu, "mean", keys[free])] <- mu
  }
  V <- spec$covariance
  n <- length(free)
  precision <- diag(1, n)
  if (!is.null(V)) {
    if (is.numeric(V) && is.null(dim(V)) && length(V) == 1L && is.null(names(V)) &&
        is.finite(V) && V > 0) {
      diag(precision) <- 1 / V
    } else {
      rows <- rownames(V)
      cols <- colnames(V)
      if (!is.matrix(V) || !is.numeric(V) || !nrow(V) || nrow(V) != ncol(V) ||
          is.null(rows) || is.null(cols) || anyNA(rows) || anyNA(cols) ||
          anyDuplicated(rows) || anyDuplicated(cols) || !setequal(rows, cols) ||
          !all(rows %in% keys[free]) || any(!is.finite(V))) {
        stop("covariance requires a positive variance or a square matrix named on free impacts.")
      }
      V <- V[rows, rows, drop = FALSE]
      if (!isSymmetric(unname(V), tol = 1e-12)) stop("The impact covariance must be symmetric.")
      root <- tryCatch(chol(V), error = function(e) stop("The impact covariance must be positive definite."))
      j <- match(rows, keys[free])
      precision[j, j] <- chol2inv(root)
    }
    if (any(!is.finite(precision))) stop("Impact prior precision is outside the numerical range.")
  }
  out <- list(mode = spec$mode, fixed = pack(fixed), sign = pack(signs),
              mean = centers[free], precision = precision)
  if (square) out$square <- TRUE
  if (!is.null(spec$initial)) {
    idx <- entries(spec$initial, "initial")
    x <- fixed
    if (!all(free %in% idx) || any(!is.na(x[idx]) & spec$initial != x[idx])) {
      stop("initial must cover every free impact and agree with fixed values.")
    }
    x[idx] <- spec$initial
    if (any(x[signs != 0] * signs[signs != 0] <= 0)) stop("initial violates an impact sign.")
    out$initial <- pack(x)
  }
  out
}
