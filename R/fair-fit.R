# Shared preparation and posterior summaries for both exported estimators.
fair_integer <- function(x, name, minimum, maximum = .Machine$integer.max) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < minimum || x > maximum || x != trunc(x)) {
    stop(name, " must be an integer between ", minimum, " and ", maximum, ".", call. = FALSE)
  }
  as.integer(x)
}

fair_series <- function(x, name) {
  mat <- as.matrix(x)
  if (!is.numeric(mat) || ncol(mat) != 1L || !nrow(mat) || any(!is.finite(mat))) {
    stop(name, " must be a finite univariate numeric series.", call. = FALSE)
  }
  as.numeric(mat)
}

fair_validate <- function(y, z, H, K, asym, sdpar) {
  fair_integer(K, "K", 1, 2)
  fair_integer(H, "H", 1)
  if (length(y) != length(z)) stop("Y and Z must have the same number of observations.")
  if (!is.logical(asym) || length(asym) != 1L || is.na(asym)) stop("asym must be TRUE or FALSE.")
  if (!is.numeric(sdpar) || length(sdpar) != 1L || !is.finite(sdpar) || sdpar <= 0) {
    stop("sdpar must be a positive finite number.")
  }
}

# y, shock and nuisance rows refer to the same dates; each lag column is
# constructed on its original dates before nuisance regressors are removed.
fair_data <- function(y, shock, H, K, asym, nuisance, priorvec, sdpar, sigma_scale) {
  if (length(y) <= H) stop("The available sample must contain more than H observations.")
  if (!is.finite(sigma_scale) || sigma_scale <= 0) stop("The response prior scale must be positive and finite.")
  if (!is.numeric(priorvec) || NCOL(priorvec) != 1L || length(priorvec) != 3L * K ||
      any(!is.finite(priorvec))) stop("priorvec must contain exactly 3*K finite prior centers.")
  priors <- matrix(priorvec, nrow = 3L)
  dates <- seq.int(H + 1L, length(y))
  lags <- stats::embed(shock, H + 1L)
  signals <- if (asym) cbind(pmax(lags, 0), pmin(lags, 0)) else lags
  obs <- cbind(y[dates], signals)
  if (!is.null(nuisance)) {
    # Q2' annihilates the nuisance columns. Its orthonormal rows preserve
    # independent Gaussian errors with common variance on the remaining dates.
    decomp <- qr(nuisance[dates, , drop = FALSE])
    if (decomp$rank >= length(dates)) stop("No likelihood observations remain after nuisance adjustment.")
    keep <- seq.int(decomp$rank + 1L, length(dates))
    obs <- qr.qty(decomp, obs)[keep, , drop = FALSE]
  }
  S <- if (asym) 2L else 1L
  blocks <- array(obs[, -1L, drop = FALSE], c(nrow(obs), H + 1L, S))
  list(K = as.integer(K), S = S, H = as.integer(H), N = nrow(obs),
       Y = array(obs[, 1L], nrow(obs)), Z_lags = aperm(blocks, c(3L, 1L, 2L)),
       prior_a = array(priors[1L, ], K), prior_b = array(priors[2L, ], K),
       prior_c = array(priors[3L, ], K), sdpar = sdpar, sigma_scale = sigma_scale)
}

fair_sample <- function(sdata, chains, cores, iter, adapt_delta, max_treedepth, timeout) {
  chains <- fair_integer(chains, "chains", 1)
  iter <- fair_integer(iter, "iter", 2)
  if (length(cores) != 1L) stop("cores must be a scalar.")
  if (is.na(cores) || cores < 1) cores <- 1L
  cores <- fair_integer(cores, "cores", 1)
  if (cores > chains) {
    cores <- chains
    warning("cores exceeds chains; using ", cores, " cores.")
  }
  # Prior centers need not lie in the interior of the constrained parameter
  # space. Project only the initial values; the supplied prior means are kept.
  init_b <- sort(as.numeric(sdata$prior_b))
  if (sdata$K == 2L && init_b[1L] == init_b[2L]) init_b[2L] <- init_b[1L] + 1
  side_matrix <- function(v) matrix(rep(v, each = sdata$S), sdata$S, sdata$K)
  init <- list(a = side_matrix(sdata$prior_a), b = side_matrix(init_b),
               c = side_matrix(pmax(sdata$prior_c, 0.5)), sigma = 1)
  model <- stanmodels$FAIRjoint
  if (!is.null(sdata$n_free)) {
    model <- stanmodels$FAIRproxy
    init$proxy_mean <- array(0, sdata$J)
    init$log_omega <- array(0, sdata$J)
    init$rho_free <- array(sdata$shape1 / (sdata$shape1 + sdata$shape2), sdata$n_free)
    init$shock_raw <- numeric(sdata$T)
  }
  fit <- R.utils::withTimeout(rstan::sampling(
    model, data = sdata, chains = chains, cores = cores, iter = iter,
    init = rep(list(init), chains), refresh = 0,
    control = list(adapt_delta = adapt_delta, max_treedepth = max_treedepth)),
    timeout = timeout, onTimeout = "error")
  if (fit@mode != 0L || length(fit@sim$samples) != chains) stop("Stan failed to return all requested chains.")
  fit
}

fair_intervals <- function(draws) {
  list(mean = colMeans(draws), low = apply(draws, 2L, stats::quantile, 0.025),
       high = apply(draws, 2L, stats::quantile, 0.975))
}

# Map the joint model's indexed parameter names to the original per-side names.
fair_columns <- function(side, K, H) {
  abc <- rep(c("a", "b", "c"), K)
  k <- rep(seq_len(K), each = 3L)
  legacy <- if (K == 1L) abc else paste0(abc, k)
  pars <- stats::setNames(sprintf("%s[%d,%d]", abc, side, k), legacy)
  h <- seq_len(H + 1L)
  psi <- stats::setNames(sprintf("psi[%d,%d]", side, h), sprintf("psi[%d]", h))
  c(pars, sigma = "sigma", psi, lp__ = "lp__")
}

fair_stan_view <- function(joint, columns) {
  view <- joint
  view$summary <- joint$summary[columns, , drop = FALSE]
  rownames(view$summary) <- names(columns)
  view$c_summary <- joint$c_summary[columns, , , drop = FALSE]
  dimnames(view$c_summary)[[1L]] <- names(columns)
  view
}

fair_output <- function(fit, sdata) {
  # The proxy fit also contains two coordinates per shock date. Its paths and
  # measurement diagnostics are summarized separately in the public output.
  pars <- c("a", "b", "c", "sigma", "psi", "lp__")
  draws <- as.matrix(fit, pars = pars)
  joint <- if (is.null(sdata$n_free)) summary(fit) else summary(fit, pars = pars)
  columns <- lapply(seq_len(sdata$S), fair_columns, K = sdata$K, H = sdata$H)
  irfs <- lapply(columns, function(cols) {
    unname(draws[, cols[startsWith(names(cols), "psi[")], drop = FALSE])
  })
  sides <- lapply(seq_along(columns), function(s) {
    cols <- columns[[s]][seq_len(3L * sdata$K)]
    par <- draws[, cols, drop = FALSE]
    colnames(par) <- names(cols)
    list(params = fair_intervals(par), psi = fair_intervals(irfs[[s]]))
  })
  if (sdata$S == 1L) return(list(fair = sides[[1L]], stan = fair_stan_view(joint, columns[[1L]])))

  sides[[1L]]$unit_response <- sides[[1L]]$psi
  sides[[2L]]$unit_response <- fair_intervals(-irfs[[2L]])
  contrast <- list(psi = fair_intervals(irfs[[1L]] - irfs[[2L]]))
  if (sdata$K == 1L) {
    peak <- draws[, "a[1,1]"] - draws[, "a[2,1]"]
    contrast$peak <- list(mean = mean(peak), low90 = unname(stats::quantile(peak, .05)),
                          high90 = unname(stats::quantile(peak, .95)))
  }
  list(fair = list(positive = sides[[1L]], negative = sides[[2L]], asymmetry = contrast),
       stan = joint, negative.stan = fair_stan_view(joint, columns[[2L]]),
       positive.stan = fair_stan_view(joint, columns[[1L]]))
}
