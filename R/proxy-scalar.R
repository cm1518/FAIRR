# The exact and proxy likelihoods use identical priors on the FAIR curves.
# Supply the raw response on complete lag dates. In Stan the orthonormal
# nuisance basis is removed from the current residual at each draw.
fair_scalar_proxy_data <- function(y, design, H, K, asym, nuisance, priorvec, sdpar, sigma_scale) {
  T <- length(y)
  if (T <= H) stop("The available sample must contain more than H observations.")
  if (!is.finite(sigma_scale) || sigma_scale <= 0) stop("The response prior scale must be positive and finite.")
  if (!is.numeric(priorvec) || NCOL(priorvec) != 1L || length(priorvec) != 3L * K ||
      any(!is.finite(priorvec))) stop("priorvec must contain exactly 3*K finite prior centers.")
  if (any(colSums(!is.na(design$m)) == 0L)) stop("Each proxy needs a reading on the transformed sample.")
  priors <- matrix(priorvec, nrow = 3L)
  rows <- seq.int(H + 1L, T)
  Q <- matrix(0, length(rows), 0L)
  if (!is.null(nuisance)) {
    decomp <- qr(nuisance[rows, , drop = FALSE])
    if (decomp$rank >= length(rows)) stop("No likelihood observations remain after nuisance adjustment.")
    Q <- qr.Q(decomp)[, seq_len(decomp$rank), drop = FALSE]
  }
  measured <- !is.na(design$m)
  m <- design$m
  m[!measured] <- 0
  free <- which(is.na(design$reliability))
  fixed <- design$reliability
  fixed[free] <- 0
  J <- ncol(m)
  list(T = T, H = as.integer(H), K = as.integer(K), S = if (asym) 2L else 1L,
       Y = array(y[rows], length(rows)), nuisance_Q = unname(Q), nuisance_rank = ncol(Q),
       J = J, m = unname(m), observed = unname(1 * measured),
       direction = array(design$direction, J), rho_fixed = array(fixed, J),
       n_free = length(free), free_idx = array(as.integer(free), length(free)),
       shape1 = array(design$reliability_prior[free, 1L], length(free)),
       shape2 = array(design$reliability_prior[free, 2L], length(free)),
       prior_a = array(priors[1L, ], K), prior_b = array(priors[2L, ], K),
       prior_c = array(priors[3L, ], K), sdpar = sdpar, sigma_scale = sigma_scale)
}

fair_scalar_draws <- function(fit) {
  rstan::extract(fit, pars = c("a", "b", "c", "sigma", "psi"),
                 permuted = FALSE, inc_warmup = FALSE)
}

fair_exo_proxy <- function(Y, Z, H, K, priorvec, detrend, asym, sdpar, cores,
                           chains, iter, adapt_delta, max_treedepth, timeout, keep_draws) {
  y <- fair_series(Y, "Y")
  fair_validate(y, Z$readings[, 1L], H, K, asym, sdpar)
  detrend <- fair_integer(detrend, "detrend", 0, 2)
  dates <- if (is.null(dim(Y))) names(Y) else rownames(Y)
  if (is.null(dates)) dates <- rownames(Z$readings)
  if (is.null(dates)) dates <- seq_along(y)
  if (detrend == 1L) {
    if (any(y <= 0)) stop("Log differences require strictly positive Y.")
    y <- diff(log(y))
    Z$readings <- Z$readings[-1L, , drop = FALSE]
    dates <- dates[-1L]
  }
  nuisance <- NULL
  y_report <- y
  if (detrend == 2L) {
    nuisance <- cbind(1, seq_along(y))
    y_report <- stats::lm.fit(nuisance, y)$residuals
  }
  design <- fair_proxy_prepare(Z)
  sdata <- fair_scalar_proxy_data(y, design, H, K, asym, nuisance, priorvec, sdpar, stats::sd(y_report))
  fit <- fair_sample(sdata, chains, cores, iter, adapt_delta, max_treedepth, timeout)
  out <- fair_output(fit, sdata)
  # Group by original chain. In particular each contrast pairs the two curves
  # from one draw before calculating either the interval or the mixing diagnostics.
  pars <- c("shock", "proxy_mean", "omega", "rho")
  if (asym) pars <- c(pars, "psi")
  post <- rstan::extract(fit, pars = pars, permuted = FALSE, inc_warmup = FALSE)
  by_chain <- function(labels) {
    ids <- match(labels, dimnames(post)[[3L]])
    stopifnot(!anyNA(ids))
    lapply(seq_len(dim(post)[2L]), function(i) {
      t(matrix(post[, i, ids, drop = FALSE], nrow = dim(post)[1L], ncol = length(ids)))
    })
  }
  vector_draws <- function(name, n) by_chain(sprintf("%s[%d]", name, seq_len(n)))
  out$proxy <- fair_proxy_summary(vector_draws("shock", sdata$T), vector_draws("proxy_mean", sdata$J),
                                  vector_draws("omega", sdata$J), vector_draws("rho", sdata$J),
                                  design, dates)
  sampler <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  out$proxy$sampler_diagnostics <- do.call(rbind, lapply(seq_along(sampler), function(chain) {
    x <- sampler[[chain]]
    energy <- x[, "energy__"]
    var_energy <- stats::var(energy)
    data.frame(chain = chain, postwarmup_draws = nrow(x), divergences = sum(x[, "divergent__"]),
               treedepth_hits = sum(x[, "treedepth__"] >= max_treedepth),
               ebfmi = if (is.finite(var_energy) && var_energy > 0) mean(diff(energy)^2) / var_energy else NA_real_)
  }))
  if (asym) {
    pos <- by_chain(sprintf("psi[1,%d]", seq_len(H+1L)))
    neg <- by_chain(sprintf("psi[2,%d]", seq_len(H+1L)))
    diffs <- Map(`-`, pos, neg)
    bounds <- apply(do.call(cbind, diffs), 1L, stats::quantile, probs = c(.05, .95), names = FALSE)
    out$fair$asymmetry$psi$low90 <- unname(bounds[1L, ])
    out$fair$asymmetry$psi$high90 <- unname(bounds[2L, ])
    diag <- fair_proxy_chain_diagnostics(diffs, as.character(0:H))
    out$proxy$contrast_diagnostics <- data.frame(series = "Y", horizon = 0:H, diag[, -1L, drop = FALSE])
  }
  if (sdata$J == 2L) out$proxy$moment <- fair_proxy_moment(y_report, Z, H)
  out$data <- list(Y = y_report, readings = Z$readings, dates = dates,
                   likelihood_rows = seq.int(H+1L, length(y)), likelihood_dates = dates[-seq_len(H)])
  if (keep_draws) out$draws <- fair_scalar_draws(fit)
  out
}
