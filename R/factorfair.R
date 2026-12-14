#' Estimate factor moving averages with observed and latent shocks
#'
#' The measurement equation is Y = alpha + L F + e. The selected anchor rows
#' of L form the identity in the order supplied. Series-specific Gaussian
#' measurement errors are independent. The target is observed or measured
#' with error. The other shocks are independent standard normal innovations.
#' Background half-shocks are centered by their known expectations. Both
#' observed and proxied targets enter in raw signed units.
#' By default each shock has its own contemporaneous impact coefficient per
#' factor and sign. Positive horizons use one Gaussian per factor, shock and
#' sign. Set the impact restrictions with [fair_impact()]. R calls a custom
#' C++ Gibbs--Metropolis sampler.
#'
#' @param Y Finite numeric matrix with dates in rows and measured series in
#'   columns. Distinct column names identify the returned responses. Supply
#'   stationary series in the desired measurement units.
#' @param Z Finite numeric vector or one-column matrix of observed shocks, or
#'   a [fair_proxy()] object with one or two noisy measurements. Rows align with
#'   Y. With a proxy, unit responses refer to a one-standard-deviation latent
#'   target shock and the receiving shock label is `target`.
#' @param r Positive integer number of factors.
#' @param anchors Distinct column names or one-based column indices in Y, one
#'   per factor. Their order identifies the factors and recursive latent shocks.
#' @param H Positive integer maximum horizon. The likelihood uses Y on dates
#'   H+1 through T. The first H dates supply observed and latent shock history.
#' @param K Number of Gaussian components per curve. This estimator supports K=1.
#' @param asym If TRUE, fit separate signed slopes on positive and negative
#'   impulses in a common factor path. If FALSE, the slopes coincide.
#' @param chains Number of independent MCMC chains.
#' @param iter Total sweeps per chain, including warmup.
#' @param warmup Initial sweeps discarded from each chain.
#' @param thin Retain one draw per this many post-warmup sweeps.
#' @param cores Maximum parallel chain workers.
#' @param seed Integer seed for the first chain. Successive chains use successive
#'   integer seeds. The returned data record all seeds.
#' @param keep_draws Return a list of posterior draws for each chain. In each
#'   array the draw index is last. Measured-series rows follow the input order.
#'   In proxy fits, raw `proxy_mean` and `proxy_omega` draws are in the reference
#'   units defined by [fair_proxy()]. The `proxy$measurement` summary uses
#'   the original proxy units.
#' @param impact A [fair_impact()] specification or its mode name. The default
#'   estimates separate target impacts and recursive background impacts.
#'   Use `"legacy"` to reproduce the earlier tied target impact.
#' @param shock_update With `"current"` draw one shock at a time. With
#'   `"joint"` draw all latent histories together in the symmetric model.
#'   In the asymmetric model add Metropolis updates over consecutive dates
#'   that allow sign changes. A proxied target belongs to the latent histories.
#' @param parameter_update With `"joint"` add one proposal per receiving
#'   factor and shock for curve centers, widths, amplitudes and free impacts
#'   across signs. With `"coupled"` correlate the old and new standardized
#'   linear coefficients in this proposal. The default `"current"` keeps
#'   the original sweep.
#' @param shock_structure With `"square"`, the target is the first of
#'   `r` structural shocks. The other `r-1` shocks are unmeasured. Recursive
#'   or dense restrictions apply to the entire impact matrix. With the
#'   original default `"additional"`, the target accompanies `r` background
#'   shocks and these restrictions apply to the background block only.
#'   The legacy impact mode requires `"additional"`.
#' @param column_update Add a joint proposal per shock for all receiving
#'   factors, both branches (if asymmetric), free impacts and lag curves.
#' @param transport_update Every fifth sweep beginning with the first,
#'   propose one response column together with all latent shock histories.
#'   A directly observed target remains fixed.
#' @param impact_update With dense impacts, `"elliptical"` replaces the
#'   broad random walk by an elliptical slice update of all free impacts
#'   using their conditional Gaussian law and the exact support restrictions.
#'   The default `"current"` leaves the existing updates unchanged.
#' @param inverse_temperatures A strictly decreasing numeric vector starting
#'   at one and ending at or above zero. Each chain runs an independent
#'   ladder with one replica per entry, in sequence within the chain.
#'   Only the panel measurement likelihood is raised to these powers. The
#'   priors, restrictions and any proxy equations are common to all replicas.
#'   The default `1` runs a single untempered chain per seed.
#' @details Panel parameters use the supplied outcome units. The intercept
#'   has a zero-mean normal prior with standard deviation 5. Free loadings,
#'   Gaussian amplitudes, and default free impacts have independent standard
#'   normal priors, restricted to the chosen support. Recursive background
#'   diagonals therefore have half-normal priors with scale one. Measurement
#'   variances have inverse-gamma priors with shape 3
#'   and scale 2. Centers have normal priors with mean H/2 and standard
#'   deviation max(1,H/3); log widths have normal priors with mean
#'   log(max(1,H/4)) and standard deviation 0.55.
#'
#' The updates can be enabled independently. Adaptation ends at warmup.
#' The square sampler skips fixed-factor moves that require inversion of
#' the background block. Its scale move still applies to unmeasured shocks.
#' In square mode, common nonzero mixed determinant signs imply unique
#' shock recovery given factors, parameters and initial shocks. They do
#' not identify the response parameters by themselves. Compare efficiency
#' using effective sample sizes per second for the responses of interest.
#' @return A list. `irf$signed_slope` and `irf$unit_response` contain means
#'   and pointwise 95 percent intervals as arrays indexed by series, shock,
#'   sign, and horizon 0:H. For a shock of size -1 the unit response equals
#'   the negative of the negative-side signed slope. `irf$asymmetry` gives the
#'   posterior mean and central 90 percent interval of the paired positive
#'   minus negative signed slopes. `factors`, `innovations`, `loadings`,
#'   `intercept`, and `variance` contain posterior means and pointwise 95
#'   percent intervals. `innovations$prob_positive` gives posterior sign
#'   probabilities on all T dates. `parameters` summarizes the factor response
#'   parameters. `parameters$impact` retains the background-only block.
#'   `impact$factor` and `impact$measured` summarize signed contemporaneous
#'   slopes for the target and all background shocks in factor and series
#'   units. With retained draws, `full_impact` and `measured_impact` include
#'   the draw axis last. The first shock label is `observed` for a supplied
#'   shock and `target` for proxy data. Symmetric impacts have one `shared`
#'   branch. `diagnostics$impact` records native proposal and numerical
#'   diagnostics per chain for separate-impact fits. In dense fits,
#'   `diagnostics$orientation` gives the negative determinant fraction and the
#'   number of orientation changes between consecutive retained draws per chain.
#'   `diagnostics` contains rank-normalized split R-hat and bulk
#'   and tail effective sample sizes, within-chain summaries, shape-proposal
#'   acceptance rates, and per-chain interweaving proposal counts and tuning.
#'   When enabled, `diagnostics$shock_blocks` records joint draws or window
#'   proposals and sign changes. `diagnostics$parameter_blocks` records
#'   joint proposal counts, rejection reasons and tuning by factor and shock.
#'   `diagnostics$column_blocks` and `diagnostics$transport_blocks`
#'   give counts and tuning by structural shock, with the target first.
#'   `diagnostics$ellipse` counts angles and support failures. Impact and
#'   ellipse counts include warmup. `diagnostics$tempering` records adjacent
#'   exchange attempts, successes, sums of acceptance probabilities and full
#'   cold-hot-cold trips after warmup, before thinning. All posterior summaries
#'   and draws use only the replica at inverse temperature one.
#'   `data` identifies the likelihood rows, anchors, seeds, shock structure
#'   and update methods. In square mode `innovations` contains only the
#'   remaining `r-1` shocks. The proxied target is in `proxy$shock`.
#'   In proxy fits, `proxy` reports the target path on all dates, sign
#'   probabilities, measurement parameters in the original proxy units, and
#'   diagnostics for each target response contrast. With two readings,
#'   `proxy$moment` compares the fitted contrasts to cross-product moments.
#' @export
factorfair <- function(Y, Z, r, anchors, H, K = 1L, asym = TRUE, chains = 4L,
                       iter = 2000L, warmup = floor(iter / 2), thin = 1L,
                       cores = 1L, seed = sample.int(.Machine$integer.max, 1L),
                       keep_draws = FALSE, impact = fair_impact(),
                       shock_update = c("current", "joint"),
                       parameter_update = c("current", "joint", "coupled"),
                       shock_structure = c("additional", "square"),
                       column_update = FALSE, transport_update = FALSE,
                       impact_update = c("current", "elliptical"), inverse_temperatures = 1) {
  shock_structure <- match.arg(shock_structure)
  square <- shock_structure == "square"
  shock_update <- match.arg(shock_update)
  parameter_update <- match.arg(parameter_update)
  impact_update <- match.arg(impact_update)
  if (!is.numeric(inverse_temperatures) || !is.null(dim(inverse_temperatures)) ||
      !length(inverse_temperatures) || any(!is.finite(inverse_temperatures)) ||
      inverse_temperatures[1] != 1 || any(inverse_temperatures < 0) ||
      any(diff(inverse_temperatures) >= 0)) {
    stop("inverse_temperatures must start at 1 and decrease strictly within [0, 1].")
  }
  inverse_temperatures <- as.numeric(inverse_temperatures)
  Y <- as.matrix(Y)
  if (!is.numeric(Y) || !nrow(Y) || !ncol(Y) || any(!is.finite(Y))) {
    stop("Y must be a nonempty finite numeric panel.")
  }
  proxy <- NULL
  if (inherits(Z, "fair_proxy")) {
    proxy <- fair_proxy_prepare(Z)
    if (nrow(proxy$m) != nrow(Y)) stop("Y and the proxy readings must cover the same dates.")
  } else {
    Z <- fair_series(Z, "Z")
    if (length(Z) != nrow(Y)) stop("Y and Z must cover the same dates.")
  }
  r <- fair_integer(r, "r", 1L, ncol(Y))
  H <- fair_integer(H, "H", 1L)
  if (H >= nrow(Y)) stop("The panel must contain more than H dates.")
  fair_integer(K, "K", 1L, 1L)
  for (x in list(asym, keep_draws, column_update, transport_update)) {
    if (!is.logical(x) || length(x) != 1L || is.na(x)) stop("asym, keep_draws, column_update and transport_update must be TRUE or FALSE.")
  }
  series <- colnames(Y)
  if (is.null(series)) series <- paste0("Y", seq_len(ncol(Y)))
  if (anyNA(series) || any(!nzchar(series)) || anyDuplicated(series)) {
    stop("Y column names must be distinct and nonempty.")
  }
  if (is.character(anchors)) anchors <- match(anchors, series)
  if (!is.numeric(anchors) || length(anchors) != r || any(!is.finite(anchors)) ||
      any(anchors != trunc(anchors) | anchors < 1L | anchors > ncol(Y)) || anyDuplicated(anchors)) {
    stop("anchors must name or index exactly r distinct columns of Y.")
  }
  anchors <- as.integer(anchors)
  if (is.character(impact) && length(impact) == 1L) impact <- fair_impact(impact)
  impact_spec <- fair_impact_prepare(impact, r, asym, shock_structure)
  if (impact_update == "elliptical" && impact_spec$mode != "dense")
    stop("impact_update = 'elliptical' requires dense impacts.")
  backgrounds <- if (r > square) paste0("latent", seq_len(r - square)) else character()
  chains <- fair_integer(chains, "chains", 1L)
  iter <- fair_integer(iter, "iter", 2L)
  warmup <- fair_integer(warmup, "warmup", 0L, iter - 1L)
  thin <- fair_integer(thin, "thin", 1L, iter - warmup)
  if ((iter - warmup) %/% thin < 4L) stop("Keep at least four post-warmup draws per chain for diagnostics.")
  cores <- min(chains, fair_integer(cores, "cores", 1L))
  seed <- fair_integer(seed, "seed", 0L)
  chain_seed <- as.integer((as.double(seed) + seq_len(chains) - 1) %% (as.double(.Machine$integer.max) + 1))

  permutation <- c(anchors, setdiff(seq_len(ncol(Y)), anchors))
  rows <- seq.int(H + 1L, nrow(Y))
  panel <- Y[rows, permutation, drop = FALSE]
  Zlags <- if (is.null(proxy)) stats::embed(Z, H + 1L) else matrix(0, length(rows), H + 1L)
  # Anchor regressions initialize free loadings; the identity restrictions
  # refer directly to measurement units. Ridge regularization is only for starts.
  centered <- scale(panel, center = TRUE, scale = FALSE)
  anchor_data <- centered[, seq_len(r), drop = FALSE]
  Linit <- t(solve(crossprod(anchor_data) + diag(1, r), crossprod(anchor_data, centered)))
  Linit[seq_len(r), ] <- diag(1, r)
  sampler_args <- list(Y = unname(panel), Zlags = unname(Zlags), Linit = unname(Linit),
                       H = H, iter = iter, warmup = warmup, thin = thin,
                       symmetric = !asym, initial = list(), save_states = TRUE,
                       joint_shock = shock_update == "joint",
                       joint_parameter = parameter_update != "current", square = square,
                       coupled = parameter_update == "coupled",
                       elliptical = impact_update == "elliptical",
                       inverse_temperatures = inverse_temperatures,
                       column_update = column_update, transport_update = transport_update)
  if (!is.null(proxy)) sampler_args$proxy <- proxy
  if (impact_spec$mode != "legacy") sampler_args$impact_spec <- impact_spec
  if (cores == 1L) {
    fit <- lapply(chain_seed, fair_factor_one_chain, args = sampler_args)
  } else if (.Platform$OS.type == "windows") {
    cluster <- parallel::makePSOCKcluster(cores)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    fit <- parallel::parLapply(cluster, chain_seed, fair_factor_one_chain, args = sampler_args)
  } else {
    fit <- parallel::mclapply(chain_seed, fair_factor_one_chain, args = sampler_args,
                              mc.cores = cores, mc.set.seed = FALSE)
  }
  for (i in seq_along(fit)) {
    if (!is.list(fit[[i]]) || is.null(fit[[i]]$draws)) stop("Chain ", i, " failed: ", as.character(fit[[i]])[1L])
  }

  dates <- rownames(Y)
  if (is.null(dates) && !is.null(proxy)) dates <- rownames(proxy$m)
  if (is.null(dates)) dates <- as.character(seq_len(nrow(Y)))
  labels <- list(series = series, factor = paste0("factor", seq_len(r)),
                 shock = c(if (is.null(proxy)) "observed" else "target", backgrounds),
                 sign = if (asym) c("positive", "negative") else "shared",
                 horizon = as.character(0:H), date = dates)
  if (!is.null(proxy)) labels$proxy <- colnames(proxy$m)
  draws <- lapply(fit, function(chain) fair_factor_names(chain$draws, order(permutation), labels, rows))
  curves <- lapply(draws, fair_factor_irfs, labels = labels, H = H)
  for (j in seq_along(draws)) {
    zero <- curves[[j]][, , seq_along(labels$sign), 1L, , drop = FALSE]
    dimnames(zero)$sign <- labels$sign
    draws[[j]]$measured_impact <- array(zero, dim(zero)[-4L], dimnames(zero)[-4L])
  }
  estimates <- function(field) fair_factor_intervals(lapply(draws, "[[", field))
  signed <- fair_factor_intervals(curves)
  unit <- signed
  unit$mean[, , 2L, ] <- -signed$mean[, , 2L, ]
  unit$low[, , 2L, ] <- -signed$high[, , 2L, ]
  unit$high[, , 2L, ] <- -signed$low[, , 2L, ]
  differences <- lapply(curves, function(x) {
    delta <- x[, , 1L, , , drop = FALSE] - x[, , 2L, , , drop = FALSE]
    array(delta, dim(x)[-3L], dimnames(x)[-3L])
  })
  contrast <- fair_factor_intervals(differences, probs = c(.05, .95), limits = c("low90", "high90"))
  innovations <- estimates("u")
  n_draw <- vapply(draws, function(d) dim(d$u)[3L], integer(1))
  if (length(backgrounds)) {
    signs <- lapply(draws, function(d) apply(d$u > 0, c(1L, 2L), sum))
    innovations$prob_positive <- Reduce("+", signs) / sum(n_draw)
  } else innovations$prob_positive <- innovations$mean
  fixed <- array(impact_spec$fixed, c(r, length(labels$shock), length(labels$sign)))
  info <- fair_factor_diagnostics(draws, curves, anchors, H, fixed)
  info$acceptance <- lapply(fit, "[[", "acceptance")
  info$proposal_scale <- lapply(fit, "[[", "proposal_scale")
  info$interweaving <- lapply(fit, "[[", "interweaving")
  names(info$acceptance) <- names(info$proposal_scale) <- names(info$interweaving) <- paste0("chain", seq_along(fit))
  if (shock_update == "joint") {
    info$shock_blocks <- stats::setNames(lapply(fit, "[[", "shock_blocks"), names(info$acceptance))
  }
  if (parameter_update != "current") {
    info$parameter_blocks <- stats::setNames(lapply(fit, "[[", "parameter_blocks"), names(info$acceptance))
  }
  if (column_update) info$column_blocks <- stats::setNames(lapply(fit, "[[", "column_blocks"), names(info$acceptance))
  if (transport_update) info$transport_blocks <- stats::setNames(lapply(fit, "[[", "transport_blocks"), names(info$acceptance))
  if (impact_update == "elliptical") info$ellipse <- stats::setNames(lapply(fit, "[[", "ellipse"), names(info$acceptance))
  if (length(inverse_temperatures) > 1L) info$tempering <- stats::setNames(lapply(fit, "[[", "tempering"), names(info$acceptance))
  if (impact_spec$mode != "legacy") {
    info$impact <- stats::setNames(lapply(fit, "[[", "impact_diagnostics"), names(info$acceptance))
  }
  if (impact_spec$mode == "dense") {
    orientation <- lapply(draws, function(chain) {
      # All mixed determinants have the same sign, so one branch suffices.
      bg <- if (square) chain$full_impact else chain$impact
      signs <- vapply(seq_len(dim(bg)[4L]), function(i) {
        determinant(matrix(bg[, , 1L, i], r, r), logarithm = TRUE)$sign
      }, integer(1))
      c(negative_fraction = mean(signs < 0), switches = sum(diff(signs) != 0))
    })
    info$orientation <- as.data.frame(do.call(rbind, orientation))
    rownames(info$orientation) <- names(info$acceptance)
  }
  pnames <- c("a", "b", "c", "impact")
  if (impact_spec$mode != "legacy") pnames <- c(pnames, "target_impact")
  params <- stats::setNames(lapply(pnames, estimates), pnames)
  out <- list(irf = list(unit_response = unit, signed_slope = signed, asymmetry = contrast),
              impact = list(factor = estimates("full_impact"), measured = estimates("measured_impact"),
                            specification = impact),
              factors = estimates("factor"), innovations = innovations, loadings = estimates("loadings"),
              intercept = estimates("alpha"), variance = estimates("variance"), parameters = params,
              diagnostics = info, data = list(likelihood_rows = rows, anchors = series[anchors],
                anchor_indices = anchors, series = series, shocks = labels$shock, chain_seeds = chain_seed,
                H = H, r = r, symmetric = !asym, impact_mode = impact_spec$mode,
                shock_structure = shock_structure, column_update = column_update, transport_update = transport_update,
                shock_update = shock_update, parameter_update = parameter_update,
                iter = iter, warmup = warmup, thin = thin))
  if (impact_update != "current") out$data$impact_update <- impact_update
  if (length(inverse_temperatures) > 1L) out$data$inverse_temperatures <- inverse_temperatures
  if (!is.null(proxy)) {
    field <- function(name) lapply(draws, "[[", name)
    out$proxy <- fair_proxy_summary(field("target"), field("proxy_mean"), field("proxy_omega"),
                                    field("proxy_rho"), proxy, dates)
    grid <- expand.grid(series = series, horizon = 0:H, KEEP.OUT.ATTRS = FALSE,
                        stringsAsFactors = FALSE)
    if (asym) {
      # A known anchor contrast, or a zero factor contrast at every anchor,
      # has no MCMC sampling variation on impact.
      target_delta <- fixed[, 1L, 1L] - fixed[, 1L, 2L]
      free <- rep(TRUE, nrow(grid))
      free[anchors] <- is.na(target_delta)
      if (all(!is.na(target_delta) & target_delta == 0)) free[grid$horizon == 0L] <- FALSE
      traces <- lapply(differences, function(d) {
        matrix(d[, 1L, , , drop = FALSE], nrow = nrow(grid))[free, , drop = FALSE]
      })
      metrics <- c("rhat", "ess_bulk", "ess_tail")
      diagnostics <- fair_proxy_chain_diagnostics(traces, paste(grid$series[free], grid$horizon[free]))
      grid[metrics] <- NA_real_
      grid[free, metrics] <- diagnostics[metrics]
    } else {
      # The contrast is fixed at zero by the model and has no sampling variance.
      grid$rhat <- grid$ess_bulk <- grid$ess_tail <- NA_real_
    }
    out$proxy$contrast_diagnostics <- grid
    if (ncol(proxy$m) == 2L) {
      colnames(Y) <- series
      out$proxy$moment <- fair_proxy_moment(Y, Z, H)
    }
  }
  if (keep_draws) out$draws <- stats::setNames(draws, paste0("chain", seq_along(draws)))
  out
}

fair_factor_one_chain <- function(chain_seed, args) {
  set.seed(chain_seed)
  do.call(fair_factor_chain_cpp, args)
}

fair_factor_names <- function(d, restore, labels, rows) {
  d$alpha <- d$alpha[restore, , drop = FALSE]
  d$variance <- d$variance[restore, , drop = FALSE]
  d$loadings <- d$loadings[restore, , , drop = FALSE]
  n <- dim(d$alpha)[2L]
  axis <- list(series = labels$series, factor = labels$factor, shock = labels$shock,
               sign = labels$sign, latent = labels$shock[-1L], date = labels$date, draw = NULL)
  dims <- list(alpha = c("series", "draw"), variance = c("series", "draw"),
               loadings = c("series", "factor", "draw"), factor = c("date", "factor", "draw"),
               u = c("date", "latent", "draw"), impact = c("factor", "latent", "sign", "draw"))
  if (!is.null(d$target_impact)) dims$target_impact <- c("factor", "sign", "draw")
  if (!is.null(labels$proxy)) {
    axis$proxy <- labels$proxy
    dims$target <- c("date", "draw")
    for (key in c("proxy_mean", "proxy_omega", "proxy_rho")) dims[[key]] <- c("proxy", "draw")
  }
  for (nm in c("a", "b", "c")) dims[[nm]] <- c("factor", "shock", "sign", "draw")
  for (nm in names(dims)) {
    keys <- dims[[nm]]
    nm_axes <- axis[keys]
    if (nm == "factor") nm_axes$date <- labels$date[rows]
    expected <- c(lengths(nm_axes[-length(keys)]), n)
    if (!identical(as.integer(dim(d[[nm]])), as.integer(expected))) {
      stop("Unexpected sampler dimensions for ", nm, ".")
    }
    dimnames(d[[nm]]) <- nm_axes
  }
  d$full_impact <- fair_factor_full_impact(d)
  d
}

fair_factor_full_impact <- function(d) {
  full <- d$a
  if (is.null(d$target_impact)) {
    # Saved legacy draws carry the Gaussian parameters for the target at zero.
    full[, 1L, , ] <- d$a[, 1L, , ] * exp(-0.5 * (d$b[, 1L, , ] / d$c[, 1L, , ])^2)
  } else {
    full[, 1L, , ] <- d$target_impact
  }
  if (length(d$impact)) full[, -1L, , ] <- d$impact
  full
}

# Transform factor responses through the loading matrix from the same draw.
fair_factor_irfs <- function(d, labels, H) {
  nr <- dim(d$a)[1L]
  nq <- dim(d$a)[2L]
  ns <- dim(d$a)[3L]
  nd <- dim(d$a)[4L]
  np <- length(labels$series)
  kernel <- array(0, c(nr, nq, ns, H + 1L, nd))
  kernel[, , , 1L, ] <- if (is.null(d$full_impact)) fair_factor_full_impact(d) else d$full_impact
  for (h in seq_len(H)) {
    kernel[, , , h + 1L, ] <- d$a * exp(-0.5 * ((h - d$b) / d$c)^2)
  }
  curves <- array(0, c(np, nq, ns, H + 1L, nd))
  for (i in seq_len(nd)) {
    L <- matrix(d$loadings[, , i], nrow = np, ncol = nr)
    curves[, , , , i] <- L %*% matrix(kernel[, , , , i], nrow = nr)
  }
  sides <- if (ns == 2L) c(1L, 2L) else c(1L, 1L)
  curves <- curves[, , sides, , , drop = FALSE]
  dimnames(curves) <- list(series = labels$series, shock = labels$shock, sign = c("positive", "negative"),
                           horizon = as.character(0:H), draw = NULL)
  curves
}

fair_factor_intervals <- function(chains, probs = c(.025, .975), limits = c("low", "high")) {
  dims <- dim(chains[[1L]])
  last <- length(dims)
  row_dims <- dims[-last]
  nstate <- prod(row_dims)
  if (!nstate) {
    empty <- array(numeric(), row_dims, dimnames = dimnames(chains[[1L]])[-last])
    return(stats::setNames(list(empty, empty, empty), c("mean", limits)))
  }
  all_draws <- do.call(cbind, lapply(chains, matrix, nrow = nstate))
  pack <- function(v) array(v, row_dims, dimnames(chains[[1L]])[-last])
  bounds <- apply(all_draws, 1L, stats::quantile, probs = probs, names = FALSE)
  out <- list(mean = pack(rowMeans(all_draws)))
  out[[limits[1L]]] <- pack(bounds[1L, ])
  out[[limits[2L]]] <- pack(bounds[2L, ])
  out
}

# Diagnose free scalar parameters, loading-transformed responses on selected
# horizons, and representative dates for both inferred paths. Exclude entries
# fixed by the measurement and impact restrictions.
fair_factor_diagnostics <- function(draws, curves, anchors, H, fixed) {
  template <- draws[[1L]]
  nd <- dim(template$a)[4L]
  nchain <- length(draws)
  terms <- groups <- character()
  traces <- list()
  add <- function(field, category, chain_values, mask) {
    x <- chain_values[[1L]]
    dims <- dim(x)
    rank <- length(dims) - 1L
    axes <- dimnames(x)[seq_len(rank)]
    idx <- which(mask)
    if (!length(idx)) return(invisible(NULL))
    coords <- arrayInd(idx, dims[seq_len(rank)])
    names <- vapply(seq_len(nrow(coords)), function(i) {
      paste(vapply(seq_len(rank), function(j) axes[[j]][coords[i, j]], character(1)), collapse = ",")
    }, character(1))
    terms <<- c(terms, paste0(field, "[", names, "]"))
    groups <<- c(groups, rep(category, length(idx)))
    traces[[length(traces) + 1L]] <<- lapply(chain_values, function(a) {
      matrix(a, ncol = nd)[idx, , drop = FALSE]
    })
  }
  fields <- c("alpha", "variance", "loadings", "a", "b", "c", "impact", "factor", "u")
  if (!is.null(template$target_impact)) fields <- c(fields, "target_impact")
  for (field in fields) {
    category <- switch(field, alpha = "intercept", variance = "variance", loadings = "loading",
                       impact = "impact", target_impact = "impact", factor = "factor", u = "innovation", "kernel")
    dims <- dim(template[[field]])
    mask <- array(TRUE, utils::head(dims, -1L))
    if (field == "loadings") mask[anchors, ] <- FALSE
    if (field == "impact") mask[] <- is.na(fixed[, -1L, , drop = FALSE])
    if (field == "target_impact") mask[] <- is.na(fixed[, 1L, , drop = FALSE])
    if (field %in% c("factor", "u")) {
      mask[] <- FALSE
      mask[unique(c(1L, ceiling(dims[1L] / 2), dims[1L])), ] <- TRUE
    }
    add(field, category, lapply(draws, "[[", field), mask)
  }
  dims <- dim(curves[[1L]])
  irf_mask <- array(FALSE, dims[1:4])
  irf_mask[, , seq_len(dim(template$a)[3L]), unique(c(1L, floor(H / 2) + 1L, H + 1L))] <- TRUE
  for (s in seq_len(dim(fixed)[3L])) {
    # Fixed factor impacts also fix the corresponding anchor's response.
    irf_mask[anchors, , s, 1L] <- is.na(fixed[, , s, drop = FALSE])
    zero_columns <- apply(fixed[, , s, drop = FALSE], 2L, function(x) all(!is.na(x) & x == 0))
    irf_mask[, zero_columns, s, 1L] <- FALSE
  }
  add("psi", "irf", curves, irf_mask)
  per_chain <- lapply(seq_len(nchain), function(i) do.call(rbind, lapply(traces, "[[", i)))
  stats <- function(z) {
    c(rhat = posterior::rhat(z), ess_bulk = posterior::ess_bulk(z), ess_tail = posterior::ess_tail(z))
  }
  pooled <- t(vapply(seq_along(terms), function(i) {
    stats(matrix(unlist(lapply(per_chain, function(x) x[i, ]), use.names = FALSE), nd, nchain))
  }, c(rhat = 0, ess_bulk = 0, ess_tail = 0)))
  by_chain <- lapply(seq_len(nchain), function(j) {
    chain <- per_chain[[j]]
    measured <- t(vapply(seq_along(terms), function(i) stats(matrix(chain[i, ], ncol = 1L)),
                         c(rhat = 0, ess_bulk = 0, ess_tail = 0)))
    data.frame(chain = j, term = terms, group = groups, measured, row.names = NULL)
  })
  list(summary = data.frame(term = terms, group = groups, pooled, row.names = NULL),
       by_chain = do.call(rbind, by_chain))
}
