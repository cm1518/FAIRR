#' Estimate factor moving averages with observed and latent shocks
#'
#' The measurement equation is Y = alpha + L F + e. The selected anchor rows
#' of L form the identity in the order supplied. Series-specific Gaussian
#' measurement errors are independent. A signed observed shock and r
#' independent standard normal latent innovations drive the factor histories.
#' Latent positive and negative parts are centered by their known expectations.
#' Latent impact matrices are lower triangular with positive diagonals.
#' Their entries at positive horizons and the entire observed-shock response
#' use a single Gaussian per factor, shock and sign.
#'
#' @param Y Finite numeric matrix with dates in rows and measured series in
#'   columns. Distinct column names identify the returned responses. Supply
#'   stationary series in the desired measurement units.
#' @param Z Finite numeric vector or one-column matrix, aligned with the rows
#'   of Y. A unit response is to one unit of this observed shock.
#' @param r Positive integer number of factors and latent shocks.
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
#' @details All parameters use the supplied measurement units. The intercept
#'   has a zero-mean normal prior with standard deviation 5. Free loadings,
#'   Gaussian amplitudes, and free off-diagonal impacts have independent
#'   standard normal priors. Diagonal impacts have half-normal priors with
#'   scale one. Measurement variances have inverse-gamma priors with shape 3
#'   and scale 2. Centers have normal priors with mean H/2 and standard
#'   deviation max(1,H/3); log widths have normal priors with mean
#'   log(max(1,H/4)) and standard deviation 0.55.
#' @return A list. `irf$signed_slope` and `irf$unit_response` contain means
#'   and pointwise 95 percent intervals as arrays indexed by series, shock,
#'   sign, and horizon 0:H. For a shock of size -1 the unit response equals
#'   the negative of the negative-side signed slope. `irf$asymmetry` gives the
#'   posterior mean and central 90 percent interval of the paired positive
#'   minus negative signed slopes. `factors`, `innovations`, `loadings`,
#'   `intercept`, and `variance` contain posterior means and pointwise 95
#'   percent intervals. `innovations$prob_positive` gives posterior sign
#'   probabilities on all T dates. `parameters` summarizes the factor response
#'   parameters. `diagnostics` contains rank-normalized split R-hat and bulk
#'   and tail effective sample sizes, within-chain summaries, shape-proposal
#'   acceptance rates, and per-chain interweaving proposal counts and tuning.
#'   `data` identifies the likelihood rows, anchors and seeds.
#' @export
factorfair <- function(Y, Z, r, anchors, H, K = 1L, asym = TRUE, chains = 4L,
                       iter = 2000L, warmup = floor(iter / 2), thin = 1L,
                       cores = 1L, seed = sample.int(.Machine$integer.max, 1L),
                       keep_draws = FALSE) {
  Y <- as.matrix(Y)
  if (!is.numeric(Y) || !nrow(Y) || !ncol(Y) || any(!is.finite(Y))) {
    stop("Y must be a nonempty finite numeric panel.")
  }
  Z <- fair_series(Z, "Z")
  if (length(Z) != nrow(Y)) stop("Y and Z must cover the same dates.")
  r <- fair_integer(r, "r", 1L, ncol(Y))
  H <- fair_integer(H, "H", 1L)
  if (H >= nrow(Y)) stop("The panel must contain more than H dates.")
  fair_integer(K, "K", 1L, 1L)
  for (x in list(asym, keep_draws)) {
    if (!is.logical(x) || length(x) != 1L || is.na(x)) stop("asym and keep_draws must be TRUE or FALSE.")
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
  Zlags <- stats::embed(Z, H + 1L)
  # Anchor regressions initialize free loadings; the identity restrictions
  # refer directly to measurement units. Ridge regularization is only for starts.
  centered <- scale(panel, center = TRUE, scale = FALSE)
  anchor_data <- centered[, seq_len(r), drop = FALSE]
  Linit <- t(solve(crossprod(anchor_data) + diag(1, r), crossprod(anchor_data, centered)))
  Linit[seq_len(r), ] <- diag(1, r)
  sampler_args <- list(Y = unname(panel), Zlags = unname(Zlags), Linit = unname(Linit),
                       H = H, iter = iter, warmup = warmup, thin = thin,
                       symmetric = !asym, initial = list(), save_states = TRUE)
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
  if (is.null(dates)) dates <- as.character(seq_len(nrow(Y)))
  labels <- list(series = series, factor = paste0("factor", seq_len(r)),
                 shock = c("observed", paste0("latent", seq_len(r))),
                 sign = if (asym) c("positive", "negative") else "shared",
                 horizon = as.character(0:H), date = dates)
  draws <- lapply(fit, function(chain) fair_factor_names(chain$draws, order(permutation), labels, rows))
  curves <- lapply(draws, fair_factor_irfs, labels = labels, H = H)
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
  signs <- lapply(draws, function(d) apply(d$u > 0, c(1L, 2L), sum))
  innovations$prob_positive <- Reduce("+", signs) / sum(n_draw)
  info <- fair_factor_diagnostics(draws, curves, anchors, H)
  info$acceptance <- lapply(fit, "[[", "acceptance")
  info$proposal_scale <- lapply(fit, "[[", "proposal_scale")
  info$interweaving <- lapply(fit, "[[", "interweaving")
  names(info$acceptance) <- names(info$proposal_scale) <- names(info$interweaving) <- paste0("chain", seq_along(fit))
  pnames <- c("a", "b", "c", "impact")
  params <- stats::setNames(lapply(pnames, estimates), pnames)
  out <- list(irf = list(unit_response = unit, signed_slope = signed, asymmetry = contrast),
              factors = estimates("factor"), innovations = innovations, loadings = estimates("loadings"),
              intercept = estimates("alpha"), variance = estimates("variance"), parameters = params,
              diagnostics = info, data = list(likelihood_rows = rows, anchors = series[anchors],
                anchor_indices = anchors, series = series, shocks = labels$shock, chain_seeds = chain_seed,
                H = H, r = r, symmetric = !asym, iter = iter, warmup = warmup, thin = thin))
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
  p <- length(labels$series)
  r <- length(labels$factor)
  q <- r + 1L
  s <- length(labels$sign)
  n <- dim(d$alpha)[2L]
  axis <- list(series = labels$series, factor = labels$factor, shock = labels$shock,
               sign = labels$sign, latent = labels$shock[-1L], date = labels$date, draw = NULL)
  dims <- list(alpha = c("series", "draw"), variance = c("series", "draw"),
               loadings = c("series", "factor", "draw"), factor = c("date", "factor", "draw"),
               u = c("date", "latent", "draw"), impact = c("factor", "latent", "sign", "draw"))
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
  d
}

# For each posterior draw, construct factor responses and transform through
# the loading matrix from the same draw. The first latent ordinate is a free
# triangular impact; positive horizons use the lagged Gaussian kernels.
fair_factor_irfs <- function(d, labels, H) {
  nr <- dim(d$a)[1L]
  nq <- dim(d$a)[2L]
  ns <- dim(d$a)[3L]
  nd <- dim(d$a)[4L]
  np <- length(labels$series)
  kernel <- array(0, c(nr, nq, ns, H + 1L, nd))
  for (h in 0:H) {
    kernel[, , , h + 1L, ] <- d$a * exp(-0.5 * ((h - d$b) / d$c)^2)
  }
  kernel[, -1L, , 1L, ] <- d$impact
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
# fixed by the anchor and triangular restrictions.
fair_factor_diagnostics <- function(draws, curves, anchors, H) {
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
  for (field in c("alpha", "variance", "loadings", "a", "b", "c", "impact", "factor", "u")) {
    category <- switch(field, alpha = "intercept", variance = "variance", loadings = "loading",
                       impact = "impact", factor = "factor", u = "innovation", "kernel")
    dims <- dim(template[[field]])
    mask <- array(TRUE, utils::head(dims, -1L))
    if (field == "loadings") mask[anchors, ] <- FALSE
    if (field == "impact") {
      for (s in seq_len(dim(mask)[3L])) mask[, , s] <- lower.tri(matrix(0, dims[1L], dims[2L]), diag = TRUE)
    }
    if (field %in% c("factor", "u")) {
      mask[] <- FALSE
      mask[unique(c(1L, ceiling(dims[1L] / 2), dims[1L])), ] <- TRUE
    }
    add(field, category, lapply(draws, "[[", field), mask)
  }
  dims <- dim(curves[[1L]])
  irf_mask <- array(FALSE, dims[1:4])
  irf_mask[, , seq_len(dim(template$a)[3L]), unique(c(1L, floor(H / 2) + 1L, H + 1L))] <- TRUE
  if (length(anchors) > 1L) {
    for (i in seq_len(length(anchors) - 1L)) {
      irf_mask[anchors[i], seq.int(i + 2L, length(anchors) + 1L), , 1L] <- FALSE
    }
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
