# Run from the repository root with the corrected FAIRR package installed:
# Rscript --vanilla validation/corrected/geweke.R [workers] [output_directory]
# The archived script supplies generic paired-MCSE and transition summaries.
archive <- new.env(parent = globalenv())
sys.source("validation/geweke.R", envir = archive)

joint_design <- function(K, S) {
  set.seed(314590)
  n_raw <- 36L
  H <- 6L
  z <- as.numeric(scale(rnorm(n_raw)))
  series <- if (S == 1L) list(z) else list(pmax(z, 0), pmin(z, 0))
  # Work in orthonormal coordinates orthogonal to an intercept and time trend.
  # Stan receives only the transformed rows, with N equal to their count.
  n <- n_raw - H
  Q <- qr.Q(qr(cbind(1, seq_len(n))), complete = TRUE)[, -(1:2), drop = FALSE]
  make_lags <- function(x) crossprod(Q, embed(x, H + 1L))
  lag_array <- function(shift) {
    cols <- series
    if (shift) cols[[S]] <- c(0, head(cols[[S]], -1L))
    X <- array(0, c(S, ncol(Q), H + 1L))
    for (s in seq_len(S)) X[s, , ] <- make_lags(cols[[s]])
    X
  }
  d <- list(K = K, S = S, H = H, N = ncol(Q), Z_lags = lag_array(FALSE),
            sigma_scale = 0.8, sdpar = 0.75,
            prior_a = as.array(if (K == 1) 0.65 else c(0.85, -0.75)),
            prior_b = as.array(if (K == 1) 2.1 else c(2, 3.2)),
            prior_c = as.array(if (K == 1) 1.05 else c(1.1, 1.35)))
  list(data = d, Q = Q, series = series, shifted_lags = lag_array(TRUE))
}

joint_prior <- function(d) {
  posnorm <- function(m) {
    repeat {
      draw <- rnorm(1, m, d$sdpar)
      if (draw > 0) return(draw)
    }
  }
  a <- b <- width <- matrix(0, d$S, d$K)
  for (s in seq_len(d$S)) {
    a[s, ] <- rnorm(d$K, d$prior_a, d$sigma_scale)
    repeat {
      centers <- rnorm(d$K, d$prior_b, d$sdpar)
      if (all(diff(centers) > 0)) break
    }
    b[s, ] <- centers
    width[s, ] <- vapply(d$prior_c, posnorm, numeric(1))
  }
  list(a = a, b = b, c = width, sigma = rexp(1L, rate = 1 / d$sigma_scale))
}

flat_state <- function(theta) {
  vals <- lapply(c("a", "b", "c"), function(p) {
    x <- theta[[p]]
    index <- arrayInd(seq_along(x), dim(x))
    setNames(as.numeric(x), sprintf("%s[%d,%d]", p, index[, 1], index[, 2]))
  })
  c(unlist(vals), sigma = theta$sigma)
}

ref_curve <- function(theta, h, s) {
  # A ratio of normal densities is a unit-height Gaussian in the package convention.
  psi <- numeric(length(h))
  for (k in seq_len(ncol(theta$a))) {
    m <- theta$b[s, k]
    w <- theta$c[s, k]
    psi <- psi + theta$a[s, k] * exp(dnorm(h, m, w, log = TRUE) - dnorm(m, m, w, log = TRUE))
  }
  psi
}

ref_mean <- function(design, theta) {
  # Distinct from the matrix-product likelihood: convolve each signed time series
  # independently in original chronological order and project their sum at the end.
  d <- design$data
  raw <- numeric(nrow(design$Q))
  for (s in seq_len(d$S)) {
    mu <- stats::filter(design$series[[s]], ref_curve(theta, 0:d$H, s), sides = 1)
    raw <- raw + tail(as.numeric(mu), length(raw))
  }
  as.vector(crossprod(design$Q, raw))
}

moments <- function(design, theta, y) {
  d <- design$data
  v <- tanh(flat_state(theta))
  m <- c(v, setNames(v^2, paste0(names(v), "_sq")))
  residual <- (y - ref_mean(design, theta)) / theta$sigma
  curves <- matrix(0, d$S, 3L)
  for (s in seq_len(d$S)) {
    curves[s, ] <- tanh(ref_curve(theta, c(0L, d$H %/% 2L, d$H), s))
    shock <- as.vector(crossprod(design$Q, tail(design$series[[s]], nrow(design$Q))))
    m <- c(m, setNames(curves[s, ], paste0(c("impact", "middle", "last"), "_", s)),
           setNames(pnorm(sum(shock * residual) / sqrt(sum(shock^2))), paste0("z_resid_", s)))
  }
  if (d$S == 2L) {
    m <- c(m, setNames(curves[1L, ] * curves[2L, ], paste0("cross_sign_", c("impact", "middle", "last"))),
           middle_difference = curves[1L, 2L] - curves[2L, 2L])
  }
  c(m, residual_energy_pit = pchisq(sum(residual^2), df = d$N))
}

kernel <- function(model, theta, d, qrX, y, multiplier, seed) {
  # Tuning is a function of the conditioned-on data and an independent pilot only.
  scale <- sqrt(sum(qr.resid(qrX, y)^2) / (length(y) - qrX$rank))
  step <- multiplier * min(1, max(1e-8, scale)) / sqrt(d$N)
  depth <- 12L
  fit <- suppressWarnings(rstan::sampling(model, data = c(d, list(Y = y)), init = list(theta),
                 chains = 1L, iter = 8L, warmup = 0L, cores = 1L, seed = seed,
                 refresh = 0L, show_messages = FALSE,
                 control = list(adapt_engaged = FALSE, metric = "unit_e", stepsize = step,
                                max_treedepth = depth)))
  if (fit@mode != 0L) stop("Unsuccessful Stan transition at seed ", seed)
  state <- flat_state(theta)
  draws <- rstan::extract(fit, pars = names(theta), permuted = FALSE, inc_warmup = FALSE)
  next_state <- draws[dim(draws)[1L], 1L, names(state)]
  for (p in c("a","b","c")) {
    theta[[p]][] <- next_state[startsWith(names(next_state), paste0(p, "["))]
  }
  theta$sigma <- unname(next_state["sigma"])
  diag <- rstan::get_sampler_params(fit, inc_warmup = FALSE)[[1L]]
  init <- rstan::get_inits(fit)[[1L]]
  stopifnot(isTRUE(all.equal(as.numeric(flat_state(init)), as.numeric(state), tolerance = 1e-10)),
            nrow(diag) == 8L, max(abs(diag[, "stepsize__"] - step)) < 1e-10,
            all(is.finite(c(next_state, diag))))
  list(theta = theta, diagnostics = c(steps = nrow(diag),
       divergences = sum(diag[, "divergent__"]), depth_hits = sum(diag[, "treedepth__"] >= depth),
       acceptance = mean(diag[, "accept_stat__"]), movement = mean(abs(tanh(state) - tanh(next_state))),
       step_size = step))
}

run_paths <- function(model, design, n, multiplier, arm, workers, ids = seq_len(n)) {
  force(design)
  data <- design$data
  if (arm == "shifted_lag") data$Z_lags <- design$shifted_lags
  X <- do.call(cbind, lapply(seq_len(data$S), function(s) data$Z_lags[s, , ]))
  qrX <- qr(X)
  base_seed <- 184000000L + data$K * 1000000L + data$S * 100000L +
               match(arm, c("pilot", "production", "shifted_lag")) * 10000L
  path <- function(i) {
    set.seed(base_seed + i)
    seeds <- sample.int(.Machine$integer.max, 2L)
    theta <- initial <- joint_prior(data)
    records <- list()
    for (j in seq_len(if (arm == "pilot") 1L else 2L)) {
      y <- ref_mean(design, theta) + rnorm(data$N, sd = theta$sigma)
      if (j == 1L) before <- moments(design, theta, y)
      draw <- kernel(model, theta, data, qrX, y, multiplier, seeds[j])
      theta <- draw$theta
      records[[j]] <- draw$diagnostics
    }
    list(id = i, seed = base_seed + i, before = before, after = moments(design, theta, y),
         initial = flat_state(initial), final = flat_state(theta), diagnostics = do.call(rbind, records))
  }
  ans <- if (workers > 1L) {
    parallel::mclapply(ids, path, mc.cores = workers, mc.set.seed = FALSE)
  } else lapply(ids, path)
  if (any(vapply(ans, function(x) is.null(x) || inherits(x, "try-error"), logical(1)))) {
    stop("A Stan path failed; see the worker error.")
  }
  ans
}

main <- function(args) {
  workers <- if (length(args)) as.integer(args[1L]) else 2L
  dir <- if (length(args) > 1L) args[2L] else "validation/corrected/results"
  stopifnot(workers >= 1L)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  model <- get("stanmodels", asNamespace("FAIRR"))[["FAIRjoint"]]
  stopifnot(inherits(model, "stanmodel"))
  totals <- c(pilot = 64L, production = 2048L, shifted_lag = 256L)
  candidates <- c(.15, .08, .04)
  moments_table <- list()
  diagnostics <- list()
  raw <- list()
  start <- Sys.time()
  for (K in 1:2) for (S in 1:2) {
    design <- joint_design(K, S)
    tuning <- do.call(rbind, lapply(candidates, function(mult) {
      pilot <- run_paths(model, design, totals["pilot"], mult, "pilot", workers)
      cbind(S = S, archive$sampler_diagnostics(pilot, K, "pilot", mult))
    }))
    eligible <- tuning$divergences / tuning$transitions <= .001 & tuning$mean_acceptance >= .98
    mult <- if (any(eligible)) max(tuning$multiplier[eligible]) else min(candidates)
    diagnostics[[paste(K, S, "pilot")]] <- tuning
    for (arm in c("production", "shifted_lag")) {
      key <- paste(K, S, arm)
      message("K=", K, ", S=", S, ", ", arm, ", stepsize multiplier=", mult)
      x <- run_paths(model, design, totals[arm], mult, arm, workers)
      moments_table[[key]] <- cbind(S = S, archive$summarize_paths(x, K, arm))
      diagnostics[[key]] <- cbind(S = S, archive$sampler_diagnostics(x, K, arm, mult))
      raw[[key]] <- x
    }
  }
  table <- do.call(rbind, moments_table)
  table$p_holm <- ave(table$p, table$arm, FUN = function(x) p.adjust(x, method = "holm"))
  n_tests <- ave(table$p, table$arm, FUN = length)
  table$mde80_reference_sd <- (qnorm(1 - .05 / (2 * n_tests)) + qnorm(.8)) * table$mcse / table$reference_sd
  write.csv(table, file.path(dir, "geweke_moments.csv"), row.names = FALSE)
  write.csv(do.call(rbind, diagnostics), file.path(dir, "geweke_diagnostics.csv"), row.names = FALSE)
  saveRDS(list(raw = raw, totals = totals, candidates = candidates, session = sessionInfo(),
               started = start, finished = Sys.time()), file.path(dir, "geweke_paths.rds"))
  print(aggregate(p_holm ~ K + S + arm, table, min))
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
