# Geweke (2004) joint-distribution check using the installed FAIRR Stan models.
# From the package root: Rscript --vanilla validation/geweke.R
# Optional CLI arguments: round (initial or holdout), workers, output directory.
# Defaults to holdout, two workers and validation/results.
# Independent exact-joint starts allow paired standard errors across replications.
# Each path alternates two posterior updates with one complete data refresh.
# The deliberately wrong fit shifts Z one date later in the Stan data only.

settings <- function(K) {
  N <- 28L
  H <- 6L
  # Asymmetric deterministic design distinguishes the impact and all six lags.
  set.seed(87213)
  z <- as.numeric(scale(rnorm(N)))
  d <- list(N = N, H = H, Z = z, sigma_scale = 1, sdpar = 0.75)
  if (K == 1L) {
    c(d, list(prior_a = 0.65, prior_b = 2.1, prior_c = 1.05))
  } else {
    c(d, list(prior_a1 = 0.85, prior_b1 = 2.0, prior_c1 = 1.1,
              prior_a2 = -0.75, prior_b2 = 3.2, prior_c2 = 1.35))
  }
}

draw_prior <- function(d, K) {
  positive_normal <- function(mu) {
    repeat {
      x <- rnorm(1, mu, d$sdpar)
      if (x > 0) return(x)
    }
  }
  if (K == 1L) {
    theta <- c(a = rnorm(1, d$prior_a, d$sigma_scale), b = rnorm(1, d$prior_b, d$sdpar),
               c = positive_normal(d$prior_c))
  } else {
    # Stan specifies a product density restricted to b1 < b2. Reject the pair.
    repeat {
      centers <- rnorm(2, c(d$prior_b1, d$prior_b2), d$sdpar)
      if (centers[1] < centers[2]) break
    }
    theta <- c(a1 = rnorm(1, d$prior_a1, d$sigma_scale), b1 = centers[1],
               c1 = positive_normal(d$prior_c1), a2 = rnorm(1, d$prior_a2, d$sigma_scale),
               b2 = centers[2], c2 = positive_normal(d$prior_c2))
  }
  c(theta, sigma = rexp(1, rate = 1 / d$sigma_scale))
}

reference_curve <- function(theta, h) {
  # dnorm ratios implement unit-peak Gaussians in the package's width convention.
  component <- function(a, b, width) {
    theta[[a]] * exp(dnorm(h, theta[[b]], theta[[width]], log = TRUE) -
                       dnorm(theta[[b]], theta[[b]], theta[[width]], log = TRUE))
  }
  if ("a" %in% names(theta)) return(component("a", "b", "c"))
  component("a1", "b1", "c1") + component("a2", "b2", "c2")
}

reference_mean <- function(d, theta) {
  psi <- reference_curve(theta, 0:d$H)
  as.numeric(stats::filter(d$Z, psi, sides = 1))[-seq_len(d$H)]
}

observations <- function(d, theta) {
  mu <- reference_mean(d, theta)
  # The first H observations are conditioned out. Their finite placeholders are fixed.
  c(numeric(d$H), mu + theta[["sigma"]] * rnorm(length(mu)))
}

test_moments <- function(d, theta, Y) {
  n <- d$N - d$H
  residual <- (tail(Y, n) - reference_mean(d, theta)) / theta[["sigma"]]
  psi <- reference_curve(theta, c(0L, d$H %/% 2L, d$H))
  values <- c(tanh(theta), tanh(theta)^2, tanh(psi), pchisq(sum(residual^2), df = n),
              pnorm(sum(residual * tail(d$Z, n)) / sqrt(sum(tail(d$Z, n)^2))))
  names(values) <- c(names(theta), paste0(names(theta), "_sq"), "impact", "middle",
                     "last", "residual_energy_pit", "shock_projection_pit")
  values
}

transition <- function(model, d, theta, Y, multiplier, shift, stan_seed, depth) {
  if (shift) d$Z <- c(0, head(d$Z, -1L))
  design <- embed(d$Z, d$H + 1L)
  scatter <- sqrt(sum(qr.resid(qr(design), tail(Y, nrow(design)))^2) /
                    (nrow(design) - ncol(design)))
  # The step size depends only on data held fixed during the posterior transition.
  # This keeps the same posterior invariant at every data refresh, including low-noise draws.
  step <- multiplier * min(1, max(1e-8, scatter)) / sqrt(nrow(design))
  fit <- suppressWarnings(rstan::sampling(model, data = c(d, list(Y = Y)), chains = 1L,
                         cores = 1L, iter = 8L, warmup = 0L, refresh = 0L,
                         init = list(as.list(theta)), seed = stan_seed, show_messages = FALSE,
                         control = list(adapt_engaged = FALSE, metric = "unit_e",
                                        stepsize = step, max_treedepth = depth)))
  if (fit@mode != 0L) stop("Stan failed for seed ", stan_seed)
  post <- rstan::extract(fit, pars = names(theta), permuted = FALSE, inc_warmup = FALSE)
  state <- post[dim(post)[1], 1, names(theta)]
  diagnostics <- rstan::get_sampler_params(fit, inc_warmup = FALSE)[[1L]]
  init <- unlist(rstan::get_inits(fit)[[1L]])[names(theta)]
  stopifnot(isTRUE(all.equal(as.numeric(init), as.numeric(theta), tolerance = 1e-10)),
            nrow(diagnostics) == 8L, max(abs(diagnostics[, "stepsize__"] - step)) < 1e-10)
  if (!all(is.finite(c(state, diagnostics)))) stop("Nonfinite transition for seed ", stan_seed)
  list(theta = state, diagnostics = c(steps = nrow(diagnostics),
       divergences = sum(diagnostics[, "divergent__"]), depth_hits = sum(diagnostics[, "treedepth__"] >= depth),
       acceptance = mean(diagnostics[, "accept_stat__"]), movement = mean(abs(tanh(state) - tanh(theta))),
       step_size = step))
}

run_path <- function(id, K, model, d, multiplier, experiment, shift = FALSE, pilot = FALSE) {
  force(d) # Evaluate a caller-supplied design before initializing the path's stream.
  replication_seed <- experiment$base_seed + K * 1000000L + as.integer(shift) * 200000L +
                      as.integer(pilot) * 400000L + id
  set.seed(replication_seed)
  seeds <- sample.int(.Machine$integer.max, 2L)
  theta <- draw_prior(d, K)
  Y <- observations(d, theta)
  before <- test_moments(d, theta, Y)
  theta_initial <- theta
  diagnostics <- list()
  for (j in seq_len(if (pilot) 1L else 2L)) {
    if (j > 1L) Y <- observations(d, theta)
    result <- transition(model, d, theta, Y, multiplier, shift, seeds[j], experiment$depth)
    theta <- result$theta
    diagnostics[[j]] <- result$diagnostics
  }
  list(id = id, seed = replication_seed, before = before, after = test_moments(d, theta, Y),
       initial = theta_initial, final = theta, diagnostics = do.call(rbind, diagnostics))
}

paths <- function(n, K, model, d, multiplier, experiment, workers, shift = FALSE, pilot = FALSE) {
  run <- function(i) run_path(i, K, model, d, multiplier, experiment, shift, pilot)
  out <- if (workers == 1L) lapply(seq_len(n), run) else {
    parallel::mclapply(seq_len(n), run, mc.cores = workers, mc.set.seed = FALSE)
  }
  if (any(vapply(out, function(x) inherits(x, "try-error") || is.null(x), logical(1)))) {
    stop("At least one Stan path failed; inspect worker errors.")
  }
  out
}

summarize_paths <- function(x, K, arm) {
  before <- do.call(rbind, lapply(x, "[[", "before"))
  after <- do.call(rbind, lapply(x, "[[", "after"))
  delta <- after - before
  n <- nrow(delta)
  se <- apply(delta, 2L, sd) / sqrt(n)
  if (any(!is.finite(se) | se <= 0)) stop("Insufficient posterior movement.")
  m <- colMeans(delta)
  z <- m / se
  data.frame(K = K, arm = arm, n = n, moment = names(m), direct = colMeans(before),
             successive = colMeans(after), difference = m, mcse = se,
             lower95 = m - qt(.975, n - 1L) * se, upper95 = m + qt(.975, n - 1L) * se,
             reference_sd = apply(before, 2L, sd), stat = z, p = 2 * pt(-abs(z), n - 1L),
             row.names = NULL)
}

sampler_diagnostics <- function(x, K, arm, multiplier) {
  mat <- do.call(rbind, lapply(x, "[[", "diagnostics"))
  data.frame(K = K, arm = arm, multiplier = multiplier, blocks = nrow(mat),
             transitions = sum(mat[, "steps"]), divergences = sum(mat[, "divergences"]),
             depth_hits = sum(mat[, "depth_hits"]), mean_acceptance = mean(mat[, "acceptance"]),
             unchanged_blocks = sum(mat[, "movement"] == 0), median_movement = median(mat[, "movement"]),
             median_step_size = median(mat[, "step_size"]))
}

main <- function(args) {
  round <- if (length(args)) match.arg(args[1], c("initial", "holdout")) else "holdout"
  workers <- if (length(args) >= 2L) as.integer(args[2]) else 2L
  dir <- if (length(args) >= 3L) args[3] else "validation/results"
  stopifnot(workers >= 1L)
  experiment <- if (round == "initial") {
    list(reps = 256L, controls = 64L, base_seed = 68200000L, depth = 10L, pilots = 8L,
         candidates = c(.35, .15, .06), max_divergent_rate = 0, min_acceptance = .9)
  } else {
    list(reps = 2048L, controls = 256L, base_seed = 93200000L, depth = 12L, pilots = 64L,
         candidates = c(.15, .08, .04), max_divergent_rate = .001, min_acceptance = .98)
  }
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  mod <- get("stanmodels", envir = asNamespace("FAIRR"))
  start <- Sys.time()
  raw <- list()
  moments <- list()
  diag <- list()
  for (K in 1:2) {
    model <- mod[[c("FAIRone", "FAIRtwo")[K]]]
    d <- settings(K)
    # Candidates use common pilot draws/seeds; reporting arms use disjoint random streams.
    candidates <- experiment$candidates
    tuning <- do.call(rbind, lapply(candidates, function(mult) {
      ans <- paths(experiment$pilots, K, model, d, mult, experiment, workers, pilot = TRUE)
      sampler_diagnostics(ans, K, "pilot", mult)
    }))
    eligible <- tuning$divergences / tuning$transitions <= experiment$max_divergent_rate &
                tuning$mean_acceptance >= experiment$min_acceptance
    multiplier <- if (any(eligible)) max(tuning$multiplier[eligible]) else min(candidates)
    diag[[paste(K, "pilot")]] <- tuning
    for (shift in c(FALSE, TRUE)) {
      arm <- if (shift) "shifted_lag" else "production"
      key <- paste(K, arm)
      message("K=", K, " ", arm, ", multiplier=", multiplier, " at ", Sys.time())
      result <- paths(if (shift) experiment$controls else experiment$reps, K, model, d,
                      multiplier, experiment, workers, shift)
      raw[[key]] <- result
      moments[[key]] <- summarize_paths(result, K, arm)
      diag[[key]] <- sampler_diagnostics(result, K, arm, multiplier)
    }
  }
  moments <- do.call(rbind, moments)
  # Separate test families for the production models and the deliberately corrupted control.
  moments$p_holm <- ave(moments$p, moments$arm, FUN = function(p) p.adjust(p, method = "holm"))
  moments$mde80_reference_sd <- (qnorm(1 - .05 / (2 * ave(moments$p, moments$arm, FUN = length))) +
                                  qnorm(.8)) * moments$mcse / moments$reference_sd
  base <- file.path(dir, paste0("geweke_", round, "_"))
  write.csv(moments, paste0(base, "moments.csv"), row.names = FALSE)
  write.csv(do.call(rbind, diag), paste0(base, "diagnostics.csv"), row.names = FALSE)
  saveRDS(list(raw = raw, settings = lapply(1:2, settings), args = args, session = sessionInfo(),
               experiment = experiment, started = start, finished = Sys.time()), paste0(base, "paths.rds"))
  print(aggregate(p_holm ~ K + arm, moments, min))
  print(do.call(rbind, diag))
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
