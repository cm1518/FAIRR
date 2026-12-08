# Run from the repository root with the freshly built FAIRR on .libPaths().
# Rscript --vanilla validation/checks.R [output.csv]
args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[[1]] else "validation/results/checks.csv"
suppressPackageStartupMessages(library(FAIRR))
suppressPackageStartupMessages(library(rstan))
results <- list()

record <- function(name, status, observed, expected, max_error, detail) {
  results[[length(results) + 1L]] <<- data.frame(
    check = name, status = status, observed = observed, expected = expected,
    max_error = max_error, detail = detail, stringsAsFactors = FALSE)
}

description <- function(x) {
  if (!length(x)) return("empty")
  if (!is.numeric(x)) return(paste(x, collapse = ","))
  if (length(x) <= 6L) return(paste(format(x, digits = 8), collapse = ","))
  paste0("length ", length(x), ", range ", paste(format(range(x), digits = 8), collapse = " to "))
}

compare <- function(name, actual, expected, detail, tol = 1e-9) {
  if (is.numeric(actual) && is.numeric(expected) && length(actual) == length(expected) &&
      length(actual) > 0 && all(is.finite(c(actual, expected)))) {
    error <- max(abs(as.numeric(actual) - as.numeric(expected)))
    ok <- error <= tol
  } else {
    error <- NA_real_
    ok <- identical(unname(actual), unname(expected))
  }
  record(name, if (ok) "pass" else "discrepancy", description(actual),
         description(expected), error, detail)
}

group <- function(name, run) {
  tryCatch(run(), error = function(e) {
    record(name, "execution_error", conditionMessage(e), "completed", NA_real_,
           "Unexpected error while executing this group. Its later checks were skipped.")
  })
}

models <- getFromNamespace("stanmodels", "FAIRR")
basis <- function(h, a, b, c) a * exp(-0.5 * ((h - b) / c)^2)
curve <- function(h, p, K) {
  if (K == 1L) return(basis(h, p$a, p$b, p$c))
  basis(h, p$a1, p$b1, p$c1) + basis(h, p$a2, p$b2, p$c2)
}

# Independent forward accumulation: an impulse at date s contributes to y[s+h].
# This computes the expected signal without forming the Stan lag matrix.
forward <- function(z, psi) {
  mu <- numeric(length(z))
  for (s in which(z != 0)) {
    dates <- s:min(length(z), s + length(psi) - 1L)
    mu[dates] <- mu[dates] + z[s] * psi[seq_along(dates)]
  }
  mu
}

stan_check <- function(K) {
  H <- 4L
  N <- 17L
  z <- numeric(N)
  z[c(1, 7, 17)] <- c(0.8, -1.3, 0.4)
  y <- cos(seq_len(N) / 2) + seq_len(N) / 13
  centers <- if (K == 1L) c(a = 0.3, b = -0.1, c = 1.1) else
    c(a1 = 0.8, b1 = 0.1, c1 = 0.9, a2 = -0.25, b2 = 2.4, c2 = 1.2)
  p <- as.list(c(centers, sigma = 0.8))
  sdpar <- 1.7
  scale <- 0.91
  hypers <- as.list(setNames(centers, paste0("prior_", names(centers))))
  data <- c(list(Y = y, Z = z, N = N, H = H, sdpar = sdpar, sigma_scale = scale), hypers)
  model <- models[[c("FAIRone", "FAIRtwo")[K]]]
  at_point <- function(d) {
    rstan::sampling(model, data = d, chains = 1, iter = 2, warmup = 0, refresh = 0,
                    init = list(p), seed = 721L, algorithm = "Fixed_param")
  }
  fit <- at_point(data)
  label <- function(s) paste0("stan/K", K, "/", s)
  psi <- curve(0:H, p, K)
  compare(label("gaussian_curve"), as.numeric(rstan::extract(fit, pars = "psi")$psi[1, ]),
          psi, "Compiled transformed parameter at a fixed parameter vector, horizons 0:H.")

  lp <- function(theta, target, jacobian = FALSE) {
    rstan::log_prob(target, rstan::unconstrain_pars(target, theta),
                    adjust_transform = jacobian, gradient = FALSE)
  }
  ref <- function(theta, d) {
    locs <- unlist(theta[names(centers)])
    sd <- ifelse(startsWith(names(locs), "a"), d$sigma_scale, d$sdpar)
    keep <- seq.int(d$H + 1L, d$N)
    mu <- forward(d$Z, curve(0:d$H, theta, K))
    sum(dnorm(d$Y[keep], mu[keep], theta$sigma, log = TRUE)) +
      sum(dnorm(locs, centers, sd, log = TRUE)) + dexp(theta$sigma, 1 / d$sigma_scale, log = TRUE)
  }

  # Perturb each parameter individually so an offsetting error in two terms
  # cannot hide in a single joint comparison. Differencing removes constants.
  actual <- expected <- numeric(length(p))
  for (j in seq_along(p)) {
    q <- p
    q[[j]] <- q[[j]] + 0.12 + 0.03 * j
    actual[j] <- lp(q, fit) - lp(p, fit)
    expected[j] <- ref(q, data) - ref(p, data)
  }
  compare(label("joint_density_differences"), actual, expected,
          paste("Parameter perturbations in order", paste(names(p), collapse = ","),
                "include truncated/ordered prior support and Gaussian noise."))

  # Change every included outcome one at a time by a known delta. The linear
  # term of the Gaussian log-density change exposes the fitted mean at that date.
  # Including first H and final date also exercises both truncation boundaries.
  actual <- expected <- numeric(N)
  for (s in seq_len(N)) {
    d <- data
    d$Y[s] <- d$Y[s] + 1
    other_fit <- at_point(d)
    actual[s] <- lp(p, other_fit) - lp(p, fit)
    expected[s] <- ref(p, d) - ref(p, data)
  }
  compare(label("likelihood_dates_and_lags"), actual, expected,
          "Datewise changes in compiled log density against forward accumulation of three impulses.")
  jac <- if (K == 1L) log(p$c * p$sigma) else log(p$c1 * p$c2 * (p$b2 - p$b1) * p$sigma)
  compare(label("unconstraining_jacobian"), lp(p, fit, TRUE) - lp(p, fit), jac,
          "Positive widths, positive sigma and ordered second center.")
  empty <- data
  empty$H <- empty$N
  empty_fit <- at_point(empty)
  compare(label("empty_likelihood_rejected"), empty_fit@mode != 0L, TRUE,
          "H=N leaves no observations for the likelihood. mode=0 means sampling was accepted.")
}
for (K in 1:2) group(paste0("stan/K", K), function() stan_check(K))

# The exported wrappers discard the Stan inputs/fits. Trace their returns in
# this R process only, copying these locals after their normal sampler calls.
captured <- new.env(parent = emptyenv())
capture_exit <- quote({
  dest <- get("captured", envir = .GlobalEnv)
  saved <- intersect(c("sdata", "pdata", "ndata", "fit", "pfit", "nfit", "svar",
                       "inits", "trim.df", "sirf_obj", "priors", "irf.priors"), ls())
  dest$last <- mget(saved, envir = environment(), inherits = FALSE)
})
trace("exofair", where = asNamespace("FAIRR"), exit = capture_exit, print = FALSE)
trace("varfair", where = asNamespace("FAIRR"), exit = capture_exit, print = FALSE)

set.seed(4019)
n <- 120L
dates <- seq_len(n)
# Nonzero means deliberately exercise a VAR with a trend but no intercept.
z <- 3 + rnorm(n)
x <- rnorm(n)
x2 <- sin(dates / 7) + rnorm(n, sd = 0.35)
y <- 2 + 0.3 * (z - 3) + 1.5 * x + 0.04 * dates + rnorm(n, sd = 0.65)
pars <- list(cores = 1, chains = 1, iter = 100, sdpar = 1, timeout = 240)

check_summaries <- function(label, out, fit, K) {
  pars <- if (K == 1L) c("a","b","c") else c("a1","b1","c1","a2","b2","c2")
  chain <- as.matrix(fit)
  for (field in c("params", "psi")) {
    names <- if (field == "params") pars else grep("^psi\\[", colnames(chain), value = TRUE)
    draws <- chain[, names, drop = FALSE]
    actual <- unlist(out[[field]][c("mean", "low", "high")], use.names = FALSE)
    truth <- c(colMeans(draws), apply(draws, 2, quantile, .025), apply(draws, 2, quantile, .975))
    compare(paste(label, field, "summaries", sep = "/"), actual, truth,
            "Reported means and 95% pointwise quantiles versus saved draws from the same fit.")
  }
}

for (detrend in 0:2) group(paste0("exo/detrend", detrend), function() {
  Y <- if (detrend == 1L) exp(y / 5) else y
  K <- if (detrend == 1L) 2L else 1L
  prior <- if (K == 1L) c(0.8, 1, 1) else c(0.8, 1, 1, -0.25, 3, 1.1)
  asym <- detrend == 2L
  out <- do.call(FAIRR::exofair, c(list(Y = Y, Z = z - 3, H = 5L, K = K,
                 asym = asym, priorvec = prior, detrend = detrend), pars))
  s <- captured$last
  y_ref <- switch(detrend + 1L, y, diff(log(Y)), lm.fit(cbind(1, dates), y)$residuals)
  z_ref <- if (detrend == 1L) (z - 3)[-1] else z - 3
  label <- paste0("exo/detrend", detrend)
  data <- if (asym) s$pdata else s$sdata
  compare(paste0(label, "/response"), data$Y, y_ref, "Stan payload after target transformation.")
  compare(paste0(label, "/shocks"), data$Z, if (asym) pmax(z_ref, 0) else z_ref,
          "Contemporaneous shock at each retained response date.")
  compare(paste0(label, "/prior_scale"), data$sigma_scale, sd(y_ref), "Empirical prior scale uses the transformed sample.")
  compare(paste0(label, "/centers"), unlist(data[startsWith(names(data), "prior_")]), prior,
          "Positive or symmetric prior centers passed by the user.")
  if (asym) {
    compare(paste0(label, "/negative_shocks"), s$ndata$Z, pmin(z_ref, 0),
            "The negative regressor retains its sign.")
    compare(paste0(label, "/signed_slope_prior"), s$ndata$prior_a, prior[1],
            "Under a symmetric linear response, the slope on a signed negative shock equals the positive slope.")
    compare(paste0(label, "/joint_sign_likelihood"), as.integer(!is.null(s$fit)), 1L,
            "One joint fit should account for simultaneous overlapping lag contributions from both signs.")
    check_summaries(label, out$fair$positive, s$pfit, K)
    check_summaries(paste0(label, "/negative"), out$fair$negative, s$nfit, K)
  } else {
    check_summaries(label, out$fair, s$fit, K)
  }
})

for (controls in c(FALSE, TRUE)) group(paste0("var/controls", controls), function() {
  label <- paste0("var/controls", controls)
  X <- if (controls) cbind(x, x2) else NULL
  H <- 8L
  out <- do.call(FAIRR::varfair, c(list(Y = y, Z = z, X = X, H = H, maxvarlag = 2L,
                 varci = FALSE, asym = FALSE), pars))
  s <- captured$last
  var_inputs <- if (controls) cbind(Z = z, X1 = X[,1], X2 = X[,2], Y = y) else cbind(Z = z, Y = y)
  order <- unname(vars::VARselect(var_inputs, lag.max = 2L, type = "trend")$selection["AIC(n)"])
  v <- vars::VAR(var_inputs, p = order, type = "trend")
  compare(paste0(label, "/lag_choice"), s$svar$p, order, "AIC lag selection with the documented maximum.")
  keep <- seq.int(order + 1L, n)
  y_ref <- if (controls) lm.fit(cbind(1, X), y)$residuals else lm.fit(cbind(1, dates), y)$residuals
  compare(paste0(label, "/response"), s$sdata$Y, y_ref[keep],
          "FAIR response alignment after control/trend residualization and VAR initialization.")
  P <- vars::Psi(v, nstep = 1L)[,,1]
  u <- residuals(v)
  shock <- u[, 1] / P[1,1]
  compare(paste0(label, "/stan_shock_matches_returned"), s$sdata$Z, out$var$shocks$all,
          "Reported orthogonal shocks and shocks supplied to Stan.")
  compare(paste0(label, "/shock_units"), out$var$shocks$all, shock,
          "Structural shocks in the same Cholesky units as the reported orthogonalized VAR IRF.")
  irf <- vars::irf(v, impulse = "Z", response = "Y", n.ahead = H, boot = FALSE)$irf$Z[,"Y"]
  compare(paste0(label, "/var_irf"), out$var$irf$mean, irf, "Ordered bivariate or controlled VAR response.")
  compare(paste0(label, "/peak_date"), s$priors$b, which.max(abs(irf)) - 1L,
          "Horizon zero is the first element of the VAR IRF. The prior center is in horizon units.")
  # These fields are part of the estimated IRF object even when bootstrapping is disabled.
  compare(paste0(label, "/ci_names"), names(out$var$irf), c("mean", "low", "high"),
          "Interval endpoints should be retrievable by name.")
  if (controls) {
    h <- 0:14
    two_peaks <- basis(h, 0.9, 3, 1) + basis(h, -1.2, 10, 1.2)
    priors <- s$irf.priors(two_peaks, 2L, 0.4)
    compare("var/K2/peak_dates", c(priors$b1, priors$b2), c(3, 10),
            "Internal prior builder captured from a real varfair call. Synthetic positive and negative peaks at 3 and 10.")
    for (horizon in 1:2) {
      short <- suppressWarnings(s$irf.priors(exp(-(0:horizon)^2), 1L, .5))
      compare(paste0("var/H", horizon, "/finite_priors"), all(is.finite(unlist(short))), TRUE,
              paste("Default span, smoothed amplitude", short$a, "at the requested horizon."))
    }
  }
  check_summaries(label, out$fair, s$fit, 1L)
})
group("var/bootstrap", function() {
  # No variable called "order" may leak into the global environment: vars
  # uses update() to refit the stored VAR call during bootstrap resampling.
  out <- tryCatch(do.call(FAIRR::varfair, c(list(Y = y, Z = z, H = 8L, maxvarlag = 2L,
                          varci = TRUE, varboot = 60L), pars)), error = identity)
  if (inherits(out, "error")) {
    record("var/bootstrap/bounds_available", "discrepancy", conditionMessage(out), "two bounds",
           NA_real_, "In clean R the bootstrap update reevaluates p=order outside the wrapper.")
  } else {
    compare("var/bootstrap/bounds_available", names(out$var$irf), c("mean", "low", "high"),
            "Bootstrapped intervals should be addressable by name.")
    compare("var/bootstrap/values", unlist(out$var$irf[2:3], use.names = FALSE),
            c(captured$last$sirf_obj$Lower$Z[, "Y"], captured$last$sirf_obj$Upper$Z[, "Y"]),
            "Numerical bootstrap bounds versus vars.")
  }
})
untrace("exofair", where = asNamespace("FAIRR"))
untrace("varfair", where = asNamespace("FAIRR"))
final <- do.call(rbind, results)
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
write.csv(final, output, row.names = FALSE)
print(table(final$status))
if (any(final$status == "execution_error")) quit(status = 1L)
