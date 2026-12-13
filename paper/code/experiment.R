# Matched experiment for the limited-information estimators. Innovations have
# unit unconditional variance. No third structural shock is introduced.
load_design <- function() {
  here <- getwd()
  on.exit(setwd(here))
  setwd("..")
  source("validation/square_crc/design.R", local = TRUE)
  list(loadings = large_loadings(245L), square = square_data)
}

make_sample <- function(u, v, noise, L, kappa, delta) {
  T <- nrow(noise)
  H <- 8L
  id <- H + 1L + seq_len(T)
  x <- u * exp(-kappa * c(0, head(v, -1L)) - kappa^2)
  a <- c(.60, .10 * exp(-((1:H - 1) / 2)^2))
  b <- c(.40, .15 * exp(-((1:H - 2) / 2)^2))
  f <- cbind(delta * abs(x[id]) / 2, v[id])
  for (h in 0:H)
    f[, 1] <- f[, 1] + a[h + 1L] * x[id - h] + b[h + 1L] * v[id - h]
  y <- tcrossprod(f, L) + noise
  m <- sqrt(2 / pi) * exp(-kappa^2 / 2)
  pseudo <- delta - 2 * kappa * m * sum(b[2:5]) / (1 - m^2)
  list(y = y, z = x[id], state = v[id], pseudo = pseudo, truth = delta)
}

one_sample <- function(d, pool, basis) {
  # Use population units of the simulated shocks. Uncertainty about their
  # sample standard deviation is immaterial for this numerical experiment.
  T <- nrow(d$y)
  w <- rep(1, T)
  space <- factor_space(d$y, pool, 2L)
  z <- d$z
  id <- 2:(T - 8L)
  x <- cbind(1, z[id], abs(z[id]) / 2)
  lagged <- cbind(x, space$f[id - 1L, ])
  oracle <- cbind(x, d$state[id - 1L])
  L <- space$l[, 1, drop = FALSE]
  smooth <- response_column(cbind(space$f, d$y[, 1]), z, basis, sample_sd = 1)
  gap <- colSums((smooth$plus - smooth$minus)[1:4, ])
  plain <- response_column(d$y[, 1, drop = FALSE], z, diag(9), sample_sd = 1)
  c(truth = d$truth, population_lp = d$pseudo,
    direct_free = sum(plain$plus[1:4] - plain$minus[1:4]), direct_fair = gap[3],
    factor_fair = sum(gap[1:2] * L),
    projection = unname(project_paths(space$f, L, id, x, basis, w)),
    control_pc = unname(project_paths(space$f, L, id, lagged, basis, w)),
    control_innovation = unname(project_paths(space$f, L, id, oracle, basis, w)))
}

experiment <- function(B) {
  set.seed(307331L)
  L <- load_design()$loadings
  pool <- rownames(L)[round(seq(3, nrow(L), length.out = 101L))]
  settings <- expand.grid(kappa = c(0, .5), delta = c(0, .35))
  s <- .55 + .9 * (seq_len(nrow(L)) %% 17) / 16
  s[1:3] <- c(.55, .55, .65)
  basis <- fair_basis()
  T <- 271L
  values <- vector("list", B)
  for (i in seq_len(B)) {
    u <- rnorm(T + 9L)
    v <- rnorm(T + 9L)
    noise <- sweep(matrix(rnorm(T * nrow(L)), T), 2, s, "*")
    z <- t(vapply(seq_len(nrow(settings)), function(j) {
      d <- make_sample(u, v, noise, L, settings$kappa[j], settings$delta[j])
      one_sample(d, pool, basis)
    }, numeric(8)))
    values[[i]] <- data.frame(replication = i, settings, z)
    if (i %% 500L == 0L) cat("Matched panels", i, "\n")
  }
  out <- do.call(rbind, values)
  summaries <- do.call(rbind, lapply(split(out, list(out$kappa, out$delta)), function(d) {
    methods <- names(d)[6:11]
    a <- as.matrix(d[, methods])
    data.frame(kappa = d$kappa[1L], truth = d$delta[1L], population_lp = d$population_lp[1L],
               method = methods, B, mean = colMeans(a), mcse = apply(a, 2, sd) / sqrt(B),
               bias = colMeans(a - d$delta), rmse = sqrt(colMeans((a - d$delta)^2)),
               negative = colMeans(a < 0), row.names = NULL)
  }))
  rownames(summaries) <- NULL
  stopifnot(identical(names(out)[6:11], c("direct_free", "direct_fair", "factor_fair",
              "projection", "control_pc", "control_innovation")))
  list(summary = summaries, raw = out)
}
if (sys.nframe() == 0L) {
  source("code/panel.R")
  source("code/projection.R")
  source("code/timing.R")
  z <- experiment(2000L)
  write.csv(z$summary, "results/volatility_mc.csv", row.names = FALSE)
  saveRDS(z$raw, "cache/volatility_mc.rds")
  print(z$summary, digits = 3)
}
