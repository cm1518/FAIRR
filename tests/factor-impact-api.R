# Named specifications and reported impact draws through the public estimator.
library(FAIRR)
prepare <- getFromNamespace("fair_impact_prepare", "FAIRR")
fails <- function(x) inherits(tryCatch(x, error = identity), "error")
near <- function(x, y) {
  stopifnot(length(x) == length(y), all(is.finite(x)),
            max(abs(as.numeric(x) - as.numeric(y))) < 1e-10)
}

positive <- "factor1:target:positive"
negative <- "factor1:target:negative"
pair <- c(positive, negative)
V <- matrix(c(.5, .2, .2, .8), 2L, dimnames = list(pair, pair))
belief <- fair_impact(mean = c("factor1:target:negative" = -.4),
                      sign = c("factor1:target:positive" = -1),
                      covariance = V[rev(pair), pair])
spec <- prepare(belief, 1L, TRUE)
near(spec$mean, c(0, 0, -.4, 0))
expected <- diag(4)
expected[c(1, 3), c(1, 3)] <- solve(V)
near(spec$precision, expected)
near(spec$sign, c(-1, 1, 0, 1))
near(prepare(fair_impact(mean = 2, covariance = 4), 1L, TRUE)$precision, diag(.25, 4))
inits <- c("factor1:latent1:negative" = 1.1, "factor1:target:negative" = -.3,
           "factor1:latent1:positive" = .8, "factor1:target:positive" = .2)
near(prepare(fair_impact(initial = inits), 1L, TRUE)$initial, c(.2, .8, -.3, 1.1))

stopifnot(
  fails(fair_impact("legacy", mean = 0)),
  fails(prepare(fair_impact(fixed = c("factor1:latent2:positive" = 1)), 2, TRUE)),
  fails(prepare(fair_impact(sign = c("factor1:latent1:negative" = -1)), 1, TRUE)),
  fails(prepare(fair_impact(fixed = c("factor1:latent1:negative" = 0)), 1, TRUE)),
  fails(prepare(fair_impact(sign = c("factor1:target:positive" = .5)), 1, TRUE)),
  fails(prepare(fair_impact(sign = c("factor1:target:shared" = 1)), 1, TRUE)),
  fails(prepare(fair_impact(fixed = c("factor1:target:positive" = 0),
                            sign = c("factor1:target:positive" = -1)), 1, TRUE)),
  fails(prepare(fair_impact(fixed = c("factor1:target:positive" = 0),
                            mean = c("factor1:target:positive" = 1)), 1, TRUE)),
  fails(prepare(fair_impact(mean = setNames(c(0, 1), rep(positive, 2))), 1, TRUE)),
  fails(prepare(fair_impact(covariance = unname(V)), 1, TRUE)),
  fails(prepare(fair_impact(covariance = V - diag(1, 2)), 1, TRUE)),
  fails(prepare(fair_impact(covariance = V * upper.tri(V, diag = TRUE)), 1, TRUE)),
  fails(prepare(fair_impact(fixed = c("factor1:target:positive" = 0), covariance = V), 1, TRUE)),
  fails(prepare(fair_impact(initial = inits[-1]), 1, TRUE)),
  fails(prepare(fair_impact(fixed = c("factor1:target:positive" = 0), initial = inits), 1, TRUE)),
  fails(prepare(fair_impact(sign = c("factor1:target:positive" = -1), initial = inits), 1, TRUE))
)

set.seed(8193)
Y <- matrix(rnorm(72), 24L, dimnames = list(NULL, c("price", "employment", "output")))
z <- rnorm(nrow(Y))
run <- function(Z, impact, r = 2L, asym = TRUE, keep = TRUE) {
  factorfair(Y, Z, r, c("output", "price")[seq_len(r)], H = 2L,
             chains = 1L, iter = 30L, warmup = 10L, thin = 2L, seed = 198,
             asym = asym, keep_draws = keep, impact = impact)
}
observed <- run(z, belief, r = 1L)
raw <- observed$draws[[1]]
stopifnot(identical(observed$data$impact_mode, "recursive"),
          identical(dim(raw$impact), c(1L, 1L, 2L, 10L)),
          identical(dim(raw$target_impact), c(1L, 2L, 10L)),
          identical(dimnames(raw$full_impact)$shock, c("observed", "latent1")),
          all(raw$target_impact[1, "positive", ] < 0),
          all(raw$impact > 0))
near(raw$target_impact, raw$full_impact[, "observed", , ])
near(raw$target_impact, raw$measured_impact["output", "observed", , ])
near(observed$irf$unit_response$mean[, , "negative", "0"],
     -observed$impact$measured$mean[, , "negative"])
stopifnot(any(abs(as.numeric(raw$target_impact) - raw$a[, 1, , ] *
                  exp(-.5 * (raw$b[, 1, , ] / raw$c[, 1, , ])^2)) > 1e-6))

# Nontriangular fixed backgrounds and two fixed target columns. Factor one
# is output and factor two is price, including after output row restoration.
keys <- expand.grid(factor = c("factor1", "factor2"),
                    shock = c("target", "latent1", "latent2"),
                    branch = c("positive", "negative"), stringsAsFactors = FALSE)
values <- setNames(c(0, .5, .9, -.2, .3, 1.2,
                     0, .5, .7, -.1, .2, 1.1),
                   do.call(paste, c(keys, sep = ":")))
fixed <- fair_impact("dense", fixed = rev(values))
stopifnot(identical(dim(prepare(fixed, 2, TRUE)$precision), c(0L, 0L)))
proxy <- fair_proxy(z + rnorm(length(z)), reliability = .6)
fit <- run(proxy, fixed)
raw <- fit$draws[[1]]
stopifnot(identical(dimnames(raw$full_impact)$shock, c("target", "latent1", "latent2")),
          identical(dimnames(raw$measured_impact)$series, colnames(Y)),
          identical(fit$data$anchors, c("output", "price")),
          identical(fit$impact$specification, fixed),
          !any(fit$diagnostics$summary$group == "impact"),
          !("psi[output,latent2,positive,0]" %in% fit$diagnostics$summary$term),
          "psi[employment,latent2,positive,0]" %in% fit$diagnostics$summary$term,
          all(is.na(fit$proxy$contrast_diagnostics$rhat[fit$proxy$contrast_diagnostics$horizon == 0L])))
for (i in seq_len(dim(raw$full_impact)[4])) {
  near(raw$full_impact[, , , i], values)
  near(raw$measured_impact[, , , i],
       raw$loadings[, , i] %*% matrix(values, nrow = 2L))
}
near(fit$impact$factor$low, values)
near(fit$impact$factor$high, values)
near(fit$impact$measured$mean, fit$irf$signed_slope$mean[, , , "0"])

sym <- run(z, fair_impact("dense", fixed = c("factor1:latent1:shared" = -1)),
           r = 1L, asym = FALSE, keep = FALSE)
stopifnot(is.null(sym$draws), identical(dimnames(sym$impact$factor$mean)$sign, "shared"),
          sym$impact$factor$mean[1L, "latent1", "shared"] == -1,
          all(sym$diagnostics$orientation$negative_fraction == 1),
          all(sym$diagnostics$orientation$switches == 0),
          all(sym$irf$asymmetry$mean == 0))
near(sym$irf$signed_slope$mean[, , "negative", "0"], sym$impact$measured$mean)

old <- run(z, "legacy", r = 1L)
raw <- old$draws[[1]]
stopifnot(is.null(old$parameters$target_impact), is.null(raw$target_impact),
          is.null(old$diagnostics$impact))
near(raw$full_impact[, 1, , ], raw$a[, 1, , ] * exp(-.5 * (raw$b[, 1, , ] / raw$c[, 1, , ])^2))
