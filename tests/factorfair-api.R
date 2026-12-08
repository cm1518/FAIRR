# Exercise the public measurement order, same-draw IRF transformation and dated paths.
library(FAIRR)
set.seed(901)
n <- 34L
Y <- matrix(rnorm(n * 3L), n, dimnames = list(paste0("date", seq_len(n)), c("A", "B", "C")))
Z <- rnorm(n)
H <- 3L
fit <- function(panel, anchors, cores = 1L, asym = TRUE) {
  # Very short chains test the transformations. posterior can cap short-chain ESS.
  withCallingHandlers(factorfair(panel, Z, 2L, anchors, H, asym = asym, chains = 2L,
    iter = 140L, warmup = 60L, thin = 2L, seed = 501L, cores = cores, keep_draws = TRUE),
    warning = function(w) if (grepl("The ESS has been capped", conditionMessage(w), fixed = TRUE)) {
      invokeRestart("muffleWarning")
    })
}
x <- fit(Y[, c("C", "B", "A")], c("A", "B"))
original <- fit(Y, 1:2)
near <- function(x, y) stopifnot(isTRUE(all.equal(unname(x), unname(y), tolerance = 1e-10)))
stopifnot(identical(dimnames(x$irf$unit_response$mean)$series, c("C", "B", "A")),
          identical(x$data$likelihood_rows, (H + 1L):n),
          identical(rownames(x$innovations$mean), rownames(Y)),
          identical(rownames(x$factors$mean), rownames(Y)[(H + 1L):n]))
near(x$loadings$mean[c("A", "B"), ], diag(2))
near(x$irf$unit_response$mean[colnames(Y), , , ], original$irf$unit_response$mean)
near(x$irf$unit_response$mean["A", "latent2", , "0"], c(0, 0))
stopifnot(all(x$irf$unit_response$low <= x$irf$unit_response$high))

# Rebuild a nonanchor's response to the second latent innovation at h=2,
# explicitly pairing each sampled loading with its corresponding kernel.
slopes <- lapply(x$draws, function(d) {
  sapply(1:2, function(s) {
    weights <- d$a[, 3L, s, ] * exp(-0.5 * ((2 - d$b[, 3L, s, ]) / d$c[, 3L, s, ])^2)
    colSums(d$loadings["C", , ] * weights)
  })
})
slopes <- do.call(rbind, slopes)
unit <- x$irf$unit_response
near(unit$mean["C", "latent2", "negative", "2"], mean(-slopes[, 2]))
near(unit$low["C", "latent2", "negative", "2"], quantile(-slopes[, 2], .025))
near(x$irf$asymmetry$high90["C", "latent2", "2"], quantile(slopes[, 1] - slopes[, 2], .95))
u <- unlist(lapply(x$draws, function(d) d$u["date12", "latent1", ]))
near(x$innovations$prob_positive["date12", "latent1"], mean(u > 0))

sym <- fit(Y, 1:2, asym = FALSE)
stopifnot(all(sym$irf$asymmetry$low90 == 0), all(sym$irf$asymmetry$high90 == 0))
bad <- function(expr) inherits(tryCatch(expr, error = identity), "error")
stopifnot(bad(factorfair(Y, Z, 2, c("A", "A"), H)),
          bad(factorfair(Y, Z, 2, c("A", "D"), H)),
          bad(factorfair(Y, Z[-1], 2, 1:2, H)), bad(factorfair(Y, Z, 2, 1:2, n)))
