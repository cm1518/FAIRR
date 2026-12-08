# From the slides folder: Rscript --vanilla example.R
# The first replication of the one-component asymmetric design has 200 dates.
d <- readRDS("data/worked_example.rds")
set.seed(d$seed + 1L)
observed <- FAIRR::exofair(d$Y, d$Z, H = 12, K = 1, asym = TRUE)
set.seed(d$seed + 2L)
recursive <- FAIRR::varfair(d$Y, d$Z, H = 12, K = 1, asym = TRUE)

fits <- list(observed = observed, recursive = recursive)
for (name in names(fits)) {
  cat("\n", name, "\n", sep = "")
  fit <- fits[[name]]
  # R positions 4 and 7 correspond to horizons 3 and 6.
  print(c(positive_h3 = fit$fair$positive$unit_response$mean[4],
          negative_h6 = fit$fair$negative$unit_response$mean[7]))
  print(fit$fair$asymmetry$peak)
}
