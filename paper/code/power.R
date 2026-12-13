# Rejection probabilities at economically relevant alternatives. Matched
# latent shocks, errors, availability masks and resampling weights. No
# condition-dependent volatility in this experiment.
source("code/panel.R")
source("code/projection.R")
source("code/coverage.R")

power_conditions <- list(null = numeric(4L), widespread = rep(-.35, 4L),
                         one = c(0, 0, 0, -.35), large = c(0, 0, 0, -.60))
power_replication <- function(i, scenario, p, B = 399L) {
  target <- power_conditions[[scenario]]
  G <- fair_basis()
  phi <- colSums((G %*% solve(crossprod(G), t(G)))[1:4, , drop = FALSE])
  d <- coverage_panel(3417900L + i, 0, p, activity_gaps = target)
  n <- nrow(d$y)
  fit <- function(w) coverage_estimate(d, w, phi)[, , 2L]
  est <- fit(rep(1, n))
  set.seed(9471200L + i)
  boot <- array(NA_real_, c(2L, 4L, B))
  for (b in seq_len(B)) boot[, , b] <- fit(calendar_weights(n))
  se <- apply(boot, c(1, 2), sd)
  mx <- apply(abs(sweep(sweep(boot, 1:2, est), 1:2, se, "/")), 3, max)
  cut <- quantile(mx, .95, names = FALSE)
  reject <- abs(est) / se > cut
  ci <- quantile(colMeans(boot[1, , ]), c(.025, .975), names = FALSE)
  data.frame(i, scenario, B, truth_mean = mean(target), truth_fourth = target[4],
             gdp_mean = mean(est[1, ]), gdp_fourth = est[1, 4],
             reject_mean = prod(ci) > 0, reject_any = any(reject),
             reject_fourth = reject[1, 4])
}
if (sys.nframe() == 0L) {
  p <- load_panel()
  args <- commandArgs(trailingOnly = TRUE)
  workers <- if (length(args)) as.integer(args[1]) else 2L
  stopifnot(workers >= 1, workers <= 8)
  if (.Platform$OS.type == "windows") workers <- 1L
  plan <- expand.grid(batch = 1:50, scenario = names(power_conditions), stringsAsFactors = FALSE)
  batch <- function(k) {
    j <- plan$batch[k]
    which <- plan$scenario[k]
    path <- sprintf("cache/power_%s_%03d.rds", which, j)
    if (file.exists(path) && identical(Sys.getenv("RESUME"), "yes")) return(readRDS(path))
    d <- do.call(rbind, lapply((10L * j - 9L):(10L * j), power_replication,
                               scenario = which, p = p))
    saveRDS(d, path)
    if (j %% 10L == 0L) cat(which, "matched panels", j * 10L, format(Sys.time(), tz = "UTC"), "\n")
    d
  }
  runs <- parallel::mclapply(seq_len(nrow(plan)), batch, mc.cores = workers, mc.set.seed = FALSE)
  stopifnot(all(vapply(runs, is.data.frame, logical(1L))))
  raw <- do.call(rbind, runs)
  stopifnot(nrow(raw) == 2000L, !anyDuplicated(raw[c("i", "scenario")]))
  check <- subset(read.csv("results/coverage_runs.csv"), kappa == 0 & method == "lagged_pc")
  null <- subset(raw, scenario == "null")
  stopifnot(identical(null$i, check$i),
            identical(null$reject_mean, !check$cover_gdp),
            identical(null$reject_any, !check$covered_all),
            max(abs(null$gdp_mean - check$pooled_gdp)) < 1e-10)
  output <- do.call(rbind, lapply(names(power_conditions), function(s) {
    z <- raw[raw$scenario == s, ]
    data.frame(scenario = s, n = nrow(z), B = z$B[1], truth_mean = z$truth_mean[1],
               truth_fourth = z$truth_fourth[1],
               mean = mean(z$gdp_mean), fourth = mean(z$gdp_fourth),
               reject_mean = mean(z$reject_mean), reject_any = mean(z$reject_any),
               reject_fourth = mean(z$reject_fourth))
  }))
  print(output, digits = 3)
  write.csv(output, "results/power_mc.csv", row.names = FALSE)
  write.csv(raw, "results/power_runs.csv", row.names = FALSE)
}
