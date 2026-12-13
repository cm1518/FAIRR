# How powerful are panel-wide tests when the common responses differ by sign?
# Reuse the five-shock data, seeds, masks and block draws of coverage.R and power.R.
source("code/power.R")
wide_conditions <- c(power_conditions, list(state = numeric(4L)))

wide_weights <- function() {
  G <- fair_basis()
  P <- G %*% solve(crossprod(G), t(G))
  cbind(sum = colSums(P[1:4, , drop = FALSE]), level = P[4, ])
}

wide_estimate <- function(d, w, alpha) {
  n <- nrow(d$y)
  pc <- factor_space(d$y, d$pool, 5L, w)
  f <- pc$f
  r <- ncol(f)
  rows <- 5L:(n - 8L)
  after <- do.call(cbind, lapply(1:2, function(k)
    Reduce("+", lapply(0:8, function(h) f[rows + h, ] * alpha[h + 1, k]))))
  coeff <- matrix(NA_real_, 8L, 2L * r)
  for (j in 1:4) {
    z <- d$z[, j]
    present <- which(is.finite(z))
    id <- intersect(rows, present)
    x <- z[id] / weights_sd(z[present], w[present])
    X <- cbind(1, x, abs(x) / 2)
    dep <- after[id - 4L, ]
    full <- lm.wfit(cbind(X, f[id - 1L, ]), dep, w[id])
    stopifnot(full$rank == 8L)
    coeff[j, ] <- lm.wfit(X, dep, w[id])$coefficients[3, ]
    coeff[j + 4L, ] <- full$coefficients[3, ]
  }
  # Response at h=3 for levels, cumulative through h=3 for differences.
  result <- crossprod(pc$l, t(coeff[, seq_len(r)]))
  lvl <- which(d$codes %in% c(1L, 4L))
  result[lvl, ] <- crossprod(pc$l[, lvl], t(coeff[, r + seq_len(r)]))
  array(result, c(length(d$codes), 4L, 2L),
        dimnames = list(series = names(d$codes), target = colnames(d$z),
                        method = c("plain", "lagged_pc")))
}

# Vectorized version of panel_test for a single family of all 836 gaps.
wide_test <- function(point, boot) {
  B <- dim(boot)[3]
  b <- matrix(boot, length(point), B)
  v <- (rowSums(b^2) - B * rowMeans(b)^2) / (B - 1L)
  stopifnot(all(is.finite(v)), min(v) > 0)
  standardized <- c(point) / sqrt(v)
  null <- (b - c(point)) / sqrt(v)
  rms <- sqrt(mean(standardized^2))
  largest <- max(abs(standardized))
  critical <- function(x) unname(quantile(x, .95))
  c(rms = rms, maximum = largest, rms95 = critical(sqrt(colMeans(null^2))),
    maximum95 = critical(apply(abs(null), 2L, max)))
}

wide_replication <- function(i, scenario, p, B = 399L) {
  k <- if (scenario == "state") .5 else 0
  d <- coverage_panel(3417900L + i, k, p, activity_gaps = wide_conditions[[scenario]])
  n <- nrow(d$y)
  wt <- wide_weights()
  fit <- function(w) wide_estimate(d, w, wt)
  point <- fit(rep(1, n))
  set.seed(9471200L + i)
  raw <- array(NA_real_, c(dim(point), B))
  for (b in seq_len(B)) raw[, , , b] <- fit(calendar_weights(n))
  do.call(rbind, lapply(1:2, function(m) {
    out <- wide_test(point[, , m], raw[, , m, ])
    data.frame(i, scenario, B, method = dimnames(point)$method[m],
               mean_gdp = mean(point["GDPC1", , m]),
               oil_gdp = point["GDPC1", 4L, m],
               t(out), row.names = NULL)
  }))
}

if (sys.nframe() == 0L) {
  p <- load_panel()
  args <- commandArgs(trailingOnly = TRUE)
  workers <- if (length(args)) as.integer(args[1]) else 2L
  stopifnot(workers >= 1, workers <= 8)
  if (.Platform$OS.type == "windows") workers <- 1L
  plan <- expand.grid(batch = 1:50, scenario = names(wide_conditions), stringsAsFactors = FALSE)
  batch <- function(k) {
    j <- plan$batch[k]
    which <- plan$scenario[k]
    path <- sprintf("cache/wide_%s_%03d.rds", which, j)
    if (file.exists(path) && identical(Sys.getenv("RESUME"), "yes")) return(readRDS(path))
    d <- do.call(rbind, lapply((10L * j - 9L):(10L * j), wide_replication,
                               scenario = which, p = p))
    saveRDS(d, path)
    if (j %% 10L == 0L) cat(which, "matched panels", j * 10L, format(Sys.time(), tz = "UTC"), "\n")
    d
  }
  runs <- parallel::mclapply(seq_len(nrow(plan)), batch, mc.cores = workers, mc.set.seed = FALSE)
  stopifnot(all(vapply(runs, is.data.frame, logical(1L))))
  raw <- do.call(rbind, runs)
  stopifnot(nrow(raw) == 5000L, !anyDuplicated(raw[c("i", "scenario", "method")]))
  check <- read.csv("results/power_runs.csv")
  compare <- subset(raw, scenario != "state" & method == "lagged_pc")
  stopifnot(identical(compare$i, check$i), identical(compare$scenario, check$scenario),
            max(abs(compare$mean_gdp - check$gdp_mean)) < 1e-10,
            max(abs(compare$oil_gdp - check$gdp_fourth)) < 1e-10)
  check <- subset(read.csv("results/coverage_runs.csv"), kappa == .5)
  compare <- subset(raw, scenario == "state")
  stopifnot(identical(compare$i, check$i), identical(compare$method, check$method),
            max(abs(compare$mean_gdp - check$pooled_gdp)) < 1e-10)
  result <- aggregate(cbind(rms > rms95, maximum > maximum95) ~ scenario + method,
                      raw, mean)
  names(result)[3:4] <- c("reject_rms", "reject_maximum")
  result$n <- 500L
  result$B <- 399L
  print(result, digits = 3)
  write.csv(raw, "results/wide_runs.csv", row.names = FALSE)
  write.csv(result, "results/wide_mc.csv", row.names = FALSE)
}
