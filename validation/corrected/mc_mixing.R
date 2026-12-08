# Rscript --vanilla validation/corrected/mc_mixing.R [primary directory] [output CSV]
# Replication 1 is a reference. Replications 6, 8 and 23 were selected after
# seeing weak estimates of the negative response at h=6 and mixing warnings.
# This sensitivity compares fits of the same posterior, not population coverage.
source("validation/corrected/mc_joint.R")
args <- commandArgs(trailingOnly = TRUE)
primary <- if (length(args)) args[1L] else "validation/corrected/results/final_mc"
out <- if (length(args) > 1L) args[2L] else "validation/corrected/results/mc_mixing.csv"
stopifnot(file.exists(file.path(primary, "source.csv")))
check_build(FALSE, primary, "validation/corrected/mc_joint.R")
model <- getFromNamespace("stanmodels", "FAIRR")$FAIRjoint
prepare <- getFromNamespace("fair_data", "FAIRR")
design <- "asymmetric_split"
targets <- data.frame(side = c("positive", "negative"), target = c("h3", "h6"))

read_primary <- function(id) {
  path <- file.path(primary, "checkpoints", sprintf("%s-%03d.rds", design, id))
  if (file.exists(path)) return(readRDS(path))
  files <- c(status = "status.csv", detail = "estimates.csv", diagnostics = "diagnostics.csv")
  lapply(files, function(f) {
    x <- read.csv(file.path(primary, f))
    x[x$design == design & x$replication == id, , drop = FALSE]
  })
}

# Disperse both peak locations over the observed horizon without using their
# true values or the primary fit. Start amplitudes at the least-squares values
# conditional on each proposed pair of centers and widths.
starts <- function(d) {
  centers <- rbind(c(1, 10), c(4, 7), c(8, 3), c(11, 1))
  widths <- rbind(c(1, 1), c(2, 3), c(3, 2), c(4, 4))
  lapply(seq_len(4L), function(i) {
    loc <- centers[i, ]
    width <- widths[i, ]
    x <- vapply(1:2, function(s) {
      as.numeric(d$Z_lags[s,,] %*% exp(-0.5 * ((0:d$H - loc[s]) / width[s])^2))
    }, numeric(d$N))
    ols <- lm.fit(x, as.numeric(d$Y))
    list(a = matrix(ols$coefficients, 2, 1), b = matrix(loc, 2, 1),
         c = matrix(width, 2, 1), sigma = sqrt(mean(ols$residuals^2)))
  })
}

make_rows <- function(detail, diag, sample, id, seed, run, settings) {
  key <- merge(targets, detail, by = c("side", "target"), sort = FALSE)
  stopifnot(nrow(key) == 2L, nrow(diag) == 1L)
  cbind(data.frame(design, replication = id,
                   selection = if (id == 1L) "ordinary reference" else "weak h6 and flagged mixing",
                   data_seed = sample$seed, fit_R_seed = seed, run),
        settings, key[c("side","target","truth","estimate","lower","upper")],
        diag[c("chains","draws","divergences","depth_hits","max_rhat","min_bulk_ess",
               "min_tail_ess","curve_rhat","curve_bulk","curve_tail")])
}

test_one <- function(id) {
  old <- read_primary(id)
  sample <- make_sample(design, id)
  stat <- subset(old$status, method == "exofair")
  stopifnot(nrow(stat) == 1L, stat$data_seed == sample$seed, !nzchar(stat$error))
  original <- make_rows(subset(old$detail, method == "exofair"),
                        subset(old$diagnostics, method == "exofair"),
                        sample, id, stat$seed, "primary",
                        data.frame(iter = 2000L, warmup = 1000L, adapt_delta = .95))
  sdata <- prepare(sample$Y, sample$Z, h, 1L, TRUE, NULL, c(1,1,1), 20, sd(sample$Y))
  set.seed(stat$seed) # same R seed convention as the primary exofair wrapper
  fit <- rstan::sampling(model, data = sdata, init = starts(sdata), chains = 4,
                         cores = 1, iter = 8000L, warmup = 4000L, refresh = 0,
                         control = list(adapt_delta = .99, max_treedepth = 12L))
  stopifnot(fit@mode == 0L, length(fit@sim$samples) == 4L)
  psi <- rstan::extract(fit, pars = "psi")$psi
  detail <- rbind(cbind(side = "positive", summarize_draws("h3", sample$positive[4L], psi[,1,4L])),
                  cbind(side = "negative", summarize_draws("h6", -sample$negative[7L], -psi[,2,7L])))
  diagnostic <- joint_diagnostics(fit, "exofair", sample)
  longer <- make_rows(detail, diagnostic, sample, id, stat$seed, "dispersed",
                      data.frame(iter = 8000L, warmup = 4000L, adapt_delta = .99))
  message("Completed diagnostic replication ", id)
  rbind(original, longer)
}

estimates <- parallel::mclapply(c(1L, 6L, 8L, 23L), test_one, mc.cores = 2L,
                               mc.preschedule = FALSE, mc.set.seed = FALSE)
stopifnot(all(vapply(estimates, is.data.frame, logical(1))))
write.csv(do.call(rbind, estimates), out, row.names = FALSE)
