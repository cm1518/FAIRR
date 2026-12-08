# Exploratory K=1 sensitivity after inspecting preliminary default-prior coverage.
# Rscript --vanilla validation/corrected/mc_prior.R [final_mc_dir] [output_dir] [workers]
source("validation/corrected/mc_joint.R")
args <- commandArgs(trailingOnly = TRUE)
primary <- if (length(args)) args[1L] else result_dir
out_dir <- if (length(args) >= 2L) args[2L] else dirname(primary)
workers <- if (length(args) >= 3L) as.integer(args[3L]) else 2L
stopifnot(workers >= 1L, file.exists(file.path(primary, "source.csv")))
check_build(FALSE, primary, "validation/corrected/mc_joint.R")
config <- read.csv(file.path(primary, "configuration.csv"))
attempts <- subset(read.csv(file.path(primary, "status.csv")), design == "asymmetric_split" & method == "exofair")
stopifnot(nrow(attempts) == 64L, all(is.na(attempts$error) | !nzchar(attempts$error)),
          config$chains == 4L, config$iterations == 2000L, config$h == 12L)

refit <- function(i) {
  job <- attempts[i, ]
  data <- make_sample(job$design, job$replication)
  stopifnot(data$seed == job$data_seed, job$seed == data$seed + 1L)
  set.seed(job$seed)
  messages <- character()
  fit <- tryCatch(withCallingHandlers(
    suppressMessages(FAIRR::exofair(data$Y, data$Z, H = h, K = 1L, asym = TRUE,
                                    sdpar = h / 3, chains = 4L, cores = 1L, iter = 2000L,
                                    adapt_delta = .95, max_treedepth = 12L, timeout = 180)),
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = identity)
  status <- data.frame(replication = job$replication, data_seed = data$seed, fit_seed = job$seed,
    sdpar = h / 3, error = if (inherits(fit, "error")) conditionMessage(fit) else "",
    warnings = paste(unique(messages), collapse = " | "))
  if (inherits(fit, "error")) return(list(status = status))
  detail <- do.call(rbind, lapply(c("positive", "negative"), function(side) {
    resp <- fit$fair[[side]]$unit_response
    truth <- if (side == "positive") data$positive else -data$negative
    data.frame(replication = job$replication, side, horizon = 0:h, truth,
               estimate = resp$mean, lower = resp$low, upper = resp$high)
  }))
  message("Completed prior sensitivity ", job$replication)
  list(status = status, detail = detail)
}

results <- parallel::mclapply(seq_len(nrow(attempts)), refit, mc.cores = workers,
                             mc.set.seed = FALSE, mc.preschedule = FALSE)
stopifnot(all(vapply(results, function(x) is.list(x) && is.data.frame(x$status), logical(1))))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
save_csv <- function(x, name) write.csv(x, file.path(out_dir, paste0("mc_prior_", name, ".csv")), row.names = FALSE)
status <- do.call(rbind, lapply(results, "[[", "status"))
new <- do.call(rbind, lapply(results, "[[", "detail"))
save_csv(status, "status")
stopifnot(nrow(new) > 0L)
save_csv(new, "estimates")
old <- subset(read.csv(file.path(primary, "estimates.csv")),
  design == "asymmetric_split" & method == "exofair" & side %in% c("positive", "negative") &
    grepl("^h[0-9]+$", target))
old$horizon <- as.integer(sub("h", "", old$target))
pair <- merge(old[names(new)], new, by = c("replication","side","horizon","truth"), suffixes = c("_20","_4"))
stopifnot(nrow(pair) == nrow(new))
se <- function(x) sd(x) / sqrt(length(x))
summary <- lapply(split(pair, pair$side), function(z) {
  side <- z$side[1L]
  peak <- if (side == "positive") 3L else 6L
  p <- z[z$horizon == peak, ]
  covered <- function(lo, hi) tapply(z$truth >= lo & z$truth <= hi, z$replication, mean)
  old_cover <- covered(z$lower_20, z$upper_20)
  new_cover <- covered(z$lower_4, z$upper_4)
  data.frame(side, attempted = nrow(attempts), returned = nrow(p), peak, truth = p$truth[1L],
     mean_20 = mean(p$estimate_20), mean_4 = mean(p$estimate_4),
     mean_change_mcse = se(p$estimate_4 - p$estimate_20),
     rmse_20 = sqrt(mean((p$estimate_20 - p$truth)^2)), rmse_4 = sqrt(mean((p$estimate_4 - p$truth)^2)),
     coverage_20 = mean(old_cover), coverage_4 = mean(new_cover), coverage_4_mcse = se(new_cover),
     coverage_change_mcse = se(new_cover - old_cover))
})
save_csv(do.call(rbind, summary), "summary")
