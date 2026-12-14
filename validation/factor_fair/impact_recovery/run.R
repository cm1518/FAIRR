# Run from the repository root; arguments are output directory, workers, and
# optionally the source directory of the installed package.
recovery_settings <- list(replications = 24L, dates = 144L, H = 5L, chains = 4L,
                          iter = 16000L, warmup = 6000L, thin = 10L)
recovery_modes <- c("legacy", "recursive")

recovery_data <- function(id, cfg) {
  set.seed(813200L + id)
  T <- cfg$dates
  h <- 0:cfg$H
  # Positive and negative numbers here are signed slopes; the observed shock
  # itself enters with its sign. The anchor has loading exactly one.
  kernel <- function(a, b, w) a * exp(-.5 * ((h - b) / w)^2)
  target <- cbind(positive = kernel(1.3, 3, 2.3), negative = kernel(.45, 3, 2.3))
  background <- cbind(positive = kernel(.25, 1.7, 1.15), negative = kernel(.18, 2.1, 1.35))
  target[1L, ] <- 0
  background[1L, ] <- c(.65, .85)
  # Presample shocks supply the first H panel rows. The public likelihood
  # starts at H+1, conditional on the observed target history.
  total <- T + cfg$H
  z <- rnorm(total)
  u <- rnorm(total)
  dated <- seq_len(T) + cfg$H
  f <- numeric(T)
  for (j in h) {
    t <- dated - j
    f <- f + target[j + 1L, 1L] * pmax(z[t], 0) +
      target[j + 1L, 2L] * pmin(z[t], 0) +
      background[j + 1L, 1L] * (pmax(u[t], 0) - 1/sqrt(2*pi)) +
      background[j + 1L, 2L] * (pmin(u[t], 0) + 1/sqrt(2*pi))
  }
  L <- c(anchor = 1, second = .8, third = -.6, fourth = .45)
  noise_sd <- c(.45, .6, .6, .55)
  Y <- tcrossprod(f, L) + sweep(matrix(rnorm(T*length(L)), T), 2, noise_sd, "*")
  colnames(Y) <- names(L)
  list(Y = Y, Z = z[dated], target = target)
}

recovery_score <- function(fit, target) {
  do.call(rbind, lapply(c(0L, 3L), function(h) {
    traces <- lapply(fit$draws, function(d) {
      slopes <- if (h == 0L) d$full_impact["factor1","observed",,] else
        d$a["factor1","observed",,] * exp(-.5 * ((h - d$b["factor1","observed",,]) /
                                                  d$c["factor1","observed",,])^2)
      cbind(positive = slopes[1,], negative = -slopes[2,], contrast = slopes[1,] - slopes[2,])
    })
    truth <- c(target[h+1L,1], -target[h+1L,2], target[h+1L,1] - target[h+1L,2])
    do.call(rbind, lapply(seq_along(truth), function(j) {
      x <- do.call(cbind, lapply(traces, function(a) a[,j]))
      kind <- colnames(traces[[1L]])[j]
      ci <- if (kind == "contrast") .90 else .95
      q <- as.numeric(quantile(x, c((1-ci)/2, 1-(1-ci)/2)))
      expected <- if (kind == "contrast") {
        vapply(fit$irf$asymmetry, function(a) a["anchor","observed",h+1L], 0)
      } else {
        vapply(fit$irf$unit_response, function(a) a["anchor","observed",kind,h+1L], 0)
      }
      stopifnot(max(abs(c(mean(x), q)-expected)) < 1e-9)
      data.frame(horizon = h, kind, truth = unname(truth[j]), estimate = mean(x),
                 level = ci, low = q[1], high = q[2], rhat = posterior::rhat(x),
                 bulk = posterior::ess_bulk(x), tail = posterior::ess_tail(x))
    }))
  }))
}

recovery_one <- function(id, cfg, out, fingerprint) {
  data <- recovery_data(id, cfg)
  pair <- lapply(seq_along(recovery_modes), function(k) {
    mode <- recovery_modes[k]
    seed <- 912000L + 10L*id + (k-1L)*cfg$chains
    start <- proc.time()[["elapsed"]]
    fit <- tryCatch(FAIRR::factorfair(data$Y, data$Z, 1L, "anchor", cfg$H, asym=TRUE,
                    chains=cfg$chains, cores=1L, iter=cfg$iter, warmup=cfg$warmup, thin=cfg$thin,
                    seed=seed, keep_draws=TRUE, impact=mode), error=identity)
    success <- !inherits(fit, "error")
    status <- data.frame(id, mode, data_seed=813200L+id, first_chain_seed=seed,
                         last_chain_seed=seed+cfg$chains-1L, returned=success,
                         seconds=unname(proc.time()[["elapsed"]]-start),
                         error=if (success) "" else conditionMessage(fit))
    if (!success) return(list(status=status))
    stopifnot(identical(fit$data$chain_seeds, seq.int(seed, length.out=cfg$chains)))
    list(status=status, score=cbind(id, mode, recovery_score(fit, data$target)))
  })
  dst <- file.path(out, "checkpoints", sprintf("pair-%03d.rds", id))
  tmp <- tempfile(tmpdir=dirname(dst))
  saveRDS(list(id=id, fingerprint=fingerprint, pairs=pair), tmp)
  stopifnot(file.rename(tmp, dst))
  message(sprintf("Finished matched dataset %d of %d", id, cfg$replications))
  TRUE
}

recovery_main <- function(args) {
  out <- if (length(args)) args[1] else "validation/factor_fair/impact_recovery/results"
  workers <- if (length(args)>=2L) as.integer(args[2]) else 2L
  root <- if (length(args)>=3L) args[3] else "."
  stopifnot(workers >= 1L)
  loadNamespace("FAIRR")
  dir.create(file.path(out,"checkpoints"), recursive=TRUE, showWarnings=FALSE)
  cfg <- recovery_settings
  code <- c("R/factorfair.R", "R/fair-impact.R", "src/factorfair.cpp", "src/factorimpact.h",
            "src/factorshocks.h", "src/factorparameters.h","src/factorblocks.h","src/factorellipse.h","src/factortempering.h")
  script <- "validation/factor_fair/impact_recovery/run.R"
  fingerprint <- data.frame(component=c(code,script,"installed FAIRR library"),
    md5=unname(tools::md5sum(c(file.path(root,code), script, getLoadedDLLs()[["FAIRR"]][["path"]]))))
  stopifnot(!anyNA(fingerprint$md5))
  settings <- data.frame(as.data.frame(cfg), indicators=4, factors=1,
                         package=as.character(packageVersion("FAIRR")), R=R.version.string)
  record <- function(x, file) {
    path <- file.path(out,file)
    if (file.exists(path)) stopifnot(identical(read.csv(path,colClasses="character"),
                                             data.frame(lapply(x,as.character)))) else
      write.csv(x,path,row.names=FALSE)
  }
  record(settings,"settings.csv")
  record(fingerprint,"source_id.csv")
  files <- file.path(out, "checkpoints", sprintf("pair-%03d.rds", seq_len(cfg$replications)))
  pending <- which(!file.exists(files))
  if (length(pending)) {
    done <- parallel::mclapply(pending, recovery_one, cfg=cfg, out=out, fingerprint=fingerprint,
                              mc.cores=min(workers,length(pending)), mc.set.seed=FALSE)
    stopifnot(all(vapply(done,isTRUE,logical(1))))
  }
  pairs <- lapply(files, readRDS)
  stopifnot(all(vapply(pairs, function(z) identical(z$fingerprint, fingerprint), logical(1))))
  records <- unlist(lapply(pairs, "[[", "pairs"), recursive=FALSE)
  status <- do.call(rbind,lapply(records,"[[","status"))
  status$checkpoint_md5 <- rep(unname(tools::md5sum(files)), each=length(recovery_modes))
  write.csv(status,file.path(out,"attempts.csv"),row.names=FALSE)
  scores <- do.call(rbind,lapply(records,"[[","score"))
  write.csv(scores,file.path(out,"replications.csv"),row.names=FALSE)
  source("validation/factor_fair/impact_recovery/summarize.R")
  recovery_summary(scores, out)
}

if (sys.nframe()==0L) recovery_main(commandArgs(TRUE))
