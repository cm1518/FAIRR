# From the repository root:
# Rscript --vanilla validation/proxy_fair/geweke_factor.R [workers] [output_directory]
# Independent joint draws use fixed units/prior hyperparameters across paths.
source("validation/factor_fair/geweke.R")

proxy_factor_moments <- function(Y, m, st, direction, H) {
  n <- nrow(Y)
  fit <- reference_panel(st$target, st, H)
  residual <- sweep(Y-fit, 2L, sqrt(st$variance), "/")
  loading <- direction * st$proxy_omega * sqrt(st$proxy_rho)
  error_sd <- st$proxy_omega * sqrt(1-st$proxy_rho)
  proxy_fit <- sweep(outer(st$target, loading), 2L, st$proxy_mean, "+")
  z <- sweep(m-proxy_fit, 2L, error_sd, "/")
  # Bounded transformations keep the paired moment variances finite.
  index <- H+3L
  raw <- c(early=st$target[1], target=st$target[index], background=st$u[index, 1],
           target_amplitude=st$a[1, 1, 1], target_center=st$b[1, 1, 1],
           log_target_width=log(st$c[1, 1, 1]), intercept=st$alpha[1]/5)
  if (dim(st$a)[3L] == 2L) {
    raw <- c(raw, signed_difference=st$a[1, 1, 1]-st$a[1, 1, 2])
  }
  for (j in seq_len(ncol(m))) {
    raw[paste0("location", j)] <- st$proxy_mean[j]/2
    raw[paste0("log_scale", j)] <- log(st$proxy_omega[j])
    if (j==2L) raw["learned_reliability"] <- st$proxy_rho[j]
  }
  v <- tanh(raw)
  # Check association of each reconstruction with the observed data and
  # residual energies referenced to the true (unshifted) observation dates.
  c(v, setNames(v^2, paste0(names(v), "_sq")),
    panel_energy=pchisq(sum(residual^2), length(residual)),
    proxy_energy=pchisq(sum(z^2, na.rm=TRUE), sum(!is.na(z))),
    proxy_target=tanh(st$target[index])*tanh(m[index, 1]),
    panel_target=tanh(st$target[index])*tanh(Y[index-H, 1]))
}

proxy_factor_one_path <- function(index, sides, count, shifted, kernel) {
  set.seed(7300000L + sides*100000L + count*10000L + shifted*2000L + index)
  n <- 14L
  H <- 3L
  Traw <- n+H
  st <- factors_prior(n, 4L, 2L, H, sides)
  st$target <- rnorm(Traw)
  st$proxy_mean <- rnorm(count,0,2)
  st$proxy_omega <- exp(rnorm(count))
  st$proxy_rho <- if (count==1L) .55 else c(.55, rbeta(1, 2, 3))
  direction <- c(1,-1)[seq_len(count)]
  slope <- direction*st$proxy_omega*sqrt(st$proxy_rho)
  sd <- st$proxy_omega*sqrt(1-st$proxy_rho)
  noise <- sweep(matrix(rnorm(count*Traw), Traw, count), 2L, sd, "*")
  m <- sweep(outer(st$target, slope) + noise, 2L, st$proxy_mean, "+")
  m[c(2, Traw-1L), 1] <- NA_real_
  if (count==2) m[c(1, 2, 9), 2] <- NA_real_
  Y <- reference_panel(st$target, st, H) +
       sweep(matrix(rnorm(n*4L), n), 2L, sqrt(st$variance), "*")
  measured <- if (shifted) m[c(Traw, seq_len(Traw-1L)), , drop=FALSE] else m
  design <- list(m=measured, direction=direction, reliability=c(.55, NA_real_)[seq_len(count)],
                 reliability_prior=matrix(rep(c(2,3), count), count, 2L, byrow=TRUE))
  end <- kernel(Y, matrix(0,n,H+1L), st$loadings, H, 4L, 0L, 1L, sides==1L,
                initial=st, save_states=FALSE, proxy=design)$final
  cbind(before=proxy_factor_moments(Y,m,st,direction,H),
        after=proxy_factor_moments(Y,m,end,direction,H))
}

proxy_factor_geweke <- function(workers, directory, kernel=getFromNamespace("fair_factor_chain_cpp","FAIRR")) {
  records <- results <- list()
  for (sides in 1:2) for (count in 1:2) for (shifted in c(FALSE, TRUE)) {
    paths <- if (shifted) 256L else 1024L
    draws <- parallel::mclapply(seq_len(paths), proxy_factor_one_path,
            sides=sides, count=count, shifted=shifted, kernel=kernel, mc.cores=workers, mc.set.seed=FALSE)
    arr <- simplify2array(draws)
    stopifnot(length(dim(arr))==3L,dim(arr)[3L]==paths,all(is.finite(arr)))
    key <- paste(sides,count,shifted)
    records[[key]] <- arr
    d <- arr[,"after",]-arr[,"before",]
    difference <- rowMeans(d)
    mcse <- apply(d,1L,stats::sd)/sqrt(paths)
    p <- 2*stats::pt(-abs(difference/mcse),paths-1L)
    results[[key]] <- data.frame(sides, proxies=count, arm=if (shifted) "mistimed" else "production",
      moment=rownames(d), paths, prior_mean=rowMeans(arr[,"before",]),
      posterior_update_mean=rowMeans(arr[,"after",]),difference,mcse,p,row.names=NULL)
  }
  tab <- do.call(rbind, results)
  tab$holm_p <- ave(tab$p, tab$arm, FUN=function(p) stats::p.adjust(p,"holm"))
  dir.create(directory, recursive=TRUE, showWarnings=FALSE)
  write.csv(tab, file.path(directory,"factor_geweke.csv"),row.names=FALSE)
  saveRDS(records, file.path(directory,"factor_geweke_paths.rds"))
  print(with(tab, table(arm, rejected=holm_p<.05)))
  invisible(tab)
}

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  proxy_factor_geweke(if(length(args)) as.integer(args[1]) else 2L,
                      if(length(args)>1L) args[2] else "validation/proxy_fair/results")
}
