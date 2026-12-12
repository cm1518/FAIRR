# Run from the repository root with FAIRR installed. Compare independent
# before/after pairs, each starting at an exact draw from the joint law.
library(FAIRR)
source("validation/factor_fair/geweke.R")
kernel <- getFromNamespace("fair_factor_chain_cpp", "FAIRR")
prepare <- getFromNamespace("fair_impact_prepare", "FAIRR")
proxy_prepare <- getFromNamespace("fair_proxy_prepare", "FAIRR")

# Both determinant orientations are possible. Nonzero means and correlations
# across slopes make the probability of a sign reflection depend on the state.
keys <- paste0("factor1:", c("target", "latent1", "target", "latent1"), ":",
               rep(c("positive", "negative"), each = 2))
mu <- setNames(c(-.2, .7, .5, .3), keys)
sd_impact <- c(.45, .9, .55, .8)
V <- outer(sd_impact, sd_impact)*(.55*diag(4)+.45)
dimnames(V) <- list(keys, keys)
root <- t(chol(V))
dense_prior <- fair_impact("dense", mean = mu, covariance = V)

one <- function(id, sides, proxy, dense, control, spec, sampler = kernel, extra = NULL) {
  set.seed(89200000L + 20000L*sides + 10000L*proxy + 100000L*dense + 200000L*control + id)
  H <- 4L
  n <- 20L
  r <- if (dense) 1L else 2L
  st <- factors_prior(n, 5L, r, H, sides)
  if (dense) {
    repeat {
      g <- mu + drop(root %*% rnorm(4))
      if (g[2]*g[4] > 0) break
    }
    st$impact[] <- g[c(2,4)]
    st$target_impact <- matrix(g[c(1,3)], 1L)
  } else {
    st$target_impact <- matrix(rnorm(r*sides), r, sides)
  }
  z <- rnorm(n+H)
  Y <- reference_panel(z, st, H) + sweep(matrix(rnorm(5*n), n), 2, sqrt(st$variance), "*")
  design <- NULL
  direction <- c(-1,1)
  if (proxy) {
    st$target <- z
    st$proxy_rho <- runif(2)
    st$proxy_omega <- exp(rnorm(2))
    st$proxy_mean <- rnorm(2, sd = 2)
    slope <- direction*sqrt(st$proxy_rho)*st$proxy_omega
    noise <- sweep(matrix(rnorm(2*length(z)), ncol = 2), 2,
                   st$proxy_omega*sqrt(1-st$proxy_rho), "*")
    m <- sweep(outer(z, slope) + noise, 2, st$proxy_mean, "+")
    m[c(1,7,23),1] <- NA_real_
    m[c(3,7,21),2] <- NA_real_
    design <- proxy_prepare(fair_proxy(m, reliability_prior = c(1,1),
                                       direction = direction, center = 0, scale = 1))
  }
  moments <- function(x) {
    path <- if (proxy) x$target else z
    G <- x$target_impact
    raw <- c(target_first = G[1,1], target_last = G[r,sides],
             slope_lag = G[1,1]*x$a[1,1,1], slope_u = G[r,sides]*x$u[10,r],
             loading_slope = x$loadings[4,r]*G[r,sides],
             final_score = G[r,sides]*tanh(Y[n,r])*tanh(path[n+H]),
             final_u = x$u[n+H,r])
    if (sides==2L) raw <- c(raw, branch_gap = G[1,1]-G[1,2], cross = G[1,1]*G[1,2])
    if (dense) {
      orientation <- sign(x$impact[1])
      resid <- sweep(Y-reference_panel(path,x,H), 2, sqrt(x$variance), "/")
      base <- c(orientation = orientation, noise_energy = pchisq(sum(resid^2), length(resid)))
      raw <- c(raw, own_plus = x$impact[1], own_minus = x$impact[2],
               paired = prod(x$impact), same = x$impact[1]*G[1,1],
               opposite = x$impact[2]*G[1,1], signed_lag = orientation*x$a[1,2,2],
               signed_target = orientation*G[1,1], signed_u = orientation*x$u[3,1],
               presample = x$u[1,1], intercept = x$alpha[1]/5,
               loading = x$loadings[3,1], log_variance = log(x$variance[1]))
    } else {
      base <- factor_moments(Y, path, H, x)
      base <- base[names(base) != "negative_shock_sq"]
    }
    if (proxy) {
      slope <- direction*sqrt(x$proxy_rho)*x$proxy_omega
      err <- sweep(m-sweep(outer(path,slope), 2, x$proxy_mean, "+"), 2,
                   x$proxy_omega*sqrt(1-x$proxy_rho), "/")
      raw <- c(raw, first_proxy = x$proxy_rho[1], second_proxy = x$proxy_rho[2],
               product = prod(x$proxy_rho), location = x$proxy_mean[1],
               logscale = log(x$proxy_omega[2]), target_missing = path[7],
               sign_reading = sign(path[6])*tanh(m[6,1]),
               signal_score = G[1,1]*tanh(sum(tail(path,n)*Y[,1])/sqrt(n)),
               reading_energy = pchisq(sum(err^2,na.rm=TRUE), sum(!is.na(err))))
    }
    w <- tanh(raw)
    # Squaring a sign times a fixed reading gives no within-pair variation.
    sq <- w[names(w) != "sign_reading"]
    c(base, w, setNames(sq^2, paste0(names(sq), "_square")),
      if (!is.null(extra)) extra(x, H))
  }
  ans <- sampler(Y, if (proxy) matrix(0,n,H+1) else embed(z,H+1L), st$loadings,
                H, 12L, 0L, 1L, sides==1L, st, FALSE, proxy=design, impact_spec=spec)
  end <- ans$final
  if (control) {
    # Deliberately force a reflection ignoring the asymmetric impact prior.
    # The likelihood alone cannot detect this transformation.
    end$u <- -end$u
    end$impact[] <- -rev(end$impact)
    end$a[1,2,] <- -rev(end$a[1,2,])
    end$b[1,2,] <- rev(end$b[1,2,])
    end$c[1,2,] <- rev(end$c[1,2,])
  }
  f <- reference_factor(if (proxy) end$target else z, end, H)
  list(diff = moments(end)-moments(st), error = max(abs(ans$final_factor-f)),
       flipped = st$impact[1]*end$impact[1] < 0)
}

run <- function(sides, proxy, dense = FALSE, control = FALSE) {
  paths <- if (control) 512L else 4096L
  spec <- if (dense) prepare(dense_prior, 1L, TRUE) else prepare(fair_impact(), 2L, sides==2L)
  res <- parallel::mclapply(seq_len(paths), one, sides=sides, proxy=proxy, dense=dense,
                            control=control, spec=spec, mc.cores=workers, mc.set.seed=FALSE)
  x <- do.call(cbind, lapply(res, "[[", "diff"))
  err <- max(vapply(res, "[[", numeric(1), "error"))
  flips <- sum(vapply(res, "[[", logical(1), "flipped"))
  e <- apply(x, 1, sd)/sqrt(paths)
  stopifnot(ncol(x)==paths, all(is.finite(x)), all(e>0), err<1e-9, !dense || flips>0)
  family <- if (control) "wrong_reflection" else if (dense) "dense" else "default"
  cat(family, sides, proxy, "max factor error", err, "orientation changes", flips, "\n")
  data.frame(family, sides, proxy, moment=rownames(x), paths, delta=rowMeans(x), mcse=e,
             p=2*pt(-abs(rowMeans(x)/e), paths-1), row.names=NULL)
}
if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  workers <- if (length(args)) as.integer(args[1]) else 2L
  out <- if (length(args)>1L) args[2] else "validation/factor_fair/audit/results"
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  tab <- rbind(run(1L,FALSE), run(2L,FALSE), run(1L,TRUE), run(2L,TRUE),
               run(2L,TRUE,TRUE), run(2L,TRUE,TRUE,TRUE))
  tab$holm_p <- ave(tab$p, tab$family, FUN=function(p) p.adjust(p,"holm"))
  print(with(tab, table(family, rejected=holm_p<.05)))
  write.csv(tab, file.path(out, "geweke_extended.csv"), row.names=FALSE)
}
