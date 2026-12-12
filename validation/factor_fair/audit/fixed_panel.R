# A direct posterior benchmark with one factor, one lag and four likelihood dates.
# Run from the repository root with the installed FAIRR package.
library(FAIRR)
args <- commandArgs(TRUE)
workers <- if (length(args)) as.integer(args[1]) else 2L
out <- if (length(args)>1L) args[2] else "validation/factor_fair/audit/results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
y <- c(2.1, -1.1, .4, .5)
z <- c(-.2, 2.4, -1.3, .9, -2)
keys <- paste0("factor1:target:", c("positive", "negative"))
V <- matrix(c(.7, .45, .45, 1.2), 2, dimnames = list(keys, keys))
prior <- fair_impact(mean = setNames(c(.3, -.4), keys), covariance = V)
# Integrate the intercept, both target impacts and four lag amplitudes
# analytically conditional on all other unknowns. Sample the latter from their
# priors. Weight by the marginal Gaussian density of the four observations.
mu <- c(0, .3, -.4, rep(0, 4))
P <- diag(c(25, rep(1, 6)))
P[2:3, 2:3] <- V
X0 <- cbind(1, pmax(z[-1],0), pmin(z[-1],0), pmax(z[-5],0), pmin(z[-5],0))
m <- 1/sqrt(2*pi)
batch <- function(i) {
  set.seed(318400L+i)
  replicate(5000L, {
    u <- rnorm(5)
    d <- abs(rnorm(2))
    s2 <- 1/rgamma(1, 3, rate = 2)
    X <- cbind(X0, pmax(u[-5],0)-m, pmin(u[-5],0)+m)
    w <- exp(-.5*((1-rnorm(4,.5,1))/rlnorm(4,0,.55))^2)
    X[,4:7] <- t(t(X[,4:7])*w)
    innovation <- y - d[1]*(pmax(u[-1],0)-m) - d[2]*(pmin(u[-1],0)+m) - drop(X %*% mu)
    PX <- P %*% t(X)
    R <- chol(X %*% PX + diag(s2,4))
    e <- forwardsolve(t(R), innovation)
    loglik <- -sum(log(diag(R))) - sum(e^2)/2
    conditional <- mu + drop(PX %*% backsolve(R, e))
    c(loglik, conditional[2], conditional[3], conditional[2]-conditional[3],
      conditional[1], conditional[4], conditional[7], d[1], log(s2), u[1], u[5])
  })
}
draws <- do.call(cbind, parallel::mclapply(1:40, batch, mc.cores = workers, mc.set.seed = FALSE))
wt <- exp(draws[1,]-max(draws[1,]))
wt <- wt/sum(wt)
cat("Effective importance sample", 1/sum(wt^2), "of", length(wt), "\n")

compare <- function(iterations, seed, shock_update = "current", parameter_update = "current") {
  fit <- factorfair(matrix(c(0, y)), z, 1, 1, 1, impact = prior, asym = TRUE,
                    iter = iterations, warmup = 20000L, thin = 10L, chains = 4L,
                    cores = workers, seed = seed, keep_draws = TRUE,
                    shock_update = shock_update, parameter_update = parameter_update)
  samples <- lapply(fit$draws, function(d) {
    g <- d$target_impact[1,,]
    cbind(positive = g[1,], negative = g[2,], difference = g[1,]-g[2,],
          intercept = d$alpha[1,], target_lag = d$a[1,1,1,],
          background_lag = d$a[1,2,2,], background_impact = d$impact[1,1,1,],
          log_variance = log(d$variance[1,]), presample = d$u[1,1,], last = d$u[5,1,])
  })
  do.call(rbind, lapply(seq_len(ncol(samples[[1]])), function(j) {
    x <- draws[j+1L,]
    ref <- sum(wt*x)
    se <- sqrt(sum((wt*(x-ref))^2))
    M <- do.call(cbind, lapply(samples, function(d) d[,j]))
    mc <- posterior::mcse_mean(M)
    data.frame(iterations, seed, parameter = colnames(samples[[1]])[j], direct = ref, direct_se = se,
               chain = mean(M), chain_se = mc, rhat = posterior::rhat(M),
               z = (mean(M)-ref)/sqrt(se^2+mc^2))
  }))
}
# Repeat with fresh chains and a longer run to check Monte Carlo precision.
if (sys.nframe()==0L) {
  tab <- rbind(compare(100000L, 83825L), compare(400000L, 118373L))
  print(tab)
  write.csv(tab, file.path(out, "fixed_panel.csv"), row.names = FALSE)
  stopifnot(all(is.finite(tab$z)), all(abs(tab$z)<4), all(tab$rhat<1.01))
}
