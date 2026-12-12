# End-to-end checks on both switches, including the combined chain. The
# fixed-state numerical checks in the two block tests are independent of this.
library(FAIRR)
set.seed(9014)
Y <- matrix(rnorm(96), 24L, 4L, dimnames=list(paste0("d",1:24),LETTERS[1:4]))
z <- rnorm(24L)
m <- cbind(z+rnorm(24), -z+rnorm(24))
m[2,] <- m[13,1] <- NA_real_
proxy <- fair_proxy(m, reliability=c(.5,NA), reliability_prior=c(2,3),
                    direction=c(1,-1), center=0, scale=1)
run <- function(..., panel=Y, target=proxy, impact="recursive", asym=TRUE, cores=1L) {
  # These intentionally short chains test the API, not Monte Carlo efficiency.
  withCallingHandlers(
    factorfair(panel, target, 2, c("C","B"), H=3, chains=2, iter=100, warmup=50, thin=2,
               keep_draws=TRUE, seed=1951, cores=cores, impact=impact, asym=asym, ...),
    warning=function(w) {
      if (grepl("The ESS has been capped", conditionMessage(w), fixed=TRUE))
        invokeRestart("muffleWarning")
    })
}
fails <- function(x) inherits(tryCatch(x,error=identity),"error")
stopifnot(fails(run(shock_update="invalid")), fails(run(parameter_update="invalid")))
initial <- run()
stopifnot(identical(initial,run(shock_update="current",parameter_update="current")),
          is.null(initial$diagnostics$shock_blocks), is.null(initial$diagnostics$parameter_blocks))
for (arms in list(c("joint","current"),c("current","joint"),c("joint","joint"))) {
  fit <- run(shock_update=arms[1],parameter_update=arms[2])
  diag <- fit$diagnostics
  stopifnot(fit$data$shock_update==arms[1],fit$data$parameter_update==arms[2],
            !identical(fit$draws,initial$draws),
            is.null(diag$shock_blocks)==(arms[1]=="current"),
            is.null(diag$parameter_blocks)==(arms[2]=="current"))
  for (h in diag$shock_blocks) {
    stopifnot(h$attempted>=50*6, h$accepted>0, h$accepted<=h$attempted,
              h$sign_accepted<=h$sign_proposed, h$flips_accepted>=h$sign_accepted,
              h$numerical_failures==0, h$max_dates==4)
  }
  for (b in diag$parameter_blocks) {
    stopifnot(identical(dim(b$attempted),c(2L,3L)),all(b$attempted==50),
              any(b$accepted>0),all(is.finite(b$tuning)),all(b$nonfinite==0))
  }
}
# The chain seeds and the within-chain order are independent of parallelism.
again <- run(shock_update="joint", parameter_update="joint",
             cores=if (.Platform$OS.type=="windows") 1L else 2L)
stopifnot(identical(fit$draws,again$draws), identical(fit$diagnostics,again$diagnostics))
for (mode in c("recursive","dense","legacy")) {
  fit <- run(shock_update="joint", parameter_update="joint", impact=mode, asym=FALSE,
             target=if (mode=="legacy") z else proxy)
  q <- if (mode=="legacy") 2L else 3L
  for (h in fit$diagnostics$shock_blocks) {
    stopifnot(h$attempted==50, h$accepted==50, h$numerical_failures==0,
              h$max_dates==nrow(Y), h$half_bandwidth==q*4-1)
  }
  stopifnot(all(fit$irf$asymmetry$mean==0), nrow(fit$innovations$mean)==nrow(Y))
}
# Test a fixed nonzero background, correlated target prior and partial sign
# restriction in combination with both sweeps. Reconstruct factors from draws.
keys <- paste0("factor2:target:", c("positive","negative"))
V <- matrix(c(.7,.3,.3,.9), 2L, dimnames=list(keys,keys))
prior <- fair_impact("dense", fixed=c("factor1:latent1:positive"=.8,
                                     "factor1:latent2:negative"=0),
                     sign=c("factor2:target:negative"=-1), covariance=V)
fit <- run(shock_update="joint", parameter_update="joint", impact=prior)
for (d in fit$draws) {
  stopifnot(all(d$impact[1,1,1,]==.8), all(d$impact[1,2,2,]==0),
            all(d$target_impact[2,2,]<0),all(d$proxy_rho[1,]==.5))
  for (i in seq_len(dim(d$factor)[3])) {
    f <- matrix(0,21L,2L)
    for (j in 1:3) for (s in 1:2) {
      x <- if (j==1) d$target[,i] else d$u[,j-1,i]
      x <- if (s==1) pmax(x,0) else pmin(x,0)
      if (j>1) x <- x-c(1,-1)[s]/sqrt(2*pi)
      for (h in 0:3) {
        b <- if (!h) d$full_impact[,j,s,i] else
          d$a[,j,s,i]*exp(-.5*((h-d$b[,j,s,i])/d$c[,j,s,i])^2)
        f <- f+outer(x[(4:24)-h],b)
      }
    }
    stopifnot(max(abs(d$factor[,,i]-f))<1e-10)
  }
}
