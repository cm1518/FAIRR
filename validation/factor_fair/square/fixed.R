# Rscript --vanilla validation/factor_fair/square/fixed.R [workers] [out]
# Independent Gaussian integration + prior importance sampling, two anchors,
# H = 1, four likelihood dates, observed target, two asymmetric response columns.
observed <- c(-.2, 1.4, -1.3, .9, -2)
panel <- rbind(c(1.8, -.5), c(-1.1, .7), c(.4, -1.5), c(-.7, .4))
# Column-major signs [+,-,+,+] imply strictly positive mixed determinants.
restriction <- c(1,-1,1,1)
half <- 1/sqrt(2*pi)
z0 <- observed[-1]
z1 <- observed[-length(observed)]
prior_cov <- diag(c(25,1,1,1,1))

# Draw nuisance quantities from their joint prior, independently of FAIRR.
# Conditional on these, the rows are independent Gaussian regressions in
# the intercept and four lag amplitudes. Integrate those ten unknowns exactly.
importance_batch <- function(batch) {
  set.seed(834600L+batch)
  replicate(5000L, {
    u <- rnorm(5)
    u0 <- u[-1]
    u1 <- u[-length(u)]
    design <- cbind(1,pmax(z1,0),pmax(u1,0)-half,pmin(z1,0),pmin(u1,0)+half)
    B <- matrix(restriction*abs(rnorm(8)),nrow=2)
    impact <- cbind(pmax(z0,0),pmax(u0,0)-half,pmin(z0,0),pmin(u0,0)+half)
    resid <- panel-tcrossprod(impact,B)
    s2 <- 1/rgamma(2,3,rate=2)
    w <- matrix(exp(-.5*((1-rnorm(8,.5,1))/rlnorm(8,0,.55))^2),2)
    expected <- matrix(NA_real_,2,5)
    ll <- 0
    for (i in 1:2) {
      X <- t(t(design)*c(1,w[i,]))
      cross <- prior_cov %*% t(X)
      R <- chol(X %*% cross+diag(s2[i],4))
      e <- forwardsolve(t(R),resid[,i])
      ll <- ll-sum(log(diag(R)))-sum(e^2)/2
      expected[i,] <- drop(cross %*% backsolve(R,e))
    }
    c(log_weight=ll, target_plus=B[1,1], target_minus=B[1,3],
      target_gap=B[1,1]-B[1,3], target_price_gap=B[2,1]-B[2,3],
      cross_gap=B[1,2]-B[1,4], own_gap=B[2,2]-B[2,4],
      intercept=expected[1,1], lag_target=expected[2,2]*w[2,1],
      lag_other=expected[1,5]*w[1,4], log_variance=log(s2[1]),
      presample=u[1], last=u[5], cross_shock=B[1,2]*u[5])
  })
}

integrate_panel <- function(workers) {
  xs <- parallel::mclapply(1:40,importance_batch,mc.cores=workers,mc.set.seed=FALSE)
  stopifnot(all(vapply(xs,is.matrix,logical(1))))
  x <- do.call(cbind,xs)
  wt <- exp(x[1,]-max(x[1,]))
  wt <- wt/sum(wt)
  ess <- 1/sum(wt^2)
  value <- x[-1,]
  direct <- drop(value %*% wt)
  direct_se <- sqrt(drop(((value-direct)^2) %*% (wt^2)))
  stopifnot(ncol(value)==200000L,ess>10000,all(is.finite(direct)),all(direct_se>0))
  data.frame(quantity=names(direct), direct, direct_se, draws=ncol(value),
             importance_ess=ess, row.names=NULL)
}

compare_panel <- function(reference,workers,method,iterations=160000L,
                          impact_update="current",parameter_update="joint",
                          shock_update="current",inverse_temperatures=1,
                          transport_update=method %in% c("transport","both")) {
  keys <- expand.grid(factor=c("factor1","factor2"), shock=c("target","latent1"),
                      branch=c("positive","negative"),stringsAsFactors=FALSE)
  signs <- setNames(rep(restriction,2),do.call(paste,c(keys,sep=":")))
  prior <- FAIRR::fair_impact("dense",sign=signs)
  fit <- FAIRR::factorfair(rbind(c(0,0),panel),observed,2,1:2,1,
               impact=prior,asym=TRUE,shock_structure="square",
               parameter_update=parameter_update,shock_update=shock_update,
               impact_update=impact_update,inverse_temperatures=inverse_temperatures,
               column_update=method %in% c("column","both"),
               transport_update=transport_update,
               iter=iterations,warmup=20000L,thin=10L,chains=4L,
               cores=workers,seed=118373L,keep_draws=TRUE)
  if (length(inverse_temperatures)>1L) stopifnot(all(vapply(
    fit$diagnostics$tempering,function(x) all(x$accepted>0) && x$round_trips>0,logical(1))))
  traces <- lapply(fit$draws,function(d) {
    B <- d$full_impact
    lag <- d$a*exp(-.5*((1-d$b)/d$c)^2)
    cbind(target_plus=B[1,1,1,],target_minus=B[1,1,2,],
          target_gap=B[1,1,1,]-B[1,1,2,],target_price_gap=B[2,1,1,]-B[2,1,2,],
          cross_gap=B[1,2,1,]-B[1,2,2,],own_gap=B[2,2,1,]-B[2,2,2,],
          intercept=d$alpha[1,],lag_target=lag[2,1,1,],lag_other=lag[1,2,2,],
          log_variance=log(d$variance[1,]),presample=d$u[1,1,],last=d$u[5,1,],
          cross_shock=B[1,2,1,]*d$u[5,1,])
  })
  stopifnot(identical(reference$quantity,colnames(traces[[1]])))
  do.call(rbind,lapply(seq_len(nrow(reference)),function(i) {
    mat <- do.call(cbind,lapply(traces,function(x) x[,i]))
    se <- posterior::mcse_mean(mat)
    score <- (mean(mat)-reference$direct[i])/sqrt(se^2+reference$direct_se[i]^2)
    data.frame(method,iterations,reference[i,],chain=mean(mat),chain_se=se,
               rhat=posterior::rhat(mat),z=score,row.names=NULL)
  }))
}

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  workers <- if (length(args)) as.integer(args[1]) else 2L
  out <- if (length(args)>1L) args[2] else "validation/factor_fair/square/results"
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  ref <- integrate_panel(workers)
  print(ref)
  tab <- do.call(rbind,lapply(c("baseline","column","transport","both"),function(method) {
    message(format(Sys.time())," running ",method)
    compare_panel(ref,workers,method)
  }))
  write.csv(tab,file.path(out,"fixed.csv"),row.names=FALSE)
  print(with(tab,tapply(abs(z),method,max)))
  stopifnot(all(is.finite(tab$z)),all(abs(tab$z)<4),all(tab$rhat<1.01))
}
