# Geweke joint-distribution experiment for the compiled scalar proxy likelihood.
# Usage: Rscript --vanilla validation/proxy_fair/geweke_scalar.R [workers] [outdir]
#                 [production paths per design] [shifted-control paths per design]
# All priors, hyperparameters, masks and transitions are fixed before simulation.
scalar_prior <- function(S, J) {
  widths <- numeric(S)
  for (i in seq_len(S)) {
    repeat {
      widths[i] <- rnorm(1, .9, .45)
      if (widths[i] > 0) break
    }
  }
  list(a = matrix(rnorm(S, .7, .65), S), b = matrix(rnorm(S, .9, .45), S),
       c = matrix(widths, S), sigma = rexp(1, rate = 1/.65),
       proxy_mean = array(rnorm(J, 0, 2), J), log_omega = array(rnorm(J), J),
       rho_free = array(rbeta(1, 2, 2), 1L))
}

# This reference builds the input of each dated observation in chronological
# coordinates. There are no nuisance regressors in this prior-predictive design.
scalar_geweke_signal <- function(s, p, H) {
  f <- numeric(length(s))
  for (i in seq_along(s)) {
    side <- if(nrow(p$a)==2L && s[i]<0) 2L else 1L
    h <- 0:min(H,length(s)-i)
    curve <- p$a[side,1] * exp(dnorm(h,p$b[side,1],p$c[side,1],log=TRUE) -
                                   dnorm(p$b[side,1],p$b[side,1],p$c[side,1],log=TRUE))
    f[i+h] <- f[i+h]+s[i]*curve
  }
  f[-seq_len(H)]
}

scalar_geweke_moments <- function(s, p, y, m, direction, rho, H) {
  T <- length(s)
  Yhat <- scalar_geweke_signal(s,p,H)
  w <- exp(p$log_omega)
  loadings <- direction*w*sqrt(rho)
  e <- sweep(m - s %o% as.numeric(loadings),2L,p$proxy_mean,"-")
  e <- sweep(e,2L,w*sqrt(1-rho),"/")
  u <- tanh(c(amplitude=p$a[1],center=p$b[1],width=p$c[1],sigma=p$sigma,
              reliability=unname(p$rho_free[1]),mu=unname(p$proxy_mean[1]),
              log_scale=unname(p$log_omega[1]),presample=s[1],shock=s[H+2L]))
  if (nrow(p$a)==2L) u <- c(u,gap=tanh(p$a[1]-p$a[2]))
  # Bounded PIT summaries avoid relying on the existence of inverse moments
  # of the sigma and noise-scale priors.
  c(u,stats::setNames(u^2,paste0(names(u),"_sq")),
    sign=as.numeric(s[H+2L]>0),
    fit_Y=pchisq(sum(((y-Yhat)/p$sigma)^2),length(y)),
    fit_proxy=pchisq(sum(e^2,na.rm=TRUE),sum(is.finite(e))),
    sign_proxy=mean(sign(s)*sign(m[,1]-p$proxy_mean[1]),na.rm=TRUE))
}

scalar_geweke_path <- function(i, S, control, model, step_size, max_depth) {
  T <- 12L
  H <- 2L
  J <- S
  set.seed(19240000L+S*100000L+as.integer(control)*10000L+i)
  p <- scalar_prior(S,J)
  direction <- c(1,-1)[seq_len(J)]
  rho <- if(J==1L) as.numeric(p$rho_free) else c(.75,as.numeric(p$rho_free))
  s <- rnorm(T)
  y <- scalar_geweke_signal(s,p,H)+rnorm(T-H,sd=p$sigma)
  m <- s %o% as.numeric(direction*exp(p$log_omega)*sqrt(rho)) +
    sweep(matrix(rnorm(T*J),T,J),2,as.numeric(exp(p$log_omega)*sqrt(1-rho)),"*")
  m <- sweep(m,2L,p$proxy_mean,"+")
  m[3L,1L] <- NA_real_
  if(J==2L) m[c(2L,7L),2L] <- NA_real_
  fit_m <- if(control) m[c(T,1:(T-1)),,drop=FALSE] else m
  # The mask shifts with the reading in the positive control.
  spec <- FAIRR::fair_proxy(fit_m, direction=direction, reliability=if(J==1L) NA_real_ else c(.75,NA),
                            reliability_prior=c(2,2), center=0, scale=1)
  ns <- asNamespace("FAIRR")
  d <- ns$fair_scalar_proxy_data(c(numeric(H),y),ns$fair_proxy_prepare(spec),H,1L,
                                 S==2L,NULL,c(.7,.9,.9),.45,.65)
  covariate <- direction*exp(p$log_omega)*sqrt(rho)
  noise2 <- exp(2*p$log_omega)*(1-rho)
  prec <- 1 + rowSums(sweep(1*!is.na(fit_m),2L,covariate^2/noise2,"*"))
  lin <- rowSums(sweep(sweep(fit_m,2,p$proxy_mean,"-"),2L,covariate/noise2,"*"),na.rm=TRUE)
  p$shock_raw <- sqrt(prec)*(s-lin/prec)
  before <- scalar_geweke_moments(s,p,y,m,direction,rho,H)
  nstep <- 4L
  fit <- suppressWarnings(rstan::sampling(model, data=d, init=list(p), chains=1L, cores=1L,
    iter=nstep, warmup=0L, refresh=0L, seed=9100000L+S*100000L+as.integer(control)*10000L+i,
    show_messages=FALSE, control=list(adapt_engaged=FALSE,metric="unit_e",stepsize=step_size,max_treedepth=max_depth)))
  if (fit@mode!=0L) stop("Stan transition failed for path ",i)
  end <- rstan::extract(fit,pars=c(names(p)[names(p)!="shock_raw"],"shock","rho"),permuted=FALSE)
  lookup <- function(name) as.numeric(end[nstep,1L,startsWith(dimnames(end)[[3L]],paste0(name,"["))])
  for (key in c("a","b","c","proxy_mean","log_omega","rho_free")) p[[key]][] <- lookup(key)
  p$sigma <- end[nstep,1L,"sigma"]
  after <- scalar_geweke_moments(lookup("shock"),p,y,m,direction,lookup("rho"),H)
  ds <- rstan::get_sampler_params(fit,inc_warmup=FALSE)[[1L]]
  list(before=before,after=after,steps=nrow(ds),divergences=sum(ds[,"divergent__"]),
       depth_hits=sum(ds[,"treedepth__"]==max_depth), acceptance=mean(ds[,"accept_stat__"]))
}

main <- function(args) {
  workers <- if(length(args)) as.integer(args[1L]) else 4L
  dir <- if(length(args)>1L) args[2L] else "validation/proxy_fair/results"
  tot <- if(length(args)>2L) as.integer(args[3:4]) else c(512L,192L)
  stopifnot(workers>=1L,all(tot>=4L))
  dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  model <- getFromNamespace("stanmodels","FAIRR")$FAIRproxy
  # Choose fixed tuning once on disjoint prior-predictive draws. The final
  # transition must not choose its step size using the current parameter state.
  candidates <- c(.025,.008,.002)
  max_depth <- 12L
  pilot <- do.call(rbind, lapply(1:2, function(S) {
    do.call(rbind,lapply(candidates,function(eps) {
      x <- parallel::mclapply(3000L + seq_len(64L), scalar_geweke_path,S=S,control=FALSE,
        model=model,step_size=eps,max_depth=max_depth,mc.cores=workers,mc.set.seed=FALSE)
      field <- function(key) vapply(x,"[[",numeric(1L),key)
      data.frame(sides=S,step_size=eps,steps=sum(field("steps")),divergences=sum(field("divergences")),
        depth_hits=sum(field("depth_hits")),average_acceptance=mean(field("acceptance")))
    }))
  }))
  write.csv(pilot,file.path(dir,"geweke_scalar_pilot.csv"),row.names=FALSE)
  acc <- records <- list()
  for (S in 1:2) for (ctrl in c(FALSE,TRUE)) {
    n <- tot[1L+as.integer(ctrl)]
    arm <- if(ctrl) "shifted" else "production"
    message("scalar ",S,"-sided ",arm,", ",n," independent paths")
    tune <- pilot[pilot$sides==S,]
    ok <- tune$divergences/tune$steps <= .025 & tune$average_acceptance>=.9
    eps <- if(any(ok)) max(tune$step_size[ok]) else min(candidates)
    x <- parallel::mclapply(7000L + seq_len(n),scalar_geweke_path,S=S,control=ctrl,model=model,
                            step_size=eps,max_depth=max_depth,mc.cores=workers,mc.set.seed=FALSE)
    if (any(!vapply(x,function(v)is.list(v) && length(v$after)>0L,logical(1)))) stop("Geweke path failed.")
    before <- do.call(rbind,lapply(x,"[[","before"))
    after <- do.call(rbind,lapply(x,"[[","after"))
    stopifnot(identical(dimnames(before),dimnames(after)),all(is.finite(c(before,after))))
    delta <- colMeans(after-before)
    se <- apply(after-before,2L,sd)/sqrt(n)
    key <- paste(S,arm)
    field <- function(tag) vapply(x,"[[",numeric(1L),tag)
    acc[[key]] <- data.frame(sides=S,proxies=S,arm,paths=n,step_size=eps,max_depth,moment=names(delta),before=colMeans(before),
             after=colMeans(after),difference=delta,mcse=se,
             p=2*pt(-abs(delta/se),n-1L),steps=sum(field("steps")),
             divergences=sum(field("divergences")),depth_hits=sum(field("depth_hits")),
             avg_acceptance=mean(field("acceptance")),row.names=NULL)
    records[[key]] <- list(before=before,after=after)
  }
  tab <- do.call(rbind,acc)
  tab$holm_p <- ave(tab$p,tab$arm,FUN=function(p) p.adjust(p,"holm"))
  write.csv(tab,file.path(dir,"geweke_scalar.csv"),row.names=FALSE)
  saveRDS(records,file.path(dir,"geweke_scalar_paths.rds"))
  print(with(tab,table(arm,rejected=holm_p<.05)))
}
if(sys.nframe()==0L) main(commandArgs(TRUE))
