# Fit and score the actual public interfaces. Raw posterior draws are discarded
# after checking the reported ordinates and computing chain diagnostics.
source("validation/proxy_fair/mc_design.R")

proxy_mc_fit <- function(sample, family, method, seed, iter, warmup, thin) {
  reading <- proxy_mc_reads(sample,method)
  set.seed(seed)
  if (family=='factor') {
    return(FAIRR::factorfair(sample$panel,reading,r=1L,anchors='series01',H=sample$H,asym=TRUE,
      chains=4L,cores=1L,iter=iter,warmup=warmup,thin=thin,seed=seed,keep_draws=TRUE,impact="legacy"))
  }
  stopifnot(warmup==floor(iter/2),thin==1L)
  tolerance <- if(inherits(reading,'fair_proxy')) .95 else .90
  args <- list(Y=sample$scalar,Z=reading,H=sample$H,K=1L,asym=TRUE,priorvec=c(.6,2.5,1.2),
               sdpar=1.5,iter=iter,chains=4L,cores=1L,adapt_delta=tolerance,max_treedepth=12L,timeout=900)
  if ('keep_draws' %in% names(formals(FAIRR::exofair))) {
    return(do.call(FAIRR::exofair,c(args,list(keep_draws=TRUE))))
  }
  # Reproduce the unchanged exact-shock controls on the pre-extension build,
  # whose public return contains chain summaries only. Capture the Stan object
  # from that call's completion message as in validation/corrected/mc_joint.R.
  stopifnot(method %in% c('oracle','naive_strong','naive_weak'))
  stan_fit <- NULL
  fit <- withCallingHandlers(do.call(FAIRR::exofair,args),message=function(m) {
    if(startsWith(conditionMessage(m),'Estimation completed in ')) {
      id <- which(vapply(seq_len(sys.nframe()),function(k) identical(sys.function(k),FAIRR::exofair),logical(1)))
      stan_fit <<- get('fit',sys.frame(tail(id,1)))
    }
  })
  if (is.null(stan_fit)) stop('Missing chain-level draws from exact scalar fit.')
  fit$draws <- rstan::extract(stan_fit,pars='psi',permuted=FALSE,inc_warmup=FALSE)
  fit
}

proxy_mc_trace <- function(fit,family,series,h) {
  if (family=='scalar') {
    get_side <- function(s) {
      trace <- fit$draws[,,sprintf('psi[%d,%d]',s,h+1L),drop=FALSE]
      matrix(trace,nrow=dim(trace)[1L],ncol=dim(trace)[2L])
    }
    pos <- get_side(1L)
    neg <- get_side(2L)
  } else {
    side <- function(d,s) {
      load <- d$loadings[series,1L,]
      load*d$a[1L,1L,s,]*exp(-.5*((h-d$b[1L,1L,s,])/d$c[1L,1L,s,])^2)
    }
    pos <- do.call(cbind,lapply(fit$draws,side,s=1L))
    neg <- do.call(cbind,lapply(fit$draws,side,s=2L))
  }
  list(positive=pos,negative=-neg,contrast=pos-neg)
}
proxy_mc_trace_diagnostics <- function(x) {
  data.frame(rhat=posterior::rhat(x),ess_bulk=posterior::ess_bulk(x),ess_tail=posterior::ess_tail(x))
}

proxy_mc_score <- function(fit,sample,family,method) {
  h <- 0:sample$H
  series <- if(family=='scalar') 'Y' else colnames(sample$panel)
  factor_loading <- if(family=='scalar') 1 else sample$loadings
  proxy <- !method %in% c('oracle','naive_strong','naive_weak')
  field <- if(family=='factor') dimnames(fit$irf$unit_response$mean)[[2L]][1L]
  if(family=='factor') stopifnot(field==if(proxy) 'target' else 'observed')
  units <- c('positive','negative','contrast')
  get_summary <- function(i,stat) {
    if (family=='scalar') {
      values <- if(stat=='contrast') fit$fair$asymmetry$psi else fit$fair[[stat]]$unit_response
      center <- as.numeric(values$mean)
      if(stat=='contrast' && is.null(values$low90)) {
        z <- vapply(h,function(k) {
          tr <- proxy_mc_trace(fit,'scalar','Y',k)$contrast
          unname(quantile(tr,c(.05,.95)))
        },numeric(2))
        return(data.frame(estimate=center,low=z[1,],high=z[2,]))
      }
      bounds <- if(stat=='contrast') c('low90','high90') else c('low','high')
      data.frame(estimate=center,low=as.numeric(values[[bounds[1]]]),high=as.numeric(values[[bounds[2]]]))
    } else {
      if(stat=='contrast') {
        v <- fit$irf$asymmetry
        return(data.frame(estimate=v$mean[i,field,],low=v$low90[i,field,],high=v$high90[i,field,],row.names=NULL))
      }
      v <- fit$irf$unit_response
      data.frame(estimate=v$mean[i,field,stat,],low=v$low[i,field,stat,],high=v$high[i,field,stat,],row.names=NULL)
    }
  }
  estimates <- do.call(rbind,lapply(seq_along(series),function(i) {
    do.call(rbind,lapply(units,function(stat) {
      s <- get_summary(i,stat)
      stopifnot(nrow(s)==length(h), all(is.finite(as.matrix(s))), all(s$low<=s$high))
      cbind(data.frame(series=series[i],horizon=h,quantity=stat,truth=factor_loading[i]*sample[[stat]]),s)
    }))
  }))
  primary <- proxy_mc_trace(fit,family,series[1L],proxy_mc_primary_h)
  # Refer to the first measurement by explicitly matching the requested name.
  exact <- estimates[estimates$series==series[1L] & estimates$horizon==proxy_mc_primary_h,]
  means <- vapply(primary,mean,numeric(1))
  stopifnot(max(abs(means[exact$quantity]-exact$estimate))<1e-9)
  mixing <- do.call(rbind,lapply(names(primary),function(q) {
    cbind(quantity=q,proxy_mc_trace_diagnostics(primary[[q]]))
  }))
  if(proxy) {
    dg <- fit$proxy$contrast_diagnostics
    used <- dg[dg$series==series[1] & dg$horizon==proxy_mc_primary_h,]
    ref <- mixing[mixing$quantity=='contrast',c('rhat','ess_bulk','ess_tail')]
    stopifnot(nrow(used)==1L,isTRUE(all.equal(as.numeric(used[1,names(ref)]),as.numeric(ref[1,]),tolerance=1e-8)))
    other <- fit$proxy$diagnostics
  } else other <- NULL
  if(family=='factor') other <- rbind(other[,c('rhat','ess_bulk','ess_tail'),drop=FALSE],fit$diagnostics$summary[,c('rhat','ess_bulk','ess_tail')])
  full <- if(is.null(other)||!nrow(other)) NULL else data.frame(terms=nrow(other),
    nonfinite=sum(!is.finite(other$rhat)|!is.finite(other$ess_bulk)|!is.finite(other$ess_tail)),
    max_rhat=max(other$rhat,na.rm=TRUE),min_bulk=min(other$ess_bulk,na.rm=TRUE),min_tail=min(other$ess_tail,na.rm=TRUE))
  rows <- seq.int(sample$H+1L,sample$T)
  true <- sample$target[rows]
  positive <- as.integer(true>0)
  meas <- moments <- NULL
  if (proxy) {
    path <- fit$proxy$shock
    stopifnot(nrow(path)==sample$T)
    est <- path$mean[rows]
    prob <- path$prob_positive[rows]
    coverage <- mean(path$low[rows]<=true & path$high[rows]>=true)
    meas <- fit$proxy$measurement
    rho <- if(grepl('strong',method)) .75 else .25
    meas$truth <- c(reliability=rho,mean=0,scale=1,loading=sqrt(rho),noise_sd=sqrt(1-rho))[meas$parameter]
    stopifnot(!anyNA(meas$truth))
    if(startsWith(method,'two_')) {
      moments <- fit$proxy$moment
      ix <- match(moments$series,series)
      stopifnot(!anyNA(ix),all(moments$horizon %in% h))
      moments$truth <- factor_loading[ix]*sample$contrast[moments$horizon+1L]
    }
  } else {
    est <- proxy_mc_reads(sample,method)[rows]
    prob <- as.numeric(est>0)
    coverage <- NA_real_
  }
  stopifnot(length(prob)==length(rows),all(is.finite(prob)),all(prob>=0 & prob<=1))
  paths <- data.frame(dates=length(rows),correlation=cor(true,est),mse=mean((est-true)^2),
     sign_accuracy=mean((prob>=.5)==positive),brier=mean((prob-positive)^2),coverage=coverage)
  bin <- pmin(9L,floor(10*prob))
  calibration <- do.call(rbind,lapply(sort(unique(bin)),function(b){
    pick <- bin==b
    data.frame(bin=b,n=sum(pick),sum_probability=sum(prob[pick]),positive=sum(positive[pick]))
  }))
  hmc <- if(proxy && family=='scalar') fit$proxy$sampler_diagnostics
  if(!is.null(hmc)) stopifnot(nrow(hmc)==4L,all(hmc$divergences>=0),all(hmc$treedepth_hits>=0))
  list(irfs=estimates,mixing=mixing,full=full,hmc=hmc,paths=paths,calibration=calibration,
       measurement=meas,moments=moments)
}
