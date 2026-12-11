large_metrics <- function(estimate,lo,hi,truth) {
  stopifnot(length(estimate)>0L, length(truth)==length(estimate),
            all(is.finite(c(estimate,lo,hi,truth))),all(lo<=hi))
  err <- estimate-truth
  data.frame(ordinates=length(err),bias=mean(err),mse=mean(err^2),
             coverage=mean(lo<=truth & truth<=hi),width=mean(hi-lo))
}

large_irfs <- function(fit,d,method) {
  units <- fit$irf$unit_response
  delta <- fit$irf$asymmetry
  expected <- dim(d$slopes)
  labels <- c(if(method=="oracle") "observed" else "target","latent1","latent2")
  stopifnot(identical(dim(units$mean),expected),
            identical(dimnames(units$mean)[[1L]],colnames(d$Y)),
            identical(dimnames(units$mean)[[2L]],labels))
  selected <- broad <- list()
  rows <- 3:d$p
  for(j in seq_along(labels)) for(h in 0:d$H) {
    for(kind in c("positive","negative","contrast")) {
      if(kind=="contrast") {
        truth <- d$slopes[,j,1L,h+1L]-d$slopes[,j,2L,h+1L]
        mu <- delta$mean[,j,h+1L]; lo <- delta$low90[,j,h+1L]; hi <- delta$high90[,j,h+1L]
      } else {
        s <- match(kind,c("positive","negative"))
        truth <- d$slopes[,j,s,h+1L]*if(s==1L) 1 else -1
        mu <- units$mean[,j,s,h+1L]; lo <- units$low[,j,s,h+1L]; hi <- units$high[,j,s,h+1L]
      }
      key <- data.frame(shock=c("target","latent1","latent2")[j],kind=kind,horizon=h)
      k <- length(broad)+1L
      broad[[k]] <- cbind(key,large_metrics(mu[rows],lo[rows],hi[rows],truth[rows]))
      ix <- 1:3
      selected[[k]] <- cbind(key[rep(1L,3L),,drop=FALSE],series=colnames(d$Y)[ix],
                              truth=truth[ix],estimate=mu[ix],low=lo[ix],high=hi[ix])
    }
  }
  do.call(rbind,broad) -> broad
  do.call(rbind,selected) -> selected
  list(panel_irf=broad,selected=selected)
}

large_target_draws <- function(fit,d,selected) {
  targets <- large_targets(d)
  chain_scores <- list()
  primary <- NULL
  for(i in seq_len(nrow(targets))) {
    tar <- targets[i,]
    k <- match(tar$series,colnames(d$Y))
    j <- match(tar$shock,c("target","latent1","latent2"))
    h <- tar$horizon
    chains <- lapply(fit$draws,function(z) {
      nd <- dim(z$a)[4L]
      load <- matrix(z$loadings[k,,],2L,nd)
      slopes <- vapply(1:2,function(s) {
        kernel <- if(h==0L && j>1L) matrix(z$impact[,j-1L,s,],2L,nd) else {
          z$a[,j,s,]*exp(-.5*((h-z$b[,j,s,])/z$c[,j,s,])^2)
        }
        colSums(load*kernel)
      },numeric(nd))
      cbind(positive=slopes[,1L],negative=-slopes[,2L],contrast=slopes[,1L]-slopes[,2L])
    })
    for(kind in c("positive","negative","contrast")) {
      tr <- do.call(cbind,lapply(chains,function(x) x[,kind]))
      scored <- selected[selected$series==tar$series & selected$shock==tar$shock &
                         selected$horizon==h & selected$kind==kind,]
      probs <- if(kind=="contrast") c(.05,.95) else c(.025,.975)
      stopifnot(nrow(scored)==1L, max(abs(c(mean(tr),quantile(tr,probs))-
                c(scored$estimate,scored$low,scored$high)))<1e-9)
      chain_scores[[length(chain_scores)+1L]] <- cbind(role=tar$role,scored,
        rhat=posterior::rhat(tr),ess_bulk=posterior::ess_bulk(tr),ess_tail=posterior::ess_tail(tr))
      if(tar$role=="primary" && kind=="contrast") primary <- tr
    }
  }
  list(targets=do.call(rbind,chain_scores),primary_draws=primary)
}

large_paths <- function(fit,d,method) {
  dates <- seq.int(d$H+1L,d$T)
  stopifnot(identical(fit$data$likelihood_rows,dates))
  path <- function(name,mu,truth,lo=NULL,hi=NULL,p=NULL) {
    stopifnot(length(mu)==length(dates),length(truth)==length(dates),
              is.null(p) || (length(p)==length(dates) && all(is.finite(p)) && all(p>=0 & p<=1)))
    known <- as.numeric(truth>0)
    data.frame(path=name,dates=length(truth),correlation=cor(mu,truth),mse=mean((mu-truth)^2),
      coverage=if(is.null(lo)) NA_real_ else mean(lo<=truth & truth<=hi),
      brier=if(is.null(p)) NA_real_ else mean((p-known)^2),
      accuracy=if(is.null(p)) NA_real_ else mean((p>=.5)==known))
  }
  scores <- list()
  truth <- d$target[dates]
  if(method=="oracle") scores$target <- path("target",truth,truth,p=truth>0) else {
    s <- fit$proxy$shock[dates,]
    scores$target <- path("target",s$mean,truth,s$low,s$high,s$prob_positive)
    raw <- d$m[dates,1L]
    scores$reading <- path("first_reading",raw,truth,p=raw>0)
  }
  for(j in 1:2) {
    f <- fit$factors
    u <- fit$innovations
    scores[[paste0("f",j)]] <- path(paste0("factor",j),f$mean[,j],d$F[dates,j],f$low[,j],f$high[,j])
    scores[[paste0("u",j)]] <- path(paste0("latent",j),u$mean[dates,j],d$background[dates,j],
                                u$low[dates,j],u$high[dates,j],u$prob_positive[dates,j])
  }
  do.call(rbind,scores)
}

large_score <- function(fit,d,method) {
  irf <- large_irfs(fit,d,method)
  targeted <- large_target_draws(fit,d,irf$selected)
  parameters <- list()
  for(j in 1:2) {
    L <- fit$loadings
    rows <- 3:d$p
    parameters[[j]] <- cbind(parameter=paste0("loading",j),
       large_metrics(L$mean[rows,j],L$low[rows,j],L$high[rows,j],d$L[rows,j]))
  }
  for(name in c("intercept","variance")) {
    s <- fit[[name]]
    v <- if(name=="intercept") d$alpha else d$noise_sd^2
    parameters[[name]] <- cbind(parameter=name,large_metrics(s$mean,s$low,s$high,v))
  }
  dg <- fit$diagnostics$summary
  summaries <- split(dg[c("rhat","ess_bulk","ess_tail")],dg$group)
  if(method!="oracle") {
    summaries$proxy <- fit$proxy$diagnostics[c("rhat","ess_bulk","ess_tail")]
    summaries$target_contrast <- fit$proxy$contrast_diagnostics[c("rhat","ess_bulk","ess_tail")]
  }
  diagnostics <- do.call(rbind,lapply(names(summaries),function(name) {
    z <- summaries[[name]]
    finite <- with(z,is.finite(rhat)&is.finite(ess_bulk)&is.finite(ess_tail))
    data.frame(group=name,terms=nrow(z),nonfinite=sum(!finite),
      passed=sum(finite & z$rhat<1.01 & z$ess_bulk>=400 & z$ess_tail>=400),
      median_rhat=if(any(finite)) median(z$rhat[finite]) else NA_real_,
      median_bulk=if(any(finite)) median(z$ess_bulk[finite]) else NA_real_)
  }))
  measurement <- if(method!="oracle") fit$proxy$measurement else NULL
  if(!is.null(measurement)) {
    measurement$truth <- c(reliability=.25,mean=0,scale=1,loading=.5,noise_sd=sqrt(.75))[measurement$parameter]
    stopifnot(!anyNA(measurement$truth))
  }
  c(irf,targeted,list(paths=large_paths(fit,d,method),parameters=do.call(rbind,parameters),
                      measurement=measurement,diagnostics=diagnostics))
}
