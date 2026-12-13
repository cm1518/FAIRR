# Two structural shocks, including the one measured directly or by proxies.
# Reuse the wide panel loadings and the two background curves, never its
# three-shock simulator. Column one is now the measured shock.
source("validation/large_panel_crc/design.R")
square_cells <- expand.grid(estimator=c("recursive","dense"),
  input=c("observed","two_weak"),truth=c("recursive","dense"),
  KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
square_cells$cell <- seq_len(nrow(square_cells))
square_arms <- data.frame(arm=c("baseline","column","transport","both"),
  column_update=c(FALSE,TRUE,FALSE,TRUE),transport_update=c(FALSE,FALSE,TRUE,TRUE))
square_targets <- data.frame(
  role=c("activity_target","price_target","activity_other","price_other",
         "activity_target_lag3","price_target_lag3"),
  series=rep(1:2,3L),shock=c(1L,1L,2L,2L,1L,1L),horizon=rep(c(0L,3L),c(4L,2L)))

square_kernel <- function(truth) {
  stopifnot(truth %in% square_cells$truth)
  x <- factor_mc_truth("asymmetric")$paths[,2:3,,1:9,drop=FALSE]
  dimnames(x)[[2]] <- c("target","latent1")
  x[,,1,1] <- rbind(c(1,if(truth=="dense") .48 else 0),c(-.25,.90))
  x[,,2,1] <- rbind(c(.65,if(truth=="dense") .32 else 0),c(-.15,1.15))
  x
}
square_seed <- function(stage,replication,cell=NULL) {
  stopifnot(stage %in% c("pilot","report"),replication %in% 1:9999)
  offset <- 1000000L*(stage=="pilot")
  if(is.null(cell)) return(as.integer(52100000L+offset+replication))
  stopifnot(cell %in% square_cells$cell)
  as.integer(71200000L+offset+replication*100L+cell*4L)
}

square_data <- function(truth,replication,stage="report",p=245L,T=271L) {
  H <- 8L
  stopifnot(p>=4L,T>H+4L)
  kernel <- square_kernel(truth)
  L <- large_loadings(p)
  alpha <- .15*sin(seq_len(p)/11)
  sd <- .55+.90*(seq_len(p)%%17L)/16
  sd[1:3] <- c(.55,.55,.65)
  seed <- square_seed(stage,replication)
  set.seed(seed)
  shocks <- matrix(rnorm((T+H)*2L),T+H,2L)
  readings <- matrix(rnorm(T*2L),T,2L)
  errors <- sweep(matrix(rnorm(T*p),T,p),2L,sd,"*")
  # The target is raw. Only the latent background shock is centered.
  half <- c(0,1/sqrt(2*pi))
  pos <- sweep(pmax(shocks,0),2L,half,"-")
  neg <- sweep(pmin(shocks,0),2L,half,"+")
  F <- matrix(0,T,2L)
  dates <- H+seq_len(T)
  for(h in 0:H) {
    F <- F+tcrossprod(pos[dates-h,],kernel[,,1,h+1L])+
           tcrossprod(neg[dates-h,],kernel[,,2,h+1L])
  }
  Y <- sweep(tcrossprod(F,L)+errors,2L,alpha,"+")
  dimnames(Y) <- list(sprintf("%dQ%d",1959L+(seq_len(T)-1L)%/%4L,
                              1L+(seq_len(T)-1L)%%4L),rownames(L))
  u <- shocks[dates,]
  m <- .5*u[,1]+sqrt(.75)*readings
  dimnames(m) <- list(rownames(Y),c("m1","m2"))
  slopes <- array(L %*% matrix(kernel,2L),dim=c(p,2L,2L,H+1L))
  list(Y=Y,shocks=u,F=F,m=m,kernel=kernel,slopes=slopes,data_seed=seed,H=H)
}

square_impact <- function(estimator) {
  if(estimator=="recursive") return("recursive")
  stopifnot(estimator=="dense")
  keys <- expand.grid(side=c("positive","negative"),
      entry=c("factor1:target","factor2:target","factor2:latent1"),stringsAsFactors=FALSE)
  signs <- setNames(rep(c(1,-1,1),each=2),paste(keys$entry,keys$side,sep=":"))
  FAIRR::fair_impact("dense",sign=signs)
}

square_trace <- function(x,probs) {
  q <- quantile(x,probs,names=FALSE)
  constant <- all(x==x[1])
  rhat <- bulk <- tail <- NA_real_
  if(!constant) {
    rhat <- posterior::rhat(x)
    bulk <- posterior::ess_bulk(x)
    tail <- posterior::ess_tail(x)
  }
  passed <- is.finite(rhat) && rhat<1.01 && is.finite(bulk) && bulk>=400 &&
            is.finite(tail) && tail>=400
  severe <- !is.finite(rhat) || rhat>=1.05 || !is.finite(bulk) || bulk<100 ||
            !is.finite(tail) || tail<100
  data.frame(estimate=mean(x),low=q[1],high=q[2],rhat,bulk,tail,constant,passed,severe)
}

square_response <- function(d,fit,input,estimator) {
  unit <- fit$irf$unit_response
  gap <- fit$irf$asymmetry
  labels <- c(if(input=="observed") "observed" else "target","latent1")
  stopifnot(identical(dimnames(unit$mean)[[2L]],labels),
            identical(dim(unit$mean),dim(d$slopes)),ncol(d$shocks)==2L,
            ncol(fit$innovations$mean)==1L)
  panel <- targets <- traces <- list()
  rows <- 3:ncol(d$Y)
  for(j in 1:2) for(h in 0:d$H) {
    k <- h+1L
    a <- which(square_targets$shock==j & square_targets$horizon==h)
    for(i in a) {
      rec <- square_targets[i,]
      tr <- lapply(fit$draws,function(z) {
        row <- rec$series
        b <- if(h==0L) z$full_impact[row,j,,] else
          z$a[row,j,,]*exp(-.5*((h-z$b[row,j,,])/z$c[row,j,,])^2)
        cbind(positive=b[1,],negative=-b[2,],contrast=b[1,]-b[2,])
      })
      traces[[rec$role]] <- simplify2array(tr)
    }
    for(kind in c("positive","negative","contrast")) {
      if(kind=="contrast") {
        truth <- d$slopes[,j,1,k]-d$slopes[,j,2,k]
        mu <- gap$mean[,j,k]; lo <- gap$low90[,j,k]; hi <- gap$high90[,j,k]
      } else {
        s <- match(kind,c("positive","negative"))
        truth <- d$slopes[,j,s,k]*c(1,-1)[s]
        mu <- unit$mean[,j,s,k]; lo <- unit$low[,j,s,k]; hi <- unit$high[,j,s,k]
      }
      err <- mu[rows]-truth[rows]
      panel[[length(panel)+1L]] <- data.frame(shock=j,horizon=h,kind,
        bias=mean(err),mse=mean(err^2),coverage=mean(lo[rows]<=truth[rows] & truth[rows]<=hi[rows]))
      for(i in a) {
        rec <- square_targets[i,]
        row <- rec$series
        trace <- traces[[rec$role]][,kind,]
        prob <- if(kind=="contrast") c(.05,.95) else c(.025,.975)
        s <- square_trace(trace,prob)
        stopifnot(max(abs(c(s$estimate,s$low,s$high)-c(mu[row],lo[row],hi[row])))<1e-8)
        fixed <- estimator=="recursive" && rec$role=="activity_other"
        if(fixed) stopifnot(all(trace==0))
        targets[[length(targets)+1L]] <- data.frame(rec,kind,truth=truth[row],fixed,s)
      }
    }
  }
  targets <- do.call(rbind,targets)
  targets$passed[targets$fixed] <- targets$severe[targets$fixed] <- NA
  list(targets=targets,traces=traces,panel=do.call(rbind,panel))
}

square_paths <- function(d,fit,input) {
  dates <- seq.int(d$H+1L,nrow(d$Y))
  stopifnot(identical(fit$data$likelihood_rows,dates))
  score <- function(path,mu,truth,lo,hi,p=NULL) {
    stopifnot(length(mu)==length(dates),length(truth)==length(mu))
    data.frame(path,correlation=cor(mu,truth),mse=mean((mu-truth)^2),
      coverage=mean(lo<=truth & truth<=hi),
      accuracy=if(is.null(p)) NA_real_ else mean((p>=.5)==(truth>0)),
      brier=if(is.null(p)) NA_real_ else mean((p-as.numeric(truth>0))^2))
  }
  f <- fit$factors
  paths <- lapply(1:2,function(i) score(paste0("factor",i),f$mean[,i],d$F[dates,i],f$low[,i],f$high[,i]))
  u <- fit$innovations
  paths[[3]] <- score("latent1",u$mean[dates,1],d$shocks[dates,2],
                      u$low[dates,1],u$high[dates,1],u$prob_positive[dates,1])
  if(input=="two_weak") {
    z <- fit$proxy$shock[dates,]
    paths[[4]] <- score("target",z$mean,d$shocks[dates,1],z$low,z$high,z$prob_positive)
  }
  do.call(rbind,paths)
}

square_primary <- function(x) x[x$kind=="contrast" & !x$fixed,]
