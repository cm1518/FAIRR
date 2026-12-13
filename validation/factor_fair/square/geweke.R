# Rscript --vanilla validation/factor_fair/square/geweke.R [workers] [out] [seed offset]
# Test the joint distribution by independent before/after pairs. Each arm
# starts at the same exact prior draw and uses the same simulated data.
arms <- c("baseline","column","transport","both")
H <- 2L
n <- 10L
T_obs <- n+H

# The priors below have dependence across factors, shocks and (if present)
# signs. Sample by rejection, independently checking every mixed determinant.
prior_spec <- function(mode,S) {
  fixed <- matrix(NA_real_,2,2*S)
  signs <- matrix(0,2,2*S)
  if (mode!="orientation") {
    signs[,seq(1,2*S,by=2)] <- c(1,-1)
    signs[2,seq(2,2*S,by=2)] <- 1
    mu <- matrix(c(.9,-.38,.25,.81),2,2*S)
    if (mode=="recursive") fixed[1,seq(2,2*S,by=2)] <- 0
  } else {
    # Both determinant orientations have substantial prior probability.
    mu <- matrix(c(.3,-.1,.4,.2),2,2*S)
  }
  free <- is.na(fixed)
  k <- sum(free)
  covariance <- .25*(.78*diag(k)+.22)
  spec <- list(square=TRUE,mode=if (mode=="orientation") "dense" else mode,
               fixed=fixed,sign=signs,mean=as.numeric(mu[free]),
               precision=solve(covariance))
  list(spec=spec,root=t(chol(covariance)))
}

determinants <- function(G,B) {
  outer(G[1,],B[2,])-outer(G[2,],B[1,])
}
draw_state <- function(prior,S) {
  spec <- prior$spec
  full <- spec$fixed
  free <- is.na(full)
  signed <- spec$sign!=0
  repeat {
    full[free] <- spec$mean+drop(prior$root %*% rnorm(sum(free)))
    if (any(full[signed]*spec$sign[signed]<=0)) next
    G <- full[,seq(1,2*S,by=2),drop=FALSE]
    B <- full[,seq(2,2*S,by=2),drop=FALSE]
    dets <- determinants(G,B)
    if (all(dets>0) || all(dets<0)) break
  }
  dims <- c(2L,2L,S)
  list(alpha=rnorm(4,sd=5),variance=1/rgamma(4,3,rate=2),
       loadings=rbind(diag(2),matrix(rnorm(4),2)),
       u=matrix(rnorm(T_obs),T_obs,1L),
       impact=array(B,c(2L,1L,S)),target_impact=G,
       a=array(rnorm(4*S),dims),b=array(rnorm(4*S,H/2,max(1,H/3)),dims),
       c=array(rlnorm(4*S,log(max(1,H/4)),.55),dims))
}

# Direct forward convolution, using the raw target and centered background.
# F is evaluated at H+1,...,T, including all presample lag contributions.
forward <- function(state,z,S) {
  x <- cbind(z,state$u)
  out <- matrix(0,n,2L)
  for (s in seq_len(S)) {
    U <- if (S==1L) x else if (s==1L) pmax(x,0) else pmin(x,0)
    if (S==2L) U[,2] <- U[,2]-(if (s==1L) 1 else -1)/sqrt(2*pi)
    impact <- cbind(state$target_impact[,s],state$impact[,1,s])
    out <- out+tcrossprod(U[H+seq_len(n),],impact)
    for (h in seq_len(H)) {
      curve <- state$a[,,s]*exp(-.5*((h-state$b[,,s])/state$c[,,s])^2)
      out <- out+tcrossprod(U[H+seq_len(n)-h,],curve)
    }
  }
  out
}

simulate_pair <- function(id,prior,S,proxy) {
  set.seed(id)
  st <- draw_state(prior,S)
  z <- rnorm(T_obs)
  F <- forward(st,z,S)
  Y <- sweep(tcrossprod(F,st$loadings),2,st$alpha,"+")+
       sweep(matrix(rnorm(n*4),n),2,sqrt(st$variance),"*")
  readings <- NULL
  if (proxy) {
    # Unknown reliability with prior mean .25, two opposite proxy directions,
    # intermittent observations and one date with no readings.
    st$target <- z
    st$proxy_rho <- rbeta(2,1,3)
    st$proxy_omega <- exp(rnorm(2))
    st$proxy_mean <- rnorm(2,sd=2)
    dir <- c(1,-1)
    signal <- outer(z,dir*st$proxy_omega*sqrt(st$proxy_rho))
    noise <- sweep(matrix(rnorm(T_obs*2),T_obs),2,
                   st$proxy_omega*sqrt(1-st$proxy_rho),"*")
    m <- sweep(signal+noise,2,st$proxy_mean,"+")
    m[c(1,7),1] <- m[c(7,T_obs),2] <- NA_real_
    readings <- list(m=m,direction=dir,reliability=rep(NA_real_,2),
                     reliability_prior=rbind(c(1,3),c(1,3)))
  }
  list(state=st,z=z,F=F,Y=Y,proxy=readings)
}

moments <- function(st,F,d,S,mode) {
  z <- if (is.null(d$proxy)) d$z else st$target
  u <- st$u[,1]
  G <- st$target_impact
  B <- matrix(st$impact,2,S)
  dets <- determinants(G,B)
  stopifnot(all(dets>0) || all(dets<0))
  resid <- sweep(d$Y-sweep(tcrossprod(F,st$loadings),2,st$alpha,"+"),
                 2,sqrt(st$variance),"/")
  x <- c(target=G[1,1],price_target=G[2,S],own=B[2,1],across_columns=G[1,1]*B[2,S],
         same_column=G[1,1]*G[2,S],a=st$a[1,1,1],b=st$b[1,2,S]-H/2,
         log_c=log(st$c[2,2,1]),slope_amplitude=G[1,1]*st$a[1,1,1],
         slope_center=G[2,S]*(st$b[1,1,S]-H/2),
         own_width=B[2,1]*log(st$c[2,2,1]),amplitudes=st$a[1,1,1]*st$a[2,1,S],
         intercept=st$alpha[3]/5,loading=st$loadings[4,2],log_variance=log(st$variance[3]),
         presample=u[1],last=u[T_obs],initial_pair=u[H]*u[H+1],pair=mean(z*u),
         shock_impact=u[4]*B[2,1],shock_shape=u[7]*st$a[1,2,S],
         target_score=G[1,1]*tanh(sum(resid[,1]*z[-seq_len(H)])/sqrt(n)),
         activity=F[2,1])
  if (mode!="recursive") x <- c(x,cross=B[1,S],cross_own=B[1,S]*B[2,1],
                                 cross_shock=B[1,S]*u[5])
  if (S==2L) {
    gap <- G[,1]-G[,2]
    x <- c(x,activity_gap=gap[1],price_gap=gap[2],own_gap=B[2,1]-B[2,2],
           paired_gap=gap[1]*(st$a[2,1,1]-st$a[2,1,2]))
    if (mode!="recursive") x <- c(x,cross_gap=B[1,1]-B[1,2],
       gaps=(B[1,1]-B[1,2])*gap[2],gap_u=(B[1,1]-B[1,2])*mean(abs(u)))
  }
  extra <- c(energy=pchisq(sum(resid^2),length(resid)),
             presample_positive=as.numeric(u[1]>0),sign_change=mean(diff(sign(u))!=0),
             sign_pair=mean(sign(u)==sign(z)))
  if (mode=="orientation") extra <- c(extra,orientation=sign(dets[1,1]))
  if (!is.null(d$proxy)) {
    pred <- outer(z,d$proxy$direction*st$proxy_omega*sqrt(st$proxy_rho))
    err <- sweep(d$proxy$m-sweep(pred,2,st$proxy_mean,"+"),2,
                 st$proxy_omega*sqrt(1-st$proxy_rho),"/")
    x <- c(x,rho1=st$proxy_rho[1],rho2=st$proxy_rho[2],mean=st$proxy_mean[1]/2,
           log_omega=log(st$proxy_omega[2]),reliability_impact=st$proxy_rho[1]*G[1,1],
           missing_target=z[7],missing_neighbor=z[7]*z[8],target_impact=z[5]*G[1,1])
    extra <- c(extra,proxy_energy=pchisq(sum(err^2,na.rm=TRUE),sum(is.finite(err))),
               reading_sign=sign(z[6])*tanh(d$proxy$m[6,1]))
  }
  w <- tanh(x)
  c(extra,w,setNames(w^2,paste0(names(w),"_sq")))
}

one_pair <- function(id,prior,S,proxy,mode,control,kernel) {
  d <- simulate_pair(id,prior,S,proxy)
  initial <- moments(d$state,d$F,d,S,mode)
  z <- if (proxy) numeric(T_obs) else d$z
  design <- d$proxy
  if (control) {
    # Only the likelihood sees the wrongly aligned data. Score against the
    # actual dates to verify the test can detect a deliberate timing mistake.
    if (proxy) design$m <- design$m[T_obs:1,] else z <- rev(z)
  }
  vapply(arms,function(arm) {
    set.seed(id+5000000L)
    ans <- kernel(d$Y,embed(z,H+1L),d$state$loadings,H,6L,0L,1L,S==1L,d$state,FALSE,
                  proxy=design,impact_spec=prior$spec,joint_parameter=TRUE,
                  square=TRUE,column_update=arm %in% c("column","both"),
                  transport_update=arm %in% c("transport","both"))
    final <- ans$final
    F <- forward(final,if (proxy) final$target else z,S)
    err <- max(abs(F-ans$final_factor))
    stopifnot(err<1e-9)
    if (control && !proxy) F <- forward(final,d$z,S)
    stats <- function(name) {
      x <- ans[[name]]
      if (is.null(x)) return(0)
      stopifnot(all(x$nonfinite==0))
      sum(x$accepted)
    }
    c(moments(final,F,d,S,mode)-initial,max_error=err,
      columns=stats("column_blocks"),transports=stats("transport_blocks"))
  },c(initial,max_error=0,columns=0,transports=0))
}

experiment <- function(cell,mode,S,proxy,control,paths,workers,offset,kernel) {
  prior <- prior_spec(mode,S)
  ids <- 143000000L+offset+100000L*cell+seq_len(paths)
  message(format(Sys.time()),"  ",mode," S=",S," proxy=",proxy,
          " control=",control," paths=",paths)
  pairs <- parallel::mclapply(ids,one_pair,prior=prior,S=S,proxy=proxy,mode=mode,
             control=control,kernel=kernel,mc.cores=workers,mc.set.seed=FALSE)
  stopifnot(all(vapply(pairs,is.matrix,logical(1))))
  values <- simplify2array(pairs)
  stopifnot(all(is.finite(values)),dim(values)[3]==paths)
  do.call(rbind,lapply(arms,function(arm) {
    d <- values[seq_len(dim(values)[1]-3L),arm,]
    mcse <- apply(d,1,sd)/sqrt(paths)
    delta <- rowMeans(d)
    columns <- sum(values["columns",arm,])
    transports <- sum(values["transports",arm,])
    stopifnot(all(mcse>0), (columns>0)==(arm %in% c("column","both")),
              (transports>0)==(arm %in% c("transport","both")))
    data.frame(arm,mode,S,proxy,control,paths,seed_offset=offset,moment=rownames(d),
      delta,mcse,p=2*pt(-abs(delta/mcse),paths-1),row.names=NULL,
      max_factor_error=max(values["max_error",arm,]),columns,transports)
  }))
}

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  workers <- if (length(args)) as.integer(args[1]) else 2L
  out <- if (length(args)>1L) args[2] else "validation/factor_fair/square/results"
  offset <- if (length(args)>2L) as.integer(args[3]) else 0L
  stopifnot(workers>0L,offset>=0L,offset<1e9)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  kernel <- getFromNamespace("fair_factor_chain_cpp","FAIRR")
  design <- expand.grid(mode=c("recursive","dense"),S=1:2,proxy=c(FALSE,TRUE),
                        control=FALSE,paths=4096L,stringsAsFactors=FALSE)
  design <- rbind(design,data.frame(mode="orientation",S=2L,proxy=TRUE,control=FALSE,paths=2048L),
                  data.frame(mode="dense",S=2L,proxy=c(FALSE,TRUE),control=TRUE,paths=512L))
  tab <- do.call(rbind,lapply(seq_len(nrow(design)),function(i) {
    row <- design[i,]
    experiment(i,row$mode,row$S,row$proxy,row$control,row$paths,workers,offset,kernel)
  }))
  # One family across all four arms and designs for the actual tests, and
  # one separate family across arms and designs for the timing controls.
  tab$holm_p <- ave(tab$p,tab$control,FUN=function(p) p.adjust(p,"holm"))
  write.csv(tab,file.path(out,"geweke.csv"),row.names=FALSE)
  print(with(tab,table(arm,control,reject=holm_p<.05)))
  stopifnot(all(is.finite(tab$holm_p)),
            all(with(subset(tab,control),tapply(holm_p<.05,list(arm,proxy),any))))
}
