# Prior-predictive before/after tests. Run from the repository root.
source("validation/factor_fair/square/geweke.R")
source("paper/us_mixing/arms.R")

# Given Y and the observed target, initialize each heated state independently
# from prior * p(Y | state)^power. Absorb the variance normalization into the
# inverse gamma shape, then reject on the exponential factor (bounded by one).
# This makes the starting joint law exact even for the replica exchanges.
hot_draw <- function(d,prior,S,power) {
  repeat {
    x <- draw_state(prior,S)
    if (power==0) return(x)
    x$variance <- 1/rgamma(4,3+power*n/2,rate=2)
    err <- sweep(d$Y-tcrossprod(forward(x,d$z,S),x$loadings),2,x$alpha,"-")
    if (log(runif(1)) < -.5*power*sum(colSums(err^2)/x$variance)) return(x)
  }
}

trial <- function(id,prior,S,proxy,mode,control,arms,kernel) {
  d <- simulate_pair(id,prior,S,proxy)
  initial <- moments(d$state,d$F,d,S,mode)
  z <- if (proxy) numeric(T_obs) else d$z
  design <- d$proxy
  if (control) {
    if (proxy) design$m <- design$m[T_obs:1,] else z <- rev(z)
  }
  # The hot prior sampler conditions on a fixed observed history. Proxy
  # controls exercise every untempered move separately.
  powers <- c(1,.001,0)
  if (!proxy) d$state$replicas <- lapply(powers[-1],function(b) hot_draw(d,prior,S,b))
  vapply(arms,function(arm) {
    a <- options_us(arm)
    state <- d$state
    if (!a$tempered) state$replicas <- NULL
    set.seed(id+5000000L)
    fit <- kernel(d$Y,embed(z,H+1L),state$loadings,H,6L,0L,1L,S==1L,state,FALSE,
      proxy=design,impact_spec=prior$spec,joint_parameter=TRUE,square=TRUE,
      elliptical=a$elliptical,coupled=a$coupled,joint_shock=a$joint_shock,
      transport_update=a$transport_update,inverse_temperatures=if(a$tempered) powers else 1)
    final <- fit$final
    F <- forward(final,if(proxy) final$target else z,S)
    err <- max(abs(F-fit$final_factor))
    stopifnot(err<1e-9,all(fit$parameter_blocks$nonfinite==0),
              all(fit$transport_blocks$nonfinite==0),all(fit$shock_blocks$numerical_failures==0))
    if (control && !proxy) F <- forward(final,d$z,S)
    c(moments(final,F,d,S,mode)-initial,max_error=err)
  },c(initial,max_error=0))
}

cell_check <- function(i,row,workers,offset,kernel) {
  prior <- prior_spec(row$mode,row$S)
  ids <- 209000000L+offset+100000L*i+seq_len(row$paths)
  arms <- if(row$proxy) methods_us[2:6] else methods_us[-1]
  message(format(Sys.time())," ",row$mode," S=",row$S," proxy=",row$proxy,
          " control=",row$control," paths=",row$paths)
  pairs <- parallel::mclapply(ids,trial,prior=prior,S=row$S,proxy=row$proxy,mode=row$mode,
             control=row$control,arms=arms,kernel=kernel,mc.cores=workers,mc.set.seed=FALSE)
  stopifnot(all(vapply(pairs,is.matrix,logical(1))))
  values <- simplify2array(pairs)
  stopifnot(all(is.finite(values)),dim(values)[3]==row$paths)
  do.call(rbind,lapply(arms,function(arm) {
    x <- values[-dim(values)[1],arm,]
    mcse <- apply(x,1,sd)/sqrt(row$paths)
    delta <- rowMeans(x)
    stopifnot(all(mcse>0))
    data.frame(arm,mode=row$mode,S=row$S,proxy=row$proxy,control=row$control,
               paths=row$paths,seed_offset=offset,moment=rownames(x),
               delta,mcse,p=2*pt(-abs(delta/mcse),row$paths-1),row.names=NULL,
               max_factor_error=max(values["max_error",arm,]))
  }))
}

args <- commandArgs(TRUE)
workers <- if(length(args)) as.integer(args[1]) else 2L
out <- if(length(args)>1L) args[2] else "paper/us_mixing/results"
offset <- if(length(args)>2L) as.integer(args[3]) else 0L
dir.create(out,showWarnings=FALSE,recursive=TRUE)
kernel <- getFromNamespace("fair_factor_chain_cpp","FAIRR")
design <- expand.grid(mode="dense",S=1:2,proxy=c(FALSE,TRUE),
                      control=FALSE,paths=4096L,stringsAsFactors=FALSE)
design <- rbind(design,data.frame(mode="orientation",S=2L,proxy=c(FALSE,TRUE),
                                  control=FALSE,paths=4096L),
                data.frame(mode="dense",S=2L,proxy=c(FALSE,TRUE),control=TRUE,paths=512L))
tab <- do.call(rbind,lapply(seq_len(nrow(design)),function(i)
  cell_check(i,design[i,],workers,offset,kernel)))
tab$holm_p <- ave(tab$p,tab$control,FUN=function(p) p.adjust(p,"holm"))
write.csv(tab,file.path(out,"geweke.csv"),row.names=FALSE)
print(with(tab,table(arm,control,reject=holm_p<.05)))
stopifnot(all(is.finite(tab$holm_p)),all(tab$holm_p[!tab$control]>=.05),
          all(with(subset(tab,control),tapply(holm_p<.05,interaction(arm,proxy,drop=TRUE),any))))
