# Rscript --vanilla validation/factor_fair/geweke.R [workers] [output_directory]
# Joint-distribution test at fixed design and fixed proper priors.
factors_prior <- function(n, p, r, H, S) {
  z <- c(r, r + 1L, S)
  L <- rbind(diag(r), matrix(rnorm((p-r)*r), p-r, r))
  impact <- array(0, c(r,r,S))
  for (s in seq_len(S)) {
    m <- matrix(0,r,r)
    m[lower.tri(m, diag = TRUE)] <- rnorm(r*(r+1)/2)
    diag(m) <- abs(diag(m))
    impact[,,s] <- m
  }
  list(alpha=rnorm(p,0,5), variance=1/rgamma(p,3,rate=2), loadings=L,
       u=matrix(rnorm((n+H)*r),n+H,r), impact=impact,
       a=array(rnorm(prod(z)),z), b=array(rnorm(prod(z),H/2,max(1,H/3)),z),
       c=array(rlnorm(prod(z),log(max(1,H/4)),.55),z))
}

# Accumulate individual shocks forward in time. This reference uses ratios of
# Gaussian densities and raw shock dates, independent of the C++ lag matrices.
reference_factor <- function(z, state, H) {
  n <- length(z)-H
  r <- ncol(state$u)
  S <- dim(state$a)[3L]
  F <- matrix(0,n,r)
  for (j in 0:r) for (s in seq_len(S)) {
    raw <- if (j==0L) z else state$u[,j]
    v <- if (S==1L) raw else if (s==1L) pmax(raw,0) else pmin(raw,0)
    if (S==2L && j>0L) v <- v - (if(s==1L) 1 else -1)/sqrt(2*pi)
    for (k in seq_len(r)) {
      b <- state$b[k,j+1L,s]
      width <- state$c[k,j+1L,s]
      psi <- state$a[k,j+1L,s] * exp(dnorm(0:H,b,width,log=TRUE)-dnorm(b,b,width,log=TRUE))
      if (j>0L) psi[1L] <- state$impact[k,j,s]
      if (j==0L && !is.null(state$target_impact)) psi[1L] <- state$target_impact[k,s]
      F[,k] <- F[,k] + as.numeric(tail(stats::filter(v, psi, sides=1),n))
    }
  }
  F
}

reference_panel <- function(z, state, H) {
  sweep(tcrossprod(reference_factor(z,state,H),state$loadings),2,state$alpha,"+")
}

factor_moments <- function(Y,z,H,st) {
  S <- dim(st$a)[3]
  pred <- reference_panel(z,st,H)
  res <- sweep(Y-pred,2,sqrt(st$variance),"/")
  v <- c(intercept=st$alpha[1]/5, log_variance=log(st$variance[2]), loading=st$loadings[3,1],
         shock=st$u[H+2,1], presample=st$u[1,2], own_impact=st$impact[1,1,1],
         cross_impact=st$impact[2,1,1], observed_a=st$a[1,1,1], latent_a=st$a[2,2,S],
         center=st$b[1,2,S], log_width=log(st$c[2,1,S]))
  if (S==2) v <- c(v, impact_gap=st$impact[1,1,1]-st$impact[1,1,2],
       asym_cross=st$a[1,1,1]*st$a[1,1,2], negative_shock=as.numeric(st$u[H+3,2]<0))
  x <- tanh(v)
  # The energy CDF is uniform at the data-generating state. The observed
  # shock score also tests the relationship between the state and the data.
  z0 <- tail(z,nrow(Y))
  c(x,setNames(x^2,paste0(names(x),"_sq")),
    noise_energy=pchisq(sum(res^2),length(res)),
    observed_score=tanh(sum(res[,1]*z0)/sqrt(sum(z0^2)))*tanh(st$a[1,1,1]))
}

one_path <- function(index, S, shifted, z, H,
                     kernel=getFromNamespace("fair_factor_chain_cpp","FAIRR")) {
  set.seed(700000L + 100000L*S + 20000L*shifted + index)
  n <- length(z)-H
  theta <- factors_prior(n,4L,2L,H,S)
  mean <- reference_panel(z,theta,H)
  Y <- mean+sweep(matrix(rnorm(length(mean)),n,ncol(mean)),2,sqrt(theta$variance),"*")
  # Positive control deliberately misdates the observed shock in the fit.
  fitted_z <- if (shifted) c(0,head(z,-1L)) else z
  fit <- kernel(Y, embed(fitted_z,H+1L),theta$loadings,H,4L,0L,1L,S==1L,theta,FALSE)
  cbind(before=factor_moments(Y,z,H,theta),after=factor_moments(Y,z,H,fit$final))
}

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  workers <- if(length(args)) as.integer(args[1]) else 2L
  out <- if(length(args)>1) args[2] else "validation/factor_fair/results"
  dir.create(out,showWarnings=FALSE,recursive=TRUE)
  set.seed(98321)
  H <- 3L
  z <- rnorm(15L)
  results <- list()
  records <- list()
  for (S in 1:2) for (ctrl in c(FALSE,TRUE)) {
    npaths <- if (ctrl) 256L else 1024L
    paths <- parallel::mclapply(seq_len(npaths),one_path,S=S,shifted=ctrl,z=z,H=H,
       mc.cores=workers,mc.set.seed=FALSE)
    arr <- simplify2array(paths)
    stopifnot(length(dim(arr))==3L,dim(arr)[3]==npaths,all(is.finite(arr)))
    key <- paste(S,ctrl)
    records[[key]] <- arr
    d <- arr[,"after",]-arr[,"before",]
    mcse <- apply(d,1,sd)/sqrt(npaths)
    delta <- rowMeans(d)
    pval <- 2*pt(-abs(delta/mcse),df=npaths-1)
    results[[key]] <- data.frame(sides=S,arm=if (ctrl) "shifted" else "production",
      moment=rownames(d),paths=npaths,prior_mean=rowMeans(arr[,"before",]),
      posterior_update_mean=rowMeans(arr[,"after",]),difference=delta,mcse,p=pval,
      row.names=NULL)
  }
  tab <- do.call(rbind,results)
  tab$holm_p <- ave(tab$p,tab$arm,FUN=function(p)p.adjust(p,"holm"))
  write.csv(tab,file.path(out,"geweke.csv"),row.names=FALSE)
  saveRDS(list(paths=records,z=z,H=H),file.path(out,"geweke_paths.rds"))
  print(with(tab,table(arm,reject=holm_p<.05)))
}
