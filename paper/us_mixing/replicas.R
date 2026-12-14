# From the repository root. Exact independent draws at every power, including
# two simultaneous instruments of unknown reliability. A single panel date
# keeps overlap high enough to test cold-hot-cold travel in short runs.
source("validation/factor_fair/square/geweke.R")
args <- commandArgs(TRUE)
workers <- if(length(args)) as.integer(args[1]) else 2L
out <- if(length(args)>1L) args[2] else "paper/us_mixing/results"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
kernel <- getFromNamespace("fair_factor_chain_cpp","FAIRR")
H <- 3L
n <- 1L
T_obs <- 4L
powers <- c(1,.35,.10,.025,0)
prior <- prior_spec("orientation",2L)
Y <- matrix(c(1,-.5),1L)
observed <- c(-.8,.4,.3,1.2)
M <- rbind(c(-1,1),c(NA,NA),c(0,-1),c(1,0))
design <- list(m=M,direction=c(1,-1),reliability=rep(NA_real_,2),
               reliability_prior=rbind(c(1,3),c(1,3)))
dates <- which(complete.cases(M))
k <- length(dates)
C <- crossprod(M[dates,])
stopifnot(all(colSums(M[dates,])==0),det(C)>0)
log_bound <- -(k-1)*(log(det(C/(k-1)))+2)/2-log(4)

# Marginalize the target innovations, then integrate out the two proxy means.
# For centered readings, the density has kernel
# |V|^(-(k-1)/2) exp(-tr(C V^-1)/2) |4I+V/k|^(-1/2).
# Its first two terms are maximized by V=C/(k-1). The last is at most 1/4.
proxy_start <- function() {
  repeat {
    w <- exp(rnorm(2))
    rho <- rbeta(2,1,3)
    v <- diag(w^2)
    v[1,2] <- v[2,1] <- -prod(w)*sqrt(prod(rho))
    precision <- solve(v)
    log_p <- -(k-1)*log(det(v))/2-sum(C*precision)/2-log(det(diag(4,2)+v/k))/2
    stopifnot(log_p<=log_bound+1e-12)
    if(log(runif(1))<log_p-log_bound) break
  }
  mu <- drop(backsolve(chol(diag(.25,2)+k*precision),rnorm(2)))
  # Conditional on omega, rho and the means, (z,m) is joint Gaussian.
  slope <- w*design$direction*sqrt(rho)
  u <- rnorm(T_obs)
  ab <- drop(precision%*%slope)
  u[dates] <- drop(sweep(M[dates,],2,mu,"-")%*%ab)+sqrt(1-sum(ab*slope))*u[dates]
  list(target=u,proxy_rho=rho,proxy_mean=mu,proxy_omega=w)
}

# One likelihood date, two anchored series. Sum the lag and impact terms
# directly. Signed background inputs are centered.
factor_one <- function(x,z) {
  f <- numeric(2)
  for(j in 1:2) for(s in 1:2) {
    v <- rev(if(j==1) z else x$u[,1])
    v <- if(s==1) pmax(v,0) else pmin(v,0)
    if(j==2) v <- v-c(1,-1)[s]/sqrt(2*pi)
    impact <- if(j==1) x$target_impact[,s] else x$impact[,1,s]
    f <- f+v[1]*impact
    for(h in seq_len(H)) f <- f+v[h+1]*x$a[,j,s]*exp(-.5*((h-x$b[,j,s])/x$c[,j,s])^2)
  }
  f
}

# Integrate the intercept with variance 25. At b>0 the remaining likelihood
# for each series is v^((1-b)/2)/sqrt(v+25b) exp(-b(y-f)^2/(2(v+25b))).
# Absorb the power of v into the inverse gamma and bound the rest by 1/sqrt(25b).
independent <- function(b,proxy) {
  repeat {
    x <- draw_state(prior,2L)
    x$loadings <- diag(2)
    if(proxy) x <- c(x,proxy_start())
    z <- if(proxy) x$target else observed
    x$variance <- 1/rgamma(2,if(b>0) 3+(b-1)/2 else 3,rate=2)
    v <- x$variance
    resid <- c(Y)-factor_one(x,z)
    if(b==0 || log(runif(1))< -.5*sum(log1p(v/(25*b))+b*resid^2/(v+25*b))) break
  }
  prec <- .04+b/v
  x$alpha <- b*resid/(v*prec)+rnorm(2)/sqrt(prec)
  x
}

statistics <- function(x,proxy) {
  z <- if(proxy) x$target else observed
  f <- factor_one(x,z)
  u <- x$u[,1]
  slope <- x$target_impact[1,1]
  orient <- sign(det(cbind(x$target_impact[,1],x$impact[,1,1])))
  err <- (c(Y)-f-x$alpha)/sqrt(x$variance)
  a <- c(impact=slope,own=x$impact[2,1,2],intercept=x$alpha[1],intercept2=x$alpha[2],
         output=f[1],prices=f[2],u=u[4],u0=u[1],pair=u[4]*u[1],log_v=log(x$variance[1]),
         height=x$a[2,1,2],center=x$b[1,1,1],log_width=log(x$c[1,2,2]),
         fitted=f[2]+x$alpha[2],residual=err[1],energy=sum(err^2)/2)
  if(proxy) {
    a <- c(a,rho=x$proxy_rho[1],rho2=x$proxy_rho[2],log_scale=log(x$proxy_omega[1]),
           location=x$proxy_mean[2],target=z[4],presample=z[1],missing=z[2],cross=z[3]*u[3],
           implied=z[4]*slope,association=z[4]-z[1],association2=z[1]-z[3])
  }
  v <- tanh(a)
  c(orientation=orient,v,setNames(v^2,paste0(names(v),"_sq")))
}

trial <- function(seed,proxy,control) {
  set.seed(seed)
  states <- lapply(powers,independent,proxy=proxy)
  start <- states[[1]]
  start$replicas <- states[-1]
  first <- statistics(start,proxy)
  read <- if(proxy) design else NULL
  if(control) read$m <- read$m[T_obs:1,]
  Z <- embed(if(proxy) numeric(T_obs) else observed,H+1L)
  x <- kernel(Y,Z,diag(2),H,16L,0L,1L,FALSE,start,FALSE,proxy=read,impact_spec=prior$spec,
              joint_parameter=TRUE,square=TRUE,coupled=TRUE,elliptical=TRUE,joint_shock=TRUE,
              transport_update=TRUE,inverse_temperatures=powers)
  z <- if(proxy) x$final$target else observed
  stopifnot(max(abs(factor_one(x$final,z)-x$final_factor))<1e-9,all(x$tempering$attempted==8L),
            all(x$parameter_blocks$nonfinite==0),all(x$transport_blocks$nonfinite==0),
            x$shock_blocks$numerical_failures==0)
  c(statistics(x$final,proxy)-first,swaps=sum(x$tempering$accepted),
    trips=x$tempering$round_trips,travel=x$tempering$round_trips>0)
}
check <- function(id,proxy,control,paths) {
  cases <- 241000000L+id*100000L+seq_len(paths)
  v <- parallel::mclapply(cases,trial,proxy=proxy,control=control,mc.cores=workers,mc.set.seed=FALSE)
  stopifnot(all(vapply(v,is.numeric,TRUE)))
  x <- do.call(rbind,v)
  m <- x[,seq_len(ncol(x)-3)]
  effect <- colMeans(m)
  se <- apply(m,2,sd)/sqrt(paths)
  stopifnot(all(is.finite(x)),all(se>0))
  data.frame(proxy,control,paths,first_seed=cases[1],moment=colnames(m),delta=effect,mcse=se,
             p=2*pt(-abs(effect/se),paths-1),swaps=sum(x[,"swaps"]),trips=sum(x[,"trips"]),
             travelers=sum(x[,"travel"]),row.names=NULL)
}
tab <- rbind(check(1L,FALSE,FALSE,4096L),check(2L,TRUE,FALSE,4096L),check(3L,TRUE,TRUE,512L))
tab$holm_p <- ave(tab$p,tab$control,FUN=function(x) p.adjust(x,"holm"))
write.csv(tab,file.path(out,"replicas.csv"),row.names=FALSE)
print(unique(tab[c("proxy","control","paths","swaps","trips","travelers")]),row.names=FALSE)
print(with(tab,table(proxy,control,reject=holm_p<.05)))
stopifnot(all(tab$holm_p[!tab$control]>=.05),any(tab$holm_p[tab$control]<.05),
          all(tab$travelers>0),all(tab$swaps>0))
