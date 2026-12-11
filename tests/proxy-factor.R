# Direct likelihood checks on the target update with partially observed proxies.
library(FAIRR)
chain <- getFromNamespace("fair_factor_chain_cpp","FAIRR")
site <- getFromNamespace("fair_factor_conditional_cpp","FAIRR")
prepare <- getFromNamespace("fair_proxy_prepare","FAIRR")

errors <- numeric()
check <- function(label, x, y, tol=2e-9) {
  stopifnot(length(x)==length(y))
  err <- max(abs(x-y))
  if (!is.finite(err) || err>tol) stop(label," discrepancy ",err)
  errors[label] <<- err
}
set.seed(5503)
H <- 2L
Traw <- 9L
n <- Traw-H
r <- 2L
p <- 3L
Y <- matrix(rnorm(n*p),n,p)
Z0 <- matrix(0,n,H+1L)
readings <- cbind(first=rnorm(Traw),second=rnorm(Traw))
readings[c(2,4),1] <- NA_real_
readings[c(4,6,Traw),2] <- NA_real_
# The second series measures the opposite orientation of the target shock.
spec <- fair_proxy(readings, reliability=c(.45,NA_real_), reliability_prior=c(2,3),
                   direction=c(1,-1), center=0, scale=1)
design <- prepare(spec)
make_state <- function(S) {
  shape <- c(r,r+1L,S)
  impact <- array(0,c(r,r,S))
  for (s in seq_len(S)) impact[,,s] <- matrix(c(.9+.1*s,-.12,0,.9+.2*s),r,r)
  list(alpha=c(.2,-.3,.5),variance=c(.3,.6,.5),loadings=rbind(diag(r),c(.6,-.7)),
       u=matrix(rnorm(Traw*r),Traw,r), a=array(rnorm(prod(shape),sd=.35),shape),
       b=array(runif(prod(shape),0,H),shape), c=array(runif(prod(shape),.7,1.3),shape),
       impact=impact, target=rnorm(Traw), proxy_mean=c(.5,-.2), proxy_omega=c(1.2,.75),
       proxy_rho=c(.45,.65))
}

# Form the complete factor history from the dated inputs. Background shocks
# use centered signed innovations and separate recursive impact coefficients.
factor_mean <- function(st) {
  S <- dim(st$a)[3]
  f <- matrix(0,n,r)
  for (h in 0:H) for (j in 0:r) for (s in seq_len(S)) {
    path <- if (j==0L) st$target else st$u[,j]
    x <- path[seq.int(H+1L-h,Traw-h)]
    if (S==2L) {
      x <- if (s==1L) pmax(x,0) else pmin(x,0)
      if (j>0) x <- x - (if(s==1L) 1 else -1)/sqrt(2*pi)
    }
    w <- if (j && h==0L) st$impact[,j,s] else
      st$a[,j+1L,s]*exp(-.5*((h-st$b[,j+1L,s])/st$c[,j+1L,s])^2)
    f <- f+outer(x,w)
  }
  f
}
joint_mean <- function(st,measure) {
  panel <- sweep(tcrossprod(factor_mean(st),st$loadings),2L,st$alpha,"+")
  slopes <- st$proxy_omega*measure$direction*sqrt(st$proxy_rho)
  mhat <- sweep(outer(st$target, slopes),2L,st$proxy_mean,"+")
  c(panel,mhat[!is.na(measure$m)])
}
data_vector <- c(Y,design$m[!is.na(design$m)])
observation_variance <- function(st, meas) {
  noise <- matrix(rep(st$proxy_omega^2*(1-st$proxy_rho),each=Traw),Traw)
  c(rep(st$variance,each=n),noise[!is.na(meas$m)])
}
asym <- make_state(2L)
for (date in c(1L,4L,6L,Traw)) {
  # Full half-line integration includes the current proxy observations, all
  # affected panel measurements, and the standard-normal target prior.
  ll <- function(x) {
    st <- asym
    st$target[date] <- x
    -.5*(x^2+sum((data_vector-joint_mean(st,design))^2/observation_variance(st,design)))
  }
  C <- ll(0)
  actual <- site(Y,Z0,asym,FALSE,date,0L,design)
  masses <- numeric(2)
  for(s in 1:2) {
    sign <- if (s==1L) 1 else -1
    d1 <- ll(sign)-C
    d2 <- ll(2*sign)-C
    A <- 2*d1-d2
    B <- sign*(d1+A/2)
    check(paste0("precision_",date,"_",s),actual$precision[s],A)
    check(paste0("score_",date,"_",s),actual$linear[s],B)
    masses[s] <- integrate(function(v) exp(vapply(sign*v,ll,numeric(1))-C),0,Inf,
                           rel.tol=1e-10)$value
  }
  check(paste0("sign_",date),actual$prob_positive,masses[1]/sum(masses))
}
# Dense Gaussian posterior of all (target, background) innovations conditional
# on known coefficients. Recover each component of its precision and canonical
# vector by perturbing other innovations in the compiled full conditionals.
sym <- make_state(1L)
zeros <- sym
zeros$target[] <- zeros$u[] <- 0
unpack <- function(x) {
  st <- zeros
  st$target <- head(x,Traw)
  st$u[] <- tail(x,Traw*r)
  st
}
nshock <- (r+1)*Traw
offset <- joint_mean(zeros,design)
W <- vapply(seq_len(nshock),function(k) joint_mean(unpack(diag(nshock)[,k]),design)-offset,
            numeric(length(offset)))
D <- diag(observation_variance(zeros,design))
solve_obs <- solve(D+tcrossprod(W))
true_mean <- crossprod(W,solve_obs%*%(data_vector-offset))
true_cov <- diag(nshock)-crossprod(W,solve_obs%*%W)
sites <- function(st) {
  t(vapply(seq_len(nshock),function(i) {
    z <- site(Y,Z0,st,TRUE,1L+(i-1L)%%Traw,(i-1L)%/%Traw,design)
    c(z$precision[1L],z$linear[1L])
  },numeric(2)))
}
at_zero <- sites(zeros)
Q <- vapply(seq_len(nshock),function(k) at_zero[,2]-sites(unpack(diag(nshock)[,k]))[,2],numeric(nshock))
diag(Q) <- at_zero[,1]
check("joint_symmetric_shock_covariance",solve(Q),true_cov)
check("joint_symmetric_shock_mean",solve(Q,at_zero[,2]),true_mean)
# Fixed true calibration: a nearly exact measurement collapses the target
# conditional to the specified reading in known units.
almost <- prepare(fair_proxy(matrix(asym$target,Traw,1),reliability=1-1e-12,center=0,scale=1))
known <- asym
known$proxy_mean <- 0
known$proxy_omega <- 1
known$proxy_rho <- almost$reliability
for (date in seq_len(Traw)) {
  s <- if (known$target[date]>=0) 1L else 2L
  at_date <- site(Y,Z0,known,FALSE,date,0L,almost)
  check(paste0("known_path_mean_",date),at_date$linear[s]/at_date$precision[s],known$target[date],1e-8)
  check(paste0("known_path_sign_",date),at_date$prob_positive,as.numeric(s==1L))
}
# Check cached fitted factors after every type of interweaving update.
sampled <- chain(Y,Z0,asym$loadings,H,40L,0L,1L,FALSE,asym,TRUE,design)
check("cached_factors",sampled$final_factor,factor_mean(sampled$final))
stopifnot(identical(dim(sampled$draws$target),c(Traw,40L)))

# Exercise the actual public API. The two fits differ only in the supplied
# panel order. Check nuisance parameters and target histories against draws.
panel <- matrix(rnorm(Traw*3),Traw,dimnames=list(paste0("t",seq_len(Traw)),c("A","B","C")))
fit <- function(Y,asym=TRUE) suppressWarnings(factorfair(Y,spec,2L,c("B","A"),H,asym=asym,
  chains=2L,iter=100L,warmup=40L,thin=2L,seed=575L,keep_draws=TRUE))
first <- fit(panel)
second <- fit(panel[,c("C","B","A")])
labels <- rownames(panel)
undated_panel <- panel
rownames(undated_panel) <- NULL
rownames(spec$readings) <- labels
dates_from_proxy <- fit(undated_panel)
stopifnot(identical(first$proxy$shock, dates_from_proxy$proxy$shock),
          identical(first$irf, dates_from_proxy$irf))
stopifnot(identical(dimnames(first$irf$unit_response$mean)$shock,c("target","latent1","latent2")),
  identical(first$proxy$shock$date,rownames(panel)),
  identical(first$data$likelihood_rows,(H+1L):Traw),
  identical(dim(first$proxy$contrast_diagnostics),c(ncol(panel)*(H+1L),5L)))
check("anchor_permutation",first$irf$signed_slope$mean,second$irf$signed_slope$mean[colnames(panel),,,,drop=FALSE])
check("shock_sign_draws",first$proxy$shock$prob_positive,rowMeans(do.call(cbind,lapply(first$draws,"[[","target"))>0))
stopifnot(all(first$proxy$moment$horizon %in% 0:H),
          all(first$proxy$moment$series %in% colnames(panel)),
          all(vapply(first$draws,function(x) all(x$proxy_rho[1,]==.45),logical(1))))
symmetric_fit <- fit(panel,FALSE)
check("sign_symmetry",symmetric_fit$irf$asymmetry$mean,
      array(0,dim(symmetric_fit$irf$asymmetry$mean)))
stopifnot(all(is.na(symmetric_fit$proxy$contrast_diagnostics$rhat)))
saved <- Sys.getenv("FAIR_PROXY_FACTOR_CHECKS_OUT")
if (nzchar(saved)) write.csv(data.frame(test=names(errors),max_abs_error=unname(errors)),saved,row.names=FALSE)
