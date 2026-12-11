# Independent scalar likelihood, Gaussian posterior and public date checks.
library(FAIRR)
model <- getFromNamespace("stanmodels","FAIRR")$FAIRproxy
exact <- getFromNamespace("stanmodels","FAIRR")$FAIRjoint
ns <- asNamespace("FAIRR")
errors <- numeric()
ck <- function(label,x,y,tol=1e-8) {
  stopifnot(length(x)==length(y),length(x)>0)
  err <- max(abs(x-y))
  if(!is.finite(err)||err>tol) stop(label," error ",err)
  errors[label] <<- err
}
fixed <- function(mod,d,p) suppressWarnings(rstan::sampling(mod,data=d,chains=1L,iter=1L,warmup=0L,
     algorithm="Fixed_param",init=list(p),seed=13245L,refresh=0L))
lp <- function(f,p) rstan::log_prob(f,rstan::unconstrain_pars(f,p),adjust_transform=FALSE)
set.seed(3298)
T <- 14L
H <- 3L
R <- (H+1):T
m <- cbind(a=rnorm(T),b=rnorm(T))
m[c(1,4,5),1L] <- m[c(2,5,13),2L] <- NA_real_
y <- rnorm(T)
nuisance <- cbind(1,seq_len(T))
spec <- fair_proxy(m, reliability=c(.65,NA), reliability_prior=c(2,3), direction=c(1,-1),
                   center=c(0,0),scale=c(1,1))
design <- ns$fair_proxy_prepare(spec)
path <- function(t) {
  rho <- c(.65,as.numeric(t$rho_free))
  kap <- c(1,-1)*exp(t$log_omega)*sqrt(rho)
  tau <- exp(t$log_omega)*sqrt(1-rho)
  # Build the complete Gaussian precision and scores from separate dated rows.
  omega <- diag(T)
  score <- numeric(T)
  for(j in 1:2) for(i in which(is.finite(m[,j]))) {
    omega[i,i] <- omega[i,i] + (kap[j]/tau[j])^2
    score[i] <- score[i] + (m[i,j]-t$proxy_mean[j])*kap[j]/tau[j]^2
  }
  list(s=as.numeric(solve(omega,score)+solve(chol(omega),t$shock_raw)),
       jac=-sum(log(diag(chol(omega)))),kap=kap,tau=tau,
       center=as.numeric(solve(omega,score)),C=solve(omega))
}
curve <- function(t,K,S) {
  g <- matrix(0,H+1L,S)
  for(j in seq_len(S)) for(k in seq_len(K)) {
    g[,j] <- g[,j] + t$a[j,k]*exp(dnorm(0:H,t$b[j,k],t$c[j,k],log=TRUE)-
                                  dnorm(t$b[j,k],t$b[j,k],t$c[j,k],log=TRUE))
  }
  g
}
signal <- function(s,g) {
  f <- numeric(T)
  for(i in seq_len(T)) {
    hh <- 0:min(T-i,H)
    j <- if(s[i]<0 && ncol(g)==2L) 2L else 1L
    f[i+hh] <- f[i+hh] + s[i]*g[hh+1L,j]
  }
  f[R]
}
proj <- function(v) qr.resid(qr(nuisance[R,]),v)
logfull <- function(t,d) {
  z <- path(t)
  r <- proj(y[R]-signal(z$s,curve(t,d$K,d$S)))
  value <- z$jac+sum(dnorm(z$s,log=TRUE))+sum(dnorm(t$proxy_mean,0,2,log=TRUE))+
    sum(dnorm(t$log_omega,log=TRUE))+dbeta(t$rho_free,2,3,log=TRUE)+
    dexp(t$sigma,1/d$sigma_scale,log=TRUE)-
    .5*sum(r^2)/t$sigma^2 -(length(r)-2)*log(t$sigma)
  for(j in 1:2) {
    idx <- which(!is.na(m[,j]))
    value <- value + sum(dnorm(m[idx,j],t$proxy_mean[j]+z$kap[j]*z$s[idx],z$tau[j],log=TRUE))
  }
  for(s in seq_len(d$S)) value <- value + sum(dnorm(t$a[s,],d$prior_a,d$sigma_scale,log=TRUE))+
    sum(dnorm(t$b[s,],d$prior_b,d$sdpar,log=TRUE))+sum(dnorm(t$c[s,],d$prior_c,d$sdpar,log=TRUE))
  value
}
for(K in 1:2) for(S in 1:2) {
  label <- paste(K,S,sep="_")
  cen <- c(.3,.5,.8,-.4,2.1,1.15)[seq_len(3*K)]
  d <- ns$fair_scalar_proxy_data(y,design,H,K,S==2L,nuisance,cen,.83,1.07)
  p <- list(a=matrix(rep(cen[seq(1,3*K,3)],each=S),S),
            b=matrix(rep(cen[seq(2,3*K,3)],each=S),S),c=matrix(rep(cen[seq(3,3*K,3)],each=S),S),
            sigma=.73,proxy_mean=array(c(-.2,.4),2),log_omega=array(log(c(1.1,.9)),2),
            rho_free=array(.37,1),shock_raw=rnorm(T))
  if(S==2L) p$a[2,] <- -.6*p$a[1,]
  fit <- fixed(model,d,p)
  extracted <- rstan::extract(fit)
  z <- path(p)
  ck(paste0(label,"_path"), extracted$shock[1,],z$s)
  ck(paste0(label,"_Jacobian"),extracted$shock_log_jacobian,z$jac)
  ck(paste0(label,"_curves"),as.numeric(t(curve(p,K,S))),as.numeric(extracted$psi[1,,,drop=FALSE]))
  vals <- valsR <- numeric()
  for(key in names(p)) for(k in unique(c(1,length(p[[key]])))) {
    q <- p
    q[[key]][k] <- q[[key]][k]+.012
    vals <- c(vals,lp(fit,q)-lp(fit,p))
    valsR <- c(valsR,logfull(q,d)-logfull(p,d))
  }
  ck(paste0(label,"_joint_log_density"),vals,valsR)
  # The response likelihood conditional on this latent shock history must
  # equal the corrected FAIRjoint target, including the nuisance projection.
  ed <- ns$fair_data(y,z$s,H,K,S==2L,nuisance,cen,d$sdpar,d$sigma_scale)
  pq <- p[c("a","b","c","sigma")]
  fx <- fixed(exact,ed,pq)
  q <- p; q$a[1,1] <- q$a[1,1]+.25
  ck(paste0(label,"_known_history"),lp(fit,q)-lp(fit,p),lp(fx,q[names(pq)])-lp(fx,pq))
  if(S==1L) {
    # Condition the joint normal using all proxy and nuisance-adjusted Y data.
    impulse <- diag(T)
    G <- apply(impulse,2, function(e) proj(signal(e,curve(p,K,S))))
    P <- solve(z$C)+crossprod(G)/p$sigma^2
    u <- solve(P,solve(z$C,z$center)+crossprod(G,proj(y[R]))/p$sigma^2)
    q <- p; q$shock_raw <- q$shock_raw+.13*rnorm(T)
    other <- path(q)$s
    bound <- function(s) -.5*as.numeric(crossprod(s-u,P%*%(s-u)))
    ck(paste0(label,"_Gaussian_conditional"),lp(fit,q)-lp(fit,p),bound(other)-bound(z$s))
  }
}
# Public dates, missing readings, fixed/free reliability and exact signed draws.
set.seed(19553)
dates <- paste0("t",seq_len(26))
z <- matrix(rnorm(52),ncol=2,dimnames=list(dates,c("first","second")))
z[c(5L,11L),] <- NA
Y <- stats::setNames(exp(cumsum(rnorm(26L,sd=.03))),dates)
fit <- suppressWarnings(exofair(Y,fair_proxy(z,reliability=c(.75,NA),reliability_prior=c(2,2),
                       direction=c(1,-1)),H=2,K=1,priorvec=c(.02,1,1),detrend=1,sdpar=.7,
                       asym=TRUE,chains=2,cores=1,iter=60,keep_draws=TRUE))
stopifnot(identical(as.character(fit$proxy$shock$date),dates[-1L]),
          identical(fit$data$likelihood_dates,dates[-(1:3)]),
          nrow(fit$proxy$moment)==3L, nrow(fit$proxy$sampler_diagnostics)==2L,
          all(fit$proxy$shock$prob_positive>=0 & fit$proxy$shock$prob_positive<=1))
for(h in 1:3) {
  delta <- as.numeric(fit$draws[,,sprintf("psi[1,%d]",h)]-fit$draws[,,sprintf("psi[2,%d]",h)])
  ck(paste0("contrast90_",h),c(fit$fair$asymmetry$psi$low90[h],fit$fair$asymmetry$psi$high90[h]),
     quantile(delta,c(.05,.95)))
}
if(nzchar(Sys.getenv("FAIR_PROXY_SCALAR_CHECKS_OUT"))) write.csv(data.frame(check=names(errors),
   max_abs_error=unname(errors)),Sys.getenv("FAIR_PROXY_SCALAR_CHECKS_OUT"),row.names=FALSE)
