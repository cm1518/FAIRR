# The measured shock is column one of a square structural system.
library(FAIRR)
prepare <- getFromNamespace("fair_impact_prepare","FAIRR")
invert <- getFromNamespace("fair_factor_invert_cpp","FAIRR")
fails <- function(x) inherits(tryCatch(x,error=identity),"error")
set.seed(312833)
Tobs <- 32L
H <- 3L
Y <- matrix(rnorm(5*Tobs),Tobs,dimnames=list(NULL,letters[1:5]))
z <- rnorm(Tobs)
readings <- cbind(z+rnorm(Tobs), -z+rnorm(Tobs))
readings[c(2,15),] <- NA_real_
pr <- fair_proxy(readings,direction=c(1,-1),reliability=c(.6,NA),reliability_prior=c(2,2),center=0,scale=1)
fit <- function(target=z,mode="recursive",asym=TRUE,r=2L,cores=1L,...) {
  withCallingHandlers(factorfair(Y,target,r,anchors=rev(seq_len(r)),H=H,impact=mode,asym=asym,
             chains=2,iter=120,warmup=50,thin=5,keep_draws=TRUE,seed=885L,
             cores=cores,parameter_update="joint",shock_structure="square",...), warning=function(w) {
    # Tiny chains exercise the interface only.
    if (grepl("The ESS has been capped",conditionMessage(w),fixed=TRUE))
      invokeRestart("muffleWarning")
  })
}
stopifnot(fails(fit(mode="legacy")),fails(fit(column_update=1)),fails(fit(transport_update=NA)),
          fails(fit(mode=fair_impact("recursive",fixed=c("factor1:target:positive"=0)))),
          fails(fit(mode=fair_impact("recursive",sign=c("factor1:latent1:positive"=1)))),
          fails(fit(mode=fair_impact("dense",fixed=c("factor2:latent2:positive"=0)))))
f0 <- fit()
stopifnot(identical(f0,fit(column_update=FALSE,transport_update=FALSE)),
          is.null(f0$diagnostics$column_blocks),is.null(f0$diagnostics$transport_blocks))
for (r in 1:3) for (proxy in c(FALSE,TRUE)) for (asym in c(FALSE,TRUE)) {
  m <- r-1L
  target <- if (proxy) pr else z
  prior <- if (asym) fair_impact("dense",sign=c("factor1:target:positive"=1,
                                                 "factor1:target:negative"=1)) else "recursive"
  out <- fit(target,prior,asym,r,shock_update="joint",column_update=TRUE,transport_update=TRUE)
  stopifnot(length(out$data$shocks)==r, out$data$shock_structure=="square",
            identical(dim(out$innovations$mean),c(Tobs,m)),
            identical(dim(out$innovations$prob_positive),c(Tobs,m)),
            dim(out$irf$asymmetry$mean)[2L]==r,
            all(out$diagnostics$interweaving[[1]][1:4,"attempted"]==0),
            out$diagnostics$interweaving[[1]][5,"attempted"]==70L*(m>0))
  if (!asym) stopifnot(out$diagnostics$shock_blocks[[1]]$attempted==70L*(m+proxy>0),
                       all(out$irf$asymmetry$mean==0))
  if (proxy) stopifnot(nrow(out$proxy$shock)==Tobs)
  for (d in out$draws) {
    S <- 1L+asym
    stopifnot(identical(dim(d$full_impact),c(r,r,S,14L)),
              identical(dim(d$u),c(Tobs,m,14L)),
              identical(dim(d$a),c(r,r,S,14L)))
    for (i in seq_len(14L)) {
      B <- array(d$full_impact[,,,i],c(r,r,S))
      if (!asym) {
        b <- matrix(B,r)
        stopifnot(all(b[upper.tri(b)]==0),all(diag(b)>0))
      } else {
        masks <- expand.grid(rep(list(1:2),r))
        dets <- apply(masks,1,function(s)
          det(matrix(vapply(seq_len(r), function(j) B[,j,s[j]],numeric(r)),r)))
        stopifnot(all(dets>0) || all(dets<0),all(B[1,1,]>0))
      }
      # Recompute factors without any native caches, including singleton axes.
      e <- cbind(if(proxy) d$target[,i] else z,matrix(d$u[,,i],Tobs,m))
      ff <- matrix(0,Tobs-H,r)
      for (s in seq_len(S)) {
        v <- e
        if (asym) {
          v <- if (s==1) pmax(v,0) else pmin(v,0)
          if(m) v[,-1] <- v[,-1]-c(1,-1)[s]/sqrt(2*pi)
        }
        for (h in 0:H) {
          k <- if (!h) B[,,s] else d$a[,,s,i]*exp(-.5*((h-d$b[,,s,i])/d$c[,,s,i])^2)
          ff <- ff + tcrossprod(v[(H+1L-h):(Tobs-h),,drop=FALSE],matrix(k,r))
        }
      }
      stopifnot(max(abs(ff-d$factor[,,i]))<1e-9)
    }
  }
}
# Recursive and dense inversion use the complete square impact block.
# Initialize every orthant, and recover *both* columns from factors alone
# after supplying the presample shocks. Ignore in-sample target readings.
u <- cbind(rep(c(-1,1,1,-1),8),rep(c(-1,-1,1,1),8))*runif(2*Tobs,.2,1.2)
n <- Tobs-H
for (mode in c("recursive","dense")) {
  spec <- prepare(fair_impact(mode),2L,TRUE,"square")
  dense <- mode=="dense"
  B <- array(c(1,-.25,.48*dense,.9,.65,-.15,.32*dense,1.15),c(2,2,2))
  st <- list(alpha=c(0,0),variance=c(1,1),loadings=diag(2),u=u[,2,drop=FALSE],
             impact=B[,2,,drop=FALSE],target_impact=B[,1,],
             a=array(runif(8,-.05,.05),c(2,2,2)),b=array(1,c(2,2,2)),c=array(.9,c(2,2,2)))
  f <- matrix(0,n,2)
  for (s in 1:2) {
    v <- if (s==1) pmax(u,0) else pmin(u,0)
    v[,2] <- v[,2]-c(1,-1)[s]/sqrt(2*pi)
    for (h in 0:H) {
      k <- if (!h) B[,,s] else st$a[,,s]*exp(-.5*((h-1)/.9)^2)
      f <- f+tcrossprod(v[H+seq_len(n)-h,],k)
    }
  }
  dates <- H+seq_len(n)
  st$u[dates,] <- 0
  zz <- embed(c(u[1:H,1],numeric(n)),H+1)
  ans <- invert(matrix(0,n,2),zz,st,f,FALSE,impact_spec=spec)
  ld <- sum(vapply(dates,function(i)
    log(abs(det(cbind(B[,1,1+(u[i,1]<0)],B[,2,1+(u[i,2]<0)])))),numeric(1)))
  stopifnot(max(abs(ans$u-u))<1e-10,abs(ans$log_abs_det-ld)<1e-10)
}
# Both pure matrices have positive determinant, but a mixed one is negative.
st$target_impact <- cbind(c(1,2),c(1,0))
st$impact <- array(c(0,1,2,1),c(2,1,2))
stopifnot(fails(invert(matrix(0,n,2),zz,st,f,FALSE,impact_spec=spec)))
