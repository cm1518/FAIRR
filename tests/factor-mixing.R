# Independent reference calculations for the free-impact ellipse, exchange
# probabilities, power likelihood, rollback, thinning and warmup.
library(FAIRR)
check <- getFromNamespace("fair_factor_joint_check_cpp","FAIRR")
chain <- getFromNamespace("fair_factor_chain_cpp","FAIRR")
near <- function(x,y) stopifnot(length(x)==length(y),all(is.finite(x)),
                               max(abs(as.numeric(x)-as.numeric(y)))<1e-9)
fails <- function(x) inherits(tryCatch(x,error=identity),"error")
set.seed(17341)
H <- 2L
n <- 15L
d <- c(2,2,2)
z <- rnorm(n+H)
Z <- embed(z,H+1L)
Y <- matrix(rnorm(4*n),n)
B <- rbind(c(.9,.05,.8,-.2),c(-.3,1,.1,.7))
s <- list(loadings=rbind(diag(2),c(.3,.7),c(-.4,.1)),alpha=rnorm(4),variance=runif(4,.5,1.6),
         a=array(rnorm(8),d),b=array(rnorm(8),d),c=array(exp(rnorm(8)),d),
         impact=array(B[,c(2,4)],c(2L,1L,2L)),target_impact=B[,c(1,3)],u=matrix(rnorm(n+H)))
free <- matrix(TRUE,2,4)
free[2,1] <- FALSE
spec <- list(mode="dense",square=TRUE,fixed=ifelse(free,NA_real_,B),
             sign=rbind(rep(0,4),c(0,1,0,1)),precision=solve(diag(7)*.6+.4),mean=seq(-.3,.3,.1))
paths <- function(st) {
  x <- cbind(z,st$u)
  res <- matrix(0,n,2)
  for (k in 1:2) for (j in 1:2) {
    u <- if(k==1) pmax(x[,j],0) else pmin(x[,j],0)
    if(j==2) u <- u-c(1,-1)[k]/sqrt(2*pi)
    for(i in 1:2) {
      w <- st$a[i,j,k]*exp(-.5*((1:H-st$b[i,j,k])/st$c[i,j,k])^2)
      b <- if(j==1) st$target_impact[i,k] else st$impact[i,1,k]
      res[,i] <- res[,i]+drop(embed(u,H+1L)%*%c(b,w))
    }
  }
  res
}
errors <- function(x) sweep(Y-tcrossprod(paths(x),x$loadings),2,x$alpha,"-")
ll <- function(x) -.5*sum(n*log(x$variance)+colSums(errors(x)^2)/x$variance)
actual <- function(x) cbind(x$target_impact[,1],x$impact[,,1],x$target_impact[,2],x$impact[,,2])
at <- function(v) {
  b <- B
  b[free] <- v
  x <- s
  x$impact[] <- b[,c(2,4)]
  x$target_impact <- b[,c(1,3)]
  x
}
for(power in c(1,.37,0)) {
  # Form the Gaussian precision by perturbing each of the seven free
  # coefficients in the complete panel. This includes the lag response offset.
  residual <- function(v) c(sqrt(power)*sweep(errors(at(v)),2,sqrt(s$variance),"/"),
                            chol(spec$precision)%*%(v-spec$mean))
  y0 <- residual(numeric(7))
  D <- vapply(1:7,function(i) residual(diag(7)[,i])-y0,y0)
  P <- crossprod(D)
  mu <- -drop(solve(P,crossprod(D,y0)))
  verify <- function(candidate,reason=NULL) {
    # A quarter turn proposes mu+auxiliary.
    q <- list(block="ellipse",power=power,fraction=.25,normal=drop(chol(P)%*%(candidate[free]-mu)))
    ans <- check(Y,Z,s,FALSE,q,impact_spec=spec)
    near(ans$precision,P)
    near(ans$mean,mu)
    near(ans$delta,candidate[free]-B[free])
    stopifnot(identical(ans$accepted,is.null(reason)))
    if (!is.null(reason)) stopifnot(ans$counts[reason]==1)
    final <- if(is.null(reason)) candidate else B
    near(actual(ans$final),final)
    near(ans$deviation,final[free]-spec$mean)
    near(ans$factor,paths(ans$final))
    near(ans$score,power*sweep(errors(ans$final),2,s$variance,"/")%*%s$loadings)
  }
  candidate <- B
  candidate[1,c(1,3)] <- c(-1,-.7) # reverse every determinant
  verify(candidate)
  candidate[1,3] <- .8
  verify(candidate,"orientation_rejections")
  candidate[2,2] <- -1
  verify(candidate,"sign_rejections")
  # Draw regression coefficients and inverse gamma variances in the same
  # RNG order as C++, computing their laws from weighted design matrices.
  set.seed(930)
  a <- check(Y,Z,s,FALSE,list(block="measurement",power=power),impact_spec=spec)
  set.seed(930)
  F <- paths(s)
  near(a$loglik,ll(s))
  for(i in 1:4) {
    anchor <- i<=2L
    X <- if(anchor) matrix(1,n,1L) else cbind(1,F)
    y <- if(anchor) Y[,i]-F[,i] else Y[,i]
    Q <- power*crossprod(X)/s$variance[i]+diag(c(.04,rep(1,ncol(X)-1)),ncol(X))
    v <- drop(solve(Q,power*crossprod(X,y)/s$variance[i]))+backsolve(chol(Q),rnorm(ncol(X)))
    near(a$final$alpha[i],v[1])
    near(a$final$loadings[i,],if(anchor) diag(2)[i,] else v[-1])
    rate <- 2+power*sum((y-X%*%v)^2)/2
    near(a$final$variance[i],1/rgamma(1,3+power*n/2,rate))
  }
  near(a$metric,power*crossprod(a$final$loadings,a$final$loadings/a$final$variance))
  near(a$score,power*sweep(errors(a$final),2,a$final$variance,"/")%*%a$final$loadings)
}
other <- s
other$variance <- c(2,.7,1.2,.4)
other$alpha <- s$alpha+3
other$target_impact[1,1] <- .42
other$u <- other$u*-.5
other$a <- other$a-.2
odds <- (1-.2)*(ll(other)-ll(s))
exchange <- function(x,y,threshold) check(Y,Z,x,FALSE,list(block="exchange",other=y,
                                power=1,other_power=.2,log_u=threshold),impact_spec=spec)
for (reverse in c(FALSE,TRUE)) {
  x <- if(reverse) other else s
  y <- if(reverse) s else other
  q <- exchange(x,y,-Inf)
  near(q$ratio,if(reverse) -odds else odds)
  near(q$factor,paths(y))
  for(key in names(x)) {near(q$first[[key]],y[[key]]);near(q$second[[key]],x[[key]])}
  if(q$ratio<0) {
    stay <- exchange(x,y,q$ratio/2)
    for(key in names(x)) {near(stay$first[[key]],x[[key]]);near(stay$second[[key]],y[[key]])}
  }
}
run <- function(iter,thin=1L) {
  set.seed(121)
  chain(Y,Z,s$loadings,H,iter,100L,thin,FALSE,s,TRUE,impact_spec=spec,
        joint_parameter=TRUE,joint_shock=TRUE,square=TRUE,transport_update=TRUE,
        coupled=TRUE,elliptical=TRUE,inverse_temperatures=c(1,.8,.5,.1,0))
}
w <- run(100L)
a <- run(200L)
b <- run(200L,5L)
stopifnot(identical(a$final,b$final),identical(a$tempering,b$tempering),
          all(a$tempering$attempted==50),all(a$tempering$accepted<=50),
          all(a$tempering$expected_accepts<=50),all(a$tempering$expected_accepts>=0),
          identical(a$proposal_scale,w$proposal_scale),
          identical(a$parameter_blocks$tuning,w$parameter_blocks$tuning),
          identical(a$parameter_blocks$shape_cholesky,w$parameter_blocks$shape_cholesky),
          a$parameter_blocks$independent_refreshes>0,all(a$parameter_blocks$nonfinite==0),
          a$ellipse["completed"]==a$ellipse["attempted"],a$ellipse["completed"]>0,
          a$ellipse["angles"]==a$ellipse["completed"]+sum(a$ellipse[4:6]))
near(a$final_factor,paths(a$final))
for(key in names(a$draws)) near(matrix(a$draws[[key]],ncol=100)[,seq(5,100,5)],b$draws[[key]])
api <- function(temp=1,mode="dense",cores=1L) suppressWarnings(factorfair(
  rbind(matrix(0,H,4),Y),z,2,1:2,H,asym=TRUE,iter=70L,warmup=30L,chains=2L,cores=cores,
  seed=451,impact=mode,shock_structure="square",parameter_update="coupled",
  impact_update="elliptical",inverse_temperatures=temp,keep_draws=TRUE))
for(t in list(0,numeric(),c(1,1),c(1,-1),c(1,NA),c(1,.1,.3),1i,matrix(1))) stopifnot(fails(api(t)))
stopifnot(fails(api(mode="recursive")))
p <- api(c(1,.65,.3,.01,0))
stopifnot(length(p$diagnostics$tempering)==2,length(p$diagnostics$ellipse)==2,
          identical(p,api(c(1,.65,.3,.01,0),cores=if(.Platform$OS.type=="windows") 1L else 2L)))
