# With the measurement variances held fixed, raising the panel likelihood to
# beta>0 has exactly the same effect on these moves as dividing each variance
# by beta. Proxy variances and innovation priors must stay unchanged.
library(FAIRR)
inspect <- getFromNamespace("fair_factor_joint_check_cpp","FAIRR")
set.seed(6331)
n <- 9L
H <- 2L
dates <- n+H
z <- rnorm(dates)
Y <- matrix(rnorm(4*n),n)
for(S in 1:2) for(noisy in c(FALSE,TRUE)) {
  shape <- c(2L,2L,S)
  st <- list(alpha=rnorm(4),variance=c(.6,1.5,.4,.8),loadings=rbind(diag(2),matrix(rnorm(4),2)),
             a=array(rnorm(prod(shape)),shape),b=array(rnorm(prod(shape),1),shape),
             c=array(rlnorm(prod(shape),0,.55),shape),u=matrix(rnorm(dates)),
             target_impact=matrix(c(.7,-.3),2,S),impact=array(c(.1,.8),c(2,1,S)))
  spec <- list(square=TRUE,mode="dense",fixed=matrix(NA_real_,2,2*S),sign=matrix(0,2,2*S),
               mean=rep(.1,4*S),precision=diag(4*S)+.2)
  proxy <- NULL
  if(noisy) {
    st$target <- z
    st$proxy_mean <- c(.1,-.2)
    st$proxy_rho <- c(.1,.7)
    st$proxy_omega <- c(.3,1.2)
    m <- matrix(rnorm(dates*2),dates)
    m[1,1] <- m[3,] <- NA_real_
    proxy <- list(m=m,direction=c(1,-1),reliability=rep(NA_real_,2),reliability_prior=matrix(1,2,2))
  }
  Z <- embed(if(noisy)numeric(dates) else z,H+1)
  k <- if(S==1) dates else H+1
  u <- if(noisy) cbind(z,st$u) else st$u
  move <- list(
    list(block="shock",first=1L,dates=k,normal=rnorm(k*ncol(u)),log_uniform=-Inf),
    list(block="parameter",factor=2L,shock=1L,rho=.91,shape=rnorm(2*S),normal=rnorm(2*S),log_u=-Inf),
    list(block="column",shock=0L,shape=rnorm(4*S),normal=rnorm(4*S),log_u=-Inf),
    list(block="transport",shock=1L,parameters=c(rnorm(4*S),rnorm(2*S),c(st$impact)),
         aux=sign(as.numeric(t(u))),log_u=-Inf),
    list(block="ellipse",fraction=.002,normal=rnorm(4*S)))
  run <- function(req,beta,v,panel) {
    x <- st
    x$variance <- v
    ans <- inspect(panel,Z,x,S==1,c(req,list(power=beta)),proxy,spec)
    # Restore the fixed variances before comparing all other fields.
    slot <- if(req$block=="shock") "state" else "final"
    stopifnot(identical(ans[[slot]]$variance,v))
    ans[[slot]]$variance <- NULL
    if(req$block=="transport") stopifnot(ans$status==0L)
    ans
  }
  for(req in move) {
    for(beta in c(.37,.001)) {
      heated <- run(req,beta,st$variance,Y)
      reference <- run(req,1,st$variance/beta,Y)
      stopifnot(isTRUE(all.equal(heated,reference,tolerance=1e-9)))
    }
    # At zero power, even an extreme change to the panel has no effect.
    stopifnot(isTRUE(all.equal(run(req,0,st$variance,Y),run(req,0,st$variance,10*Y-5),
                               tolerance=1e-12)))
  }
}
