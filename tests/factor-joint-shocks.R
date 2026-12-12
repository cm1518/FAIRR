# Dense conditional laws from independent, dated observations. The reference
# uses no factor-space compression, band storage, or native impulse maps.
library(FAIRR)
inspect <- getFromNamespace("fair_factor_joint_check_cpp", "FAIRR")
chain <- getFromNamespace("fair_factor_chain_cpp", "FAIRR")
prepare <- getFromNamespace("fair_impact_prepare", "FAIRR")
near <- function(x, y, tol=1e-10) {
  stopifnot(length(x)==length(y), max(abs(as.numeric(x)-as.numeric(y))) < tol)
}
set.seed(47083)
compare <- function(mode, r, H, n, readings, sides) {
  nt <- n+H
  q <- r+(readings>0)
  z <- rnorm(nt)
  Z <- if (readings) matrix(0,n,H+1) else embed(z,H+1)
  p <- r+1L
  Y <- matrix(rnorm(n*p),n,p)
  shape <- c(r,r+1L,sides)
  st <- list(loadings=rbind(diag(r),rnorm(r)), alpha=rnorm(p), variance=runif(p,.5,2),
             u=matrix(rnorm(nt*r),nt,r), impact=array(0,c(r,r,sides)),
             a=array(rnorm(prod(shape),sd=.35),shape), b=array(runif(prod(shape),0,H),shape),
             c=array(runif(prod(shape),.5,1.8),shape))
  for (s in seq_len(sides)) {
    B <- diag(r)+matrix(runif(r^2,-.15,.15),r)
    if (mode=="dense") B[,1] <- -B[,1] else B[upper.tri(B)] <- 0
    st$impact[,,s] <- B
  }
  proxy <- spec <- NULL
  if (mode!="legacy") {
    spec <- prepare(fair_impact(mode), r, sides==2)
    st$target_impact <- matrix(rnorm(r*sides),r,sides)
  }
  if (readings) {
    m <- matrix(rnorm(nt*readings),nt,readings)
    m[2,] <- m[nt,1] <- NA_real_
    direction <- c(-1,1)[seq_len(readings)]
    st$target <- z
    st$proxy_mean <- rnorm(readings)
    st$proxy_omega <- c(.5,1.6)[seq_len(readings)]
    st$proxy_rho <- c(.3,.7)[seq_len(readings)]
    proxy <- list(m=m, direction=direction, reliability=st$proxy_rho,
                  reliability_prior=matrix(1,readings,2))
  }
  factor <- function(state) {
    f <- matrix(0,n,r)
    for (h in 0:H) for (j in 0:r) for (s in seq_len(sides)) {
      u <- if (j>0) state$u[,j] else if (readings) state$target else z
      u <- u[H+seq_len(n)-h]
      if (sides==2L) {
        u <- if (s==1L) pmax(u,0) else pmin(u,0)
        if (j>0) u <- u-c(1,-1)[s]/sqrt(2*pi)
      }
      g <- if (h==0L && j>0) state$impact[,j,s] else
        if (h==0L && mode!="legacy") state$target_impact[,s] else
          state$a[,j+1L,s]*exp(-.5*((h-state$b[,j+1L,s])/state$c[,j+1L,s])^2)
      f <- f+outer(u,g)
    }
    f
  }
  residual <- function(state) {
    fitted <- sweep(tcrossprod(factor(state),state$loadings),2,state$alpha,"+")
    err <- sweep(Y-fitted,2,sqrt(state$variance),"/")
    if (!readings) return(as.numeric(err))
    slope <- direction*state$proxy_omega*sqrt(state$proxy_rho)
    e <- sweep(m-outer(state$target,slope),2,state$proxy_mean,"-")
    e <- sweep(e,2,state$proxy_omega*sqrt(1-state$proxy_rho),"/")
    c(err,e[!is.na(m)])
  }
  width <- if (sides==1L) nt else min(H+1L,24L%/%q)
  # Presample, interior and trailing partial blocks.
  starts <- if (sides==1L) 1L else unique(c(1L,H+1L,nt))
  for (first in starts) {
    dates <- min(width,nt-first+1L)
    ix <- first-1L+seq_len(dates)
    d <- q*dates
    pack <- function(state) {
      path <- if (readings) cbind(state$target,state$u) else state$u
      as.numeric(t(path[ix,,drop=FALSE]))
    }
    unpack <- function(x) {
      block <- matrix(x,dates,q,byrow=TRUE)
      ans <- st
      if (readings) ans$target[ix] <- block[,1]
      ans$u[ix,] <- block[,q-r+seq_len(r),drop=FALSE]
      ans
    }
    call <- function(normal, u=-1, state=st) {
      request <- list(block="shock", first=first, dates=dates, normal=normal, log_uniform=u)
      inspect(Y,Z,state,sides==1L,request,proxy,spec)
    }
    old <- pack(st)
    e0 <- residual(unpack(numeric(d)))
    eye <- diag(d)
    law <- function(at) {
      # Signed unit impulses identify the design on this orthant. Each
      # vector includes every panel residual and every nonmissing reading.
      A <- vapply(seq_len(d),function(i) {
        s <- if (at[i]<0) -1 else 1
        s*(e0-residual(unpack(s*eye[,i])))
      },numeric(length(e0)))
      Q <- eye+crossprod(A)
      b <- drop(crossprod(A,e0))
      list(Q=Q, b=b, mu=drop(solve(Q,b)), R=chol(Q))
    }
    forward <- law(old)
    ans <- call(numeric(d))
    ixQ <- which(lower.tri(eye,diag=TRUE),arr.ind=TRUE)
    lag <- ixQ[,1]-ixQ[,2]
    keep <- lag<nrow(ans$band)
    if (any(!keep)) near(forward$Q[ixQ[!keep,,drop=FALSE]],numeric(sum(!keep)))
    near(ans$band[cbind(lag[keep]+1,ixQ[keep,2])],forward$Q[ixQ[keep,,drop=FALSE]])
    near(ans$linear,forward$b)
    near(ans$candidate,forward$mu)
    if (sides==1L) {
      root <- vapply(seq_len(d),function(i) call(eye[,i])$candidate-ans$candidate,numeric(d))
      near(tcrossprod(root),solve(forward$Q))
      near(call(numeric(d),state=unpack(-old))$candidate,ans$candidate)
      stopifnot(ans$accepted)
    }
    # Force a same-branch move and then crossings, including simultaneous
    # switches. Compute the full MH ratio in both directions.
    density <- function(x) -.5*(sum(x^2)+sum(residual(unpack(x))^2))
    log_q <- function(x,l) sum(log(diag(l$R)))-.5*sum((l$R%*%(x-l$mu))^2)
    partial <- replace(old,1L,-old[1L]-.1*sign(old[1L]))
    for (next_x in list(old*.8, -old*.95, partial)) {
      revlaw <- law(next_x)
      z1 <- drop(forward$R%*%(next_x-forward$mu))
      z2 <- drop(revlaw$R%*%(old-revlaw$mu))
      out <- call(z1,-Inf)
      rev <- call(z2,-Inf,unpack(next_x))
      diff <- density(next_x)-density(old)
      mh <- diff+log_q(old,revlaw)-log_q(next_x,forward)
      near(out$target_delta,diff)
      near(out$log_forward,log_q(next_x,forward))
      near(out$log_reverse,log_q(old,revlaw))
      near(out$log_ratio,mh)
      near(rev$log_ratio,-mh)
      near(pack(out$state),next_x)
      near(out$factor,factor(unpack(next_x)))
      panel <- sweep(Y-tcrossprod(out$factor,st$loadings),2,st$alpha,"-")
      near(out$score,sweep(panel,2,st$variance,"/")%*%st$loadings)
      if (sides==2L && any(next_x*old<0)) {
        stopifnot(abs(mh)>1e-10)
        fail <- if (mh<0) call(z1,mh/2) else call(z2,-mh/2,unpack(next_x))
        before <- if (mh<0) st else unpack(next_x)
        stopifnot(!fail$accepted, identical(pack(fail$state),pack(before)))
        near(fail$factor,factor(before))
      }
    }
  }
  fit <- chain(Y,Z,st$loadings,H,25L,5L,1L,sides==1L,st,TRUE,proxy,spec,joint_shock=TRUE)
  counters <- fit$shock_blocks
  stopifnot(counters$numerical_failures==0,counters$accepted<=counters$attempted,
            counters$sign_accepted<=counters$sign_proposed, counters$max_dates==width)
  if (sides==1L) stopifnot(counters$accepted==20,counters$attempted==20)
  near(fit$final_factor,factor(fit$final))
}
for (sides in 1:2) {
  compare("legacy",1L,1L,7L,0L,sides)
  compare("recursive",2L,3L,7L,1L,sides)
  compare("dense",3L,2L,8L,2L,sides)
  compare("dense",2L,5L,2L,2L,sides)
}

# A nearly exact proxy creates very different diagonal scales. Check the
# relative backward error against the original observation equations.
u <- c(-.7,1.2,.3,-.6)
m <- c(-.15,.1,.45,.6)
rho <- 1-1e-12
proxy <- list(m=matrix(m), direction=1, reliability=rho, reliability_prior=matrix(1,1,2))
st <- list(alpha=0, variance=.5, loadings=matrix(1), u=matrix(u),
           a=array(c(.5,-.4),c(1,2,1)), b=array(1,c(1,2,1)), c=array(1,c(1,2,1)),
           impact=array(1,c(1,1,1)), target_impact=matrix(.2), target=m,
           proxy_mean=0, proxy_omega=1, proxy_rho=rho)
request <- list(block="shock", first=1L, dates=4L, normal=numeric(8), log_uniform=-1)
Y <- matrix(c(1,-2,.8))
spec <- prepare(fair_impact(),1L,FALSE)
solve_path <- function(x) inspect(Y,matrix(0,3,2),x,TRUE,request,proxy,spec)
ans <- solve_path(st)
A <- matrix(0,3,8)
for (t in 1:3) A[t,2L*(t-1L)+1:4] <- c(.5,-.4,.2,1)
target <- seq(1,8,2)
Q <- diag(8)+2*crossprod(A)
b <- drop(2*crossprod(A,Y))
diag(Q)[target] <- diag(Q)[target]+rho/(1-rho)
b[target] <- b[target]+sqrt(rho)*m/(1-rho)
x <- ans$candidate
stopifnot(max(abs(Q%*%x-b)/(abs(Q)%*%abs(x)+abs(b))) < 1e-10)
near(x[target],m,1e-9)
# Numeric overflow must fail explicitly, with no diagonal fudge factor.
st$target_impact[] <- 1e200
failed <- tryCatch(solve_path(st),error=conditionMessage)
stopifnot(is.character(failed),grepl("Invalid shock precision pivot",failed,fixed=TRUE))

# Replacing the entire history must be independent of the old path even
# when subtraction of that path would swamp the observed target and panel.
st$a[] <- 0
st$target_impact[] <- .5
st$variance <- 1
st$u[] <- 1e16
large <- inspect(matrix(1,3,1),matrix(1,3,2),st,TRUE,
                 list(block="shock", first=1L, dates=4L, normal=numeric(4),
                      log_uniform=-1), impact_spec=spec)
near(large$candidate,c(0,rep(.25,3)))
near(large$factor,rep(.75,3))
near(large$score,rep(.25,3))
