# Independent joint MH calculation. Construct both Gaussian proposals by
# evaluating the full panel and prior residuals at zero and unit slopes.
library(FAIRR)
inspect <- getFromNamespace("fair_factor_joint_check_cpp", "FAIRR")
chain <- getFromNamespace("fair_factor_chain_cpp", "FAIRR")
set.seed(763810)
H <- 5L
n <- 13L
z <- rnorm(n+H)
Z <- embed(z,H+1L)
Y <- matrix(rnorm(3*n),n)
near <- function(x,y) {
  stopifnot(length(x)==length(y), all(is.finite(x)), all(abs(as.numeric(x)-as.numeric(y))<1e-10))
}

check_model <- function(mode,S) {
  legacy <- mode=="legacy"
  d <- c(2,3,S)
  B <- array(0,d)
  B[,,1] <- rbind(c(-.3,1,.35),c(.25,.4,.9))
  if (S==2) B[,,2] <- rbind(c(-.1,.8,.15),c(.15,.3,1.2))
  fixed <- array(NA_real_,d)
  direction <- array(0,d)
  direction[1,2,] <- direction[2,3,] <- 1
  if (mode!="dense") fixed[1,3,] <- B[1,3,] <- 0
  if (legacy) fixed[,1,] <- B[,1,] <- 0 else {
    fixed[2,1,1] <- B[2,1,1] # Nonzero fixed value on only one branch
    direction[1,1,] <- -1
    fixed[2,2,] <- B[2,2,] # All impacts fixed for this pair
  }
  free <- is.na(fixed)
  size <- sum(free)
  mean0 <- if (legacy) numeric(size) else seq(-.3,.7,length.out=size)
  P <- if (legacy) diag(size) else solve(.7*diag(size)+.3)
  spec <- if (!legacy) list(mode=mode,fixed=matrix(fixed,2),sign=matrix(direction,2),
                            mean=mean0,precision=P)
  st <- list(alpha=c(.2,-.3,.1), variance=c(.6,.9,1.3), loadings=rbind(diag(2),c(.8,-.3)),
             u=matrix(rnorm((n+H)*2),n+H), a=array(rnorm(prod(d),sd=.4),d),
             b=array(runif(prod(d),1,4),d), c=array(runif(prod(d),.6,1.8),d),
             impact=B[,-1,,drop=FALSE])
  if (!legacy) st$target_impact <- matrix(B[,1,],2)
  impacts <- function(x) {
    out <- B
    out[,-1,] <- x$impact
    if (!legacy) out[,1,] <- x$target_impact
    out
  }
  deviation <- function(x) impacts(x)[free]-mean0
  forward <- function(x) {
    F <- matrix(0,n,2)
    for (j in 0:2) for (s in seq_len(S)) {
      v <- if (j==0) z else x$u[,j]
      if (S==2) {
        v <- if (s==1) pmax(v,0) else pmin(v,0)
        if (j>0) v <- v-c(1,-1)[s]/sqrt(2*pi)
      }
      for (i in 1:2) {
        w <- x$a[i,j+1,s]*exp(-.5*((0:H-x$b[i,j+1,s])/x$c[i,j+1,s])^2)
        if (j>0) w[1] <- x$impact[i,j,s] else if (!legacy) w[1] <- x$target_impact[i,s]
        F[,i] <- F[,i]+as.numeric(tail(filter(v,w,sides=1),n))
      }
    }
    F
  }
  error <- function(x) sweep(Y-tcrossprod(forward(x),x$loadings),2,x$alpha,"-")
  residual <- function(x) c(sweep(error(x),2,sqrt(x$variance),"/"),
                            x$a,(x$b-H/2)/(H/3),log(x$c/(H/4))/.55,chol(P)%*%deviation(x))
  shape <- function(x) as.numeric(rbind((x$b[i,j+1,]-H/2)/(H/3),log(x$c[i,j+1,]/(H/4))/.55))
  coef <- function(x) c(x$a[i,j+1,],impacts(x)[i,j+1,][use])
  assign_coef <- function(x,v) {
    x$a[i,j+1,] <- v[seq_len(S)]
    if (any(use)) {
      if (j>0) x$impact[i,j,use] <- v[-seq_len(S)] else x$target_impact[i,use] <- v[-seq_len(S)]
    }
    x
  }
  gaussian <- function(x) {
    k <- length(coef(x))
    base <- residual(assign_coef(x,numeric(k)))
    X <- vapply(seq_len(k),function(col) residual(assign_coef(x,diag(k)[,col]))-base,numeric(length(base)))
    A <- crossprod(X)
    m <- -drop(solve(A,crossprod(X,base)))
    R <- chol(A)
    list(A=A,m=m,R=R,logdet=sum(log(diag(R))))
  }
  log_q <- function(g,v) g$logdet-.5*sum((g$R%*%(v-g$m))^2)
  for (i in 1:2) for (j in 0:2) {
    use <- free[i,j+1,]
    proposed <- st
    proposed$b[i,j+1,] <- st$b[i,j+1,]+rnorm(S,sd=.25)
    proposed$c[i,j+1,] <- st$c[i,j+1,]*exp(rnorm(S,sd=.1))
    g0 <- gaussian(st)
    g1 <- gaussian(proposed)
    v <- coef(st)+.015*seq_along(coef(st))
    proposed <- assign_coef(proposed,v)
    ratio <- .5*sum(residual(st)^2-residual(proposed)^2)+log_q(g0,coef(st))-log_q(g1,v)
    # Choose the Gaussian noise to reach a specified slope vector. Set the
    # uniform threshold to zero to test acceptance independent of MH odds.
    move <- function(from,to,g,beta=coef(to),log_u=-Inf) {
      request <- list(block="parameter",factor=i,shock=j,shape=shape(to),
                      normal=drop(g$R%*%(beta-g$m)),log_u=log_u)
      inspect(Y,Z,from,S==1,request,impact_spec=spec)
    }
    check_cache <- function(x,expected) {
      near(x$factor,forward(expected))
      near(x$score,sweep(error(expected),2,expected$variance,"/")%*%expected$loadings)
      if (!legacy) near(x$deviation,deviation(expected))
      for (key in names(expected)) near(x$final[[key]],expected[[key]])
    }
    ans <- move(st,proposed,g1)
    stopifnot(ans$status==0L)
    near(ans$mean,g1$m)
    near(ans$precision,g1$A)
    near(ans$proposed,v)
    near(ans$logdet_term,g0$logdet-g1$logdet)
    near(ans$ratio,ratio)
    check_cache(ans,proposed)
    # For nonzero correlation use the full conditional forward/reverse
    # proposal densities, including the two different volume corrections.
    for (rho in c(.25,.98)) {
      eps <- function(x,gx,y,gy) drop((gy$R%*%(coef(y)-gy$m)-
                            rho*gx$R%*%(coef(x)-gx$m))/sqrt(1-rho^2))
      coupled <- function(x,gx,y,gy) {
        e <- eps(x,gx,y,gy)
        rev <- eps(y,gy,x,gx)
        lr <- .5*sum(residual(x)^2-residual(y)^2)+gx$logdet-gy$logdet+
          .5*sum(e^2-rev^2)
        result <- inspect(Y,Z,x,S==1,list(block="parameter",factor=i,shock=j,shape=shape(y),
                          normal=e,log_u=-Inf,rho=rho),impact_spec=spec)
        stopifnot(result$status==0)
        near(result$ratio,lr)
        near(result$proposed,coef(y))
        check_cache(result,y)
      }
      coupled(st,g0,proposed,g1)
      coupled(proposed,g1,st,g0)
    }
    reverse <- move(proposed,st,g0)
    near(reverse$ratio,-ratio)
    check_cache(reverse,st)
    reject <- if (ratio<0) move(st,proposed,g1,log_u=ratio/2) else
                            move(proposed,st,g0,log_u=-ratio/2)
    stopifnot(reject$status==1L)
    check_cache(reject,if (ratio<0) st else proposed)
    if (i==1 && j==1) {
      v[S+1] <- -1
      reject <- move(st,proposed,g1,v)
      stopifnot(reject$status==2L)
      check_cache(reject,st)
      if (mode=="dense" && S==2) {
        v[S+1] <- .01 # Flips only the determinants with the first positive column
        reject <- move(st,proposed,g1,v)
        stopifnot(reject$status==3L)
        check_cache(reject,st)
      }
    }
  }
  # Adaptation stops at warmup and diagnostics count each post-warmup attempt.
  run <- function(iter) {
    set.seed(876)
    chain(Y,Z,st$loadings,H,iter,75L,1L,S==1L,st,FALSE,impact_spec=spec,joint_parameter=TRUE)
  }
  warm <- run(75L)$parameter_blocks
  fit <- run(105L)
  stats <- fit$parameter_blocks
  stopifnot(all(warm$attempted==0), all(stats$attempted==30),
            all(stats$accepted+stats$rejected+stats$sign_rejections+
                stats$orientation_rejections+stats$singular_rejections+stats$nonfinite==30),
            any(stats$accepted>0), all(stats$nonfinite==0),
            identical(stats$tuning,warm$tuning), identical(stats$shape_cholesky,warm$shape_cholesky),
            all(impacts(fit$final)[!free]==fixed[!free]))
  for (i in 1:2) for (j in 1:3) {
    root <- stats$shape_cholesky[,,i,j]
    stopifnot(all(root[upper.tri(root)]==0), all(diag(root)>0))
  }
  near(fit$final_factor,forward(fit$final))
}
for (mode in c("legacy","recursive","dense")) for (S in 1:2) check_model(mode,S)

# With a zero shock path, an independent standard normal prior and zero
# Gaussian noise, the candidate background slope is exactly zero. This
# forces a singular dense impact and must leave both coefficients unchanged.
st <- list(alpha=0,variance=1,loadings=matrix(1),u=matrix(0,n+H,1),
           a=array(.25,c(1,2,1)),b=array(2,c(1,2,1)),c=array(1,c(1,2,1)),
           impact=array(1,c(1,1,1)),target_impact=matrix(.4))
spec <- list(mode="dense",fixed=matrix(NA_real_,1,2),sign=matrix(0,1,2),
             mean=numeric(2),precision=diag(2))
request <- list(block="parameter",factor=1L,shock=1L,shape=c(0,0),normal=c(0,0),log_u=-Inf)
for (status in 4:5) {
  if (status==5) request$shape[2] <- 1e4 # overflowing width
  ans <- inspect(Y[,1,drop=FALSE],Z,st,TRUE,request,impact_spec=spec)
  stopifnot(ans$status==status)
  for (key in names(st)) near(ans$final[[key]],st[[key]])
}
