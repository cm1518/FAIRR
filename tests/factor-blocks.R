# Whole-column and shock-transport checks against dense Gaussian laws built
# using impulse perturbations of the original panel and proxy equations.
library(FAIRR)
inspect <- getFromNamespace("fair_factor_joint_check_cpp", "FAIRR")
chain <- getFromNamespace("fair_factor_chain_cpp", "FAIRR")
near <- function(x,y,tol=1e-9) {
  stopifnot(length(x)==length(y), all(abs(as.numeric(x)-as.numeric(y))<tol))
}
set.seed(901743)
check <- function(square, mode, S, readings, H=3L, n=7L) {
  legacy <- mode=="legacy"
  m <- 2L-square
  J <- m+1L
  q <- m+as.integer(readings)
  T <- H+n
  p <- 4L
  shape <- c(2L,J,S)
  slots <- 2L*S
  block <- seq_len(slots)
  Y <- matrix(rnorm(p*n),n)
  z <- rnorm(T)
  Z <- if (readings) matrix(0,n,H+1L) else embed(z,H+1L)
  B <- array(0,shape)
  ix <- (J-1L):J
  B[,ix,1] <- rbind(c(1,.35),c(-.4,.9))
  if (S==2) B[,ix,2] <- rbind(c(.8,.15),c(-.3,1.2))
  fixed <- array(NA_real_,shape)
  direction <- array(0,shape)
  direction[1,J-1L,] <- direction[2,J,] <- 1
  if (mode!="dense") B[1,J,] <- fixed[1,J,] <- 0
  if (legacy) fixed[,1,] <- 0 else {
    if (!square) B[,1,] <- rep(c(-.2,.15),S)
    fixed[2,1,1] <- B[2,1,1]
  }
  free <- is.na(fixed)
  k <- sum(free)
  mu <- if (legacy) numeric(k) else seq(-.2,.3,length.out=k)
  P <- if (legacy) diag(k) else solve(.7*diag(k)+.3)
  spec <- if (!legacy) list(mode=mode, square=square, fixed=matrix(fixed,2L),
                            sign=matrix(direction,2L),mean=mu,precision=P)
  st <- list(alpha=c(.2,-.3,.1,.5),variance=c(.5,.9,1.3,.3),
             loadings=rbind(diag(2),c(.8,-.3),c(.6,.8)),
             u=matrix(rnorm(m*T),T,m),a=array(rnorm(prod(shape),sd=.35),shape),
             b=array(runif(prod(shape),.4,H),shape),c=array(runif(prod(shape),.5,1.8),shape),
             impact=B[,-1,,drop=FALSE])
  if (!legacy) st$target_impact <- matrix(B[,1,],2)
  prox <- NULL
  if (readings) {
    st$target <- z
    st$proxy_mean <- c(.1,-.2)
    st$proxy_omega <- c(.5,1.2)
    st$proxy_rho <- c(.25,.76)
    M <- matrix(rnorm(T*2),T)
    M[1,1] <- M[2,] <- M[T,2] <- NA_real_
    prox <- list(m=M,direction=c(1,-1),reliability=st$proxy_rho,
                 reliability_prior=matrix(1,2,2))
  }
  impacts <- function(x) {
    A <- B
    if (!legacy) A[,1,] <- x$target_impact
    A[,-1,] <- x$impact
    A
  }
  factors <- function(x) {
    v <- cbind(if (readings) x$target else z,x$u)
    f <- matrix(0,n,2L)
    for (s in seq_len(S)) {
      u <- v
      if (S==2) {
        u <- if (s==1L) pmax(u,0) else pmin(u,0)
        u[,-1] <- u[,-1]-c(1,-1)[s]/sqrt(2*pi)
      }
      for (h in 0:H) {
        slopes <- x$a[,,s]*exp(-.5*((h-x$b[,,s])/x$c[,,s])^2)
        if (h==0L) {
          slopes[,-1] <- x$impact[,,s]
          if (!legacy) slopes[,1] <- x$target_impact[,s]
        }
        f <- f+tcrossprod(u[H+seq_len(n)-h,,drop=FALSE],slopes)
      }
    }
    f
  }
  pack <- function(x) as.numeric(t(if (readings) cbind(x$target,x$u) else x$u))
  unpack <- function(x,v) {
    A <- matrix(v,T,q,byrow=TRUE)
    if (readings) x$target <- A[,1]
    x$u <- A[,q-m+seq_len(m),drop=FALSE]
    x
  }
  error <- function(x) sweep(Y-tcrossprod(factors(x),x$loadings),2,x$alpha,"-")
  residual <- function(x) {
    e <- sweep(error(x),2,sqrt(x$variance),"/")
    proxy_error <- NULL
    if (readings) {
      b <- x$proxy_omega*sqrt(x$proxy_rho)*prox$direction
      r <- sweep(prox$m-outer(x$target,b),2,x$proxy_mean,"-")
      proxy_error <- sweep(r,2,x$proxy_omega*sqrt(1-x$proxy_rho),"/")[!is.na(r)]
    }
    c(e,proxy_error,pack(x),x$a,(x$b-H/2)/max(1,H/3),log(x$c/max(1,H/4))/.55,
      chol(P)%*%(impacts(x)[free]-mu))
  }
  check_cache <- function(out,x) {
    near(out$factor,factors(x))
    near(out$score,sweep(error(x),2,x$variance,"/")%*%x$loadings)
    if (!legacy) near(out$deviation,impacts(x)[free]-mu)
    for (name in names(x)) near(out$final[[name]],x[[name]])
  }
  # Each residual is affine in a whole coefficient block, or in a history
  # with a fixed branch per date and shock. Recover A and h by basis vectors.
  gaussian <- function(assign,signs) {
    d <- length(signs)
    base <- residual(assign(numeric(d)))
    X <- vapply(seq_len(d),function(i)
      signs[i]*(residual(assign(diag(signs,d,d)[,i]))-base),numeric(length(base)))
    A <- crossprod(X)
    R <- chol(A)
    mean <- -drop(solve(A,crossprod(X,base)))
    list(A=A,R=R,mean=mean,ld=sum(log(diag(R))),
         marginal=-.5*sum((base+X%*%mean)^2)-sum(log(diag(R))))
  }
  log_q <- function(g,b) g$ld-.5*sum((g$R%*%(b-g$mean))^2)
  shape_vector <- function(x) as.numeric(rbind(
    as.vector(x$b[,j,]-H/2)/max(1,H/3),as.vector(log(x$c[,j,]/max(1,H/4)))/.55))
  beta <- function(x) c(x$a[,j,],impacts(x)[,j,][free[,j,]])
  assign_beta <- function(x,b) {
    x$a[,j,] <- b[block]
    A <- impacts(x)
    A[,j,][free[,j,]] <- b[-block]
    x$impact <- A[,-1,,drop=FALSE]
    if (!legacy) x$target_impact <- matrix(A[,1,],2)
    x
  }
  column <- function(x) c(shape_vector(x),beta(x))
  col_law <- function(x) gaussian(function(v) assign_beta(x,v),rep(1,length(beta(x))))
  history_law <- function(x) gaussian(function(v) unpack(x,v),aux)
  move_A <- function(from,to,g,log_u=-Inf,coef=beta(to)) {
    req <- list(block="column",shock=j-1L,shape=shape_vector(to),
                normal=drop(g$R%*%(coef-g$mean)),log_u=log_u)
    inspect(Y,Z,from,S==1L,req,prox,spec)
  }
  move_B <- function(from,to,log_u=-Inf,params=column(to)) {
    req <- list(block="transport",shock=j-1L,parameters=params,aux=aux,log_u=log_u)
    inspect(Y,Z,from,S==1L,req,prox,spec)
  }

  old <- pack(st)
  # Include a near-zero coordinate, and an auxiliary sign different from the
  # current sign. Auxiliary indicators stay unchanged on the reverse move.
  old[3] <- 1e-7
  st <- unpack(st,old)
  aux <- sign(old)
  aux[2] <- -aux[2]
  origin <- history_law(st)
  changes <- 0L
  for (j in seq_len(J)) {
    trial <- st
    trial$b[,j,] <- st$b[,j,]+rnorm(slots,sd=.2)
    trial$c[,j,] <- st$c[,j,]*exp(rnorm(slots,sd=.15))
    trial <- assign_beta(trial,beta(st)+.025*seq_along(beta(st)))
    g0 <- col_law(st)
    g1 <- col_law(trial)
    ratio <- .5*sum(residual(st)^2-residual(trial)^2)+log_q(g0,beta(st))-log_q(g1,beta(trial))
    out <- move_A(st,trial,g1)
    stopifnot(out$status==0L)
    near(out$mean,g1$mean)
    near(out$precision,g1$A)
    near(out$proposed,column(trial))
    near(out$ratio,ratio)
    near(out$logdet_term,g0$ld-g1$ld)
    # Negative control. Dropping the proposal determinant breaks detailed balance.
    stopifnot(abs((out$ratio-out$logdet_term)-ratio)>1e-7)
    check_cache(out,trial)
    reverse <- move_A(trial,st,g0)
    near(reverse$ratio,-ratio)
    check_cache(reverse,st)
    reject <- if (ratio<0) move_A(st,trial,g1,ratio/2) else move_A(trial,st,g0,-ratio/2)
    stopifnot(reject$status==1L)
    check_cache(reject,if (ratio<0) st else trial)

    dest <- history_law(trial)
    y <- dest$mean+drop(backsolve(dest$R,origin$R%*%(old-origin$mean)))
    proposed <- unpack(trial,y)
    jac <- origin$ld-dest$ld
    extra <- if (S==1L) 0 else sum(plogis(aux*y/.03,log.p=TRUE)-plogis(aux*old/.03,log.p=TRUE))
    ratio <- .5*sum(residual(st)^2-residual(proposed)^2)+jac+extra
    ans <- move_B(st,trial)
    stopifnot(ans$status==0L,ans$flips==sum(old*y<0))
    changes <- changes+ans$flips
    near(ans$old,column(st))
    near(ans$candidate,y)
    near(ans$logdet_term,jac)
    near(ans$auxiliary,extra)
    near(ans$ratio,ratio)
    check_cache(ans,proposed)
    if (S==1L) near(ans$ratio,dest$marginal-origin$marginal)
    # Removing a transport correction must change the acceptance ratio whenever
    # the latent map changes. A fully observed target only shifts its offset.
    if (j>1 || readings) stopifnot(abs((ans$ratio-ans$logdet_term)-ratio)>1e-7)
    if (S==2L && abs(extra)>1e-6) stopifnot(abs((ans$ratio-ans$auxiliary)-ratio)>1e-7)
    rev <- move_B(proposed,st)
    near(rev$ratio,-ratio)
    check_cache(rev,st)
    reject <- if (ratio<0) move_B(st,trial,ratio/2) else move_B(proposed,st,-ratio/2)
    stopifnot(reject$status==1L)
    check_cache(reject,if (ratio<0) st else proposed)

    if (square && S==2L && n>H && mode=="dense") {
      step <- 1e-5
      delta <- diag(length(old))*step
      diff <- function(v) move_B(unpack(st,v),trial)$candidate
      D <- vapply(seq_along(old),function(i)
        (diff(old+delta[,i])-diff(old-delta[,i]))/(2*step),numeric(length(old)))
      near(as.numeric(determinant(D,logarithm=TRUE)$modulus),jac,1e-7)
    }
    if (j==J-1L) {
      bad <- beta(trial)
      bad[slots+1L] <- -1
      for (z0 in list(move_A(st,trial,g1,coef=bad),move_B(st,trial,params=c(shape_vector(trial),bad)))) {
        stopifnot(z0$status==2L)
        check_cache(z0,st)
      }
      if (mode=="dense" && S==2L) {
        # One of the four mixed-sign determinants switches orientation.
        bad[slots+1L] <- .04
        if (square) {
          # The nonzero fixed price impact prevents changing its sign.
          bad <- beta(trial)
          bad[slots+2L] <- .04
          bad[slots+3L] <- .4
        } else bad[slots+2L] <- .4
        for (z0 in list(move_A(st,trial,g1,coef=bad),move_B(st,trial,params=c(shape_vector(trial),bad)))) {
          stopifnot(z0$status==3L)
          check_cache(z0,st)
        }
      }
    }
  }
  if (square && S==2L && mode=="dense" && n>H) {
    # The full sampler updates both kinds of blocks before reflections and
    # scaling. Reconstruct the resulting path, including all delayed effects.
    run <- function(N) {
      set.seed(1268)
      chain(Y,Z,st$loadings,H,N,402L,4L,FALSE,st,FALSE,prox,spec,
            joint_shock=TRUE,joint_parameter=TRUE,square=TRUE,
            column_update=TRUE,transport_update=TRUE)
    }
    warm <- run(402L)
    sample <- run(524L)
    near(sample$final_factor,factors(sample$final))
    for (field in c("column_blocks","transport_blocks")) {
      a <- warm[[field]]
      b <- sample[[field]]
      stopifnot(identical(a$tuning,b$tuning),identical(a$cholesky,b$cholesky),
                all(a$attempted==0),all(b$nonfinite==0),any(b$accepted>0),
                all(b$attempted==b$accepted+b$rejected+b$sign_rejections+
                      b$orientation_rejections+b$singular_rejections+b$nonfinite))
    }
    t <- sample$transport_blocks
    stopifnot(all(sample$column_blocks$attempted==122L),
              sum(t$attempted)==sum((403:524-1L)%%5L==0L),
              all(t$sign_accepted<=t$sign_proposed),all(t$sign_accepted<=t$accepted),
              all(t$flips_accepted<=t$flips_proposed))
  }
  changes
}
crossings <- 0L
for (S in 1:2) {
  check(FALSE,"legacy",S,FALSE)
  check(FALSE,"recursive",S,TRUE)
  check(FALSE,"dense",S,TRUE,H=8L,n=10L) # q=3, full cache extends beyond the short window
  for (proxy in c(FALSE,TRUE)) {
    check(TRUE,"recursive",S,proxy)
    flips <- check(TRUE,"dense",S,proxy)
    if (S==2L) crossings <- crossings+flips
    check(TRUE,"dense",S,proxy,H=5L,n=2L)
  }
}
stopifnot(crossings>0L)

# One observed shock with one factor leaves no latent path. A zero proposed
# contemporaneous slope violates nonsingularity, even for the observed column.
st <- list(alpha=0,variance=1,loadings=matrix(1),u=matrix(0,4,0),
           a=array(.2,c(1,1,1)),b=array(1,c(1,1,1)),c=array(1,c(1,1,1)),
           impact=array(0,c(1,0,1)),target_impact=matrix(.7))
spec <- list(mode="dense",square=TRUE,fixed=matrix(NA_real_),sign=matrix(0),
             mean=0,precision=matrix(1))
run <- function(req) inspect(matrix(1,3,1),matrix(0,3,2),st,TRUE,req,impact_spec=spec)
for (value in c(0,.3)) {
  x <- run(list(block="column",shock=0,shape=c(.5,0),normal=c(.2,value),log_u=-Inf))
  y <- run(list(block="transport",shock=0,parameters=c(.5,0,.2,value),log_u=-Inf))
  stopifnot(x$status==y$status,x$status==if (value==0) 4L else 0L,
            length(y$candidate)==0)
  if (value==0) {
    for (key in names(st)) {
      near(x$final[[key]],st[[key]])
      near(y$final[[key]],st[[key]])
    }
  } else {
    near(y$ratio,-.5*(value^2-.7^2))
    near(y$logdet_term,0)
  }
}
