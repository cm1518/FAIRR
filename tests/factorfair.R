# Independent checks on the compiled factor sampler's forward map, shock update
# and its linear-Gaussian limit. All state-space covariances use finite-MA
# presample innovations with identity variance.
library(FAIRR)
chain_cpp <- getFromNamespace("fair_factor_chain_cpp","FAIRR")
conditional_cpp <- getFromNamespace("fair_factor_conditional_cpp","FAIRR")
errors <- numeric()
check <- function(label, a, b, tol=1e-9) {
  stopifnot(length(a)==length(b))
  err <- max(abs(a-b))
  if (!is.finite(err) || err>tol) stop(label," discrepancy ",err)
  errors[label] <<- err
}
set.seed(434)
n <- 5L
p <- 4L
r <- 2L
H <- 2L
Traw <- n+H
z <- c(-1.2,.3,.1,-.7,1.1,-.3,.6)
Z <- embed(z,H+1L)
Y <- matrix(rnorm(n*p),n,p)
make_state <- function(S) {
  dims <- c(r,r+1L,S)
  impact <- array(0,c(r,r,S))
  for (s in seq_len(S)) impact[,,s] <- matrix(c(1,.23*s,0,.8+.1*s),r,r)
  list(alpha=c(.2,-.5,.3,.8),variance=c(.2,.5,.7,.4),
       loadings=rbind(diag(r),c(.7,.3),c(-.4,.6)),impact=impact,
       u=matrix(rnorm(Traw*r),Traw,r), a=array(rnorm(prod(dims)),dims),
       b=array(runif(prod(dims),0,H),dims), c=array(runif(prod(dims),.6,1.4),dims))
}

coeff <- function(st,j,s,h) {
  if (j>0 && h==0) return(st$impact[,j,s])
  st$a[,j+1L,s]*exp(-.5*((h-st$b[,j+1L,s])/st$c[,j+1L,s])^2)
}
ref_factor <- function(st,S) {
  F <- matrix(0,n,r)
  for (k in seq_len(Traw)) for (h in 0:H) {
    t <- k+h-H
    if(t < 1L || t>n) next
    for (j in 0:r) for (s in seq_len(S)) {
      raw <- if(j==0) z[k] else st$u[k,j]
      v <- if(S==1) raw else if(s==1) max(raw,0) else min(raw,0)
      if(S==2 && j>0) v <- v - (if(s==1) 1 else -1)/sqrt(2*pi)
      F[t,] <- F[t,]+v*coeff(st,j,s,h)
    }
  }
  F
}
compiled_factor <- function(st,S) {
  chain_cpp(Y,Z,st$loadings,H,0L,0L,1L,S==1L,st,FALSE)$final_factor
}
tau <- make_state(2L)
check("asymmetric_forward",compiled_factor(tau,2L),ref_factor(tau,2L))
# On each side, the panel mean is affine in the selected innovation. Integrate
# the density calculated from the independent forward model and normal prior.
for (date in c(1L,H+2L,Traw)) {
  j <- 2L
  residual <- function(x) {
    st <- tau
    st$u[date,j] <- x
    mu <- sweep(tcrossprod(ref_factor(st,2L),st$loadings),2,st$alpha,"+")
    sweep(Y-mu,2,sqrt(st$variance),"/")
  }
  zero <- residual(0)
  slopes <- list(zero-residual(1),residual(-1)-zero)
  logdens <- function(x,s) -.5*(x^2+sum((zero-x*slopes[[s]])^2))
  value <- function(x,s) exp(vapply(x,logdens,numeric(1),s=s)-logdens(0,1))
  mass <- c(integrate(value,0,Inf,s=1,rel.tol=1e-11)$value,
            integrate(value,-Inf,0,s=2,rel.tol=1e-11)$value)
  ans <- conditional_cpp(Y,Z,tau,FALSE,date,j)
  check(paste0("conditional_sign_date",date),ans$prob_positive,mass[1]/sum(mass))
  check(paste0("conditional_precision_date",date),ans$precision,
        vapply(slopes,function(s)1+sum(s^2),numeric(1)))
  check(paste0("conditional_linear_date",date),ans$linear,vapply(slopes,function(s)sum(s*zero),numeric(1)))
}

st <- make_state(1L)
check("symmetric_forward",compiled_factor(st,1L),ref_factor(st,1L))
# A perturbation of a current innovation changes future factors. Numerically
# differentiate the complete map, conditioning on the same presample history.
invert_cpp <- getFromNamespace("fair_factor_invert_cpp","FAIRR")
for (sides in 1:2) {
  state <- if (sides==1L) st else tau
  f <- ref_factor(state,sides)
  inv <- invert_cpp(Y,Z,state,f,sides==1L)
  current <- which(row(state$u)>H)
  check(paste0("inverse_innovations_",sides),inv$u,state$u)
  jac <- vapply(current,function(i) {
    delta <- min(1e-5,abs(state$u[i])/2)
    hi <- lo <- state
    hi$u[i] <- hi$u[i]+delta
    lo$u[i] <- lo$u[i]-delta
    as.numeric(ref_factor(hi,sides)-ref_factor(lo,sides))/(2*delta)
  },numeric(n*r))
  logdet <- as.numeric(determinant(jac,logarithm=TRUE)$modulus)
  check(paste0("inverse_log_jacobian_",sides),inv$log_abs_det,logdet,1e-8)
  check(paste0("inverse_path_log_density_",sides),inv$log_path_kernel,
        -.5*sum(state$u[current]^2)-logdet,1e-8)
}
equal_sides <- st
for (key in c("a","b","c","impact")) {
  dm <- dim(st[[key]])
  equal_sides[[key]] <- array(rep(st[[key]],2L),c(dm[1:2],2L))
}
check("equal_signed_maps",compiled_factor(equal_sides,2L),compiled_factor(st,1L))
sampled <- chain_cpp(Y,Z,tau$loadings,H,12L,4L,2L,FALSE,tau,TRUE)
check("last_factor_matches_fresh_convolution",sampled$final_factor,ref_factor(sampled$final,2L))
zero <- st
zero$u[] <- 0
offset <- sweep(tcrossprod(compiled_factor(zero,1L),st$loadings),2,st$alpha,"+")
pack <- function(x) as.numeric(t(x))
# Build the marginal covariance from the actual compiled mean's unit responses.
W <- vapply(seq_along(zero$u), function(k) {
  impulse <- zero
  impulse$u[k] <- 1
  pack(tcrossprod(compiled_factor(impulse,1L)-compiled_factor(zero,1L),st$loadings))
}, numeric(n*p))
v <- pack(Y-offset)
Sigma <- tcrossprod(W)+diag(rep(st$variance,n))
marginal <- function(x,V) {
  U <- chol(V)
  -.5*(length(x)*log(2*pi)+2*sum(log(diag(U)))+sum(forwardsolve(t(U),x)^2))
}
dense_loglik <- marginal(v,Sigma)
smoothed_u <- as.numeric(crossprod(W,solve(Sigma,v)))
post_cov <- diag(ncol(W))-crossprod(W,solve(Sigma,W))
# Independent Kalman filter and Rauch-Tung-Striebel smoother in lag-stack order.
q <- r*(H+1L)
A <- matrix(0,q,q)
A[(r+1):q,seq_len(q-r)] <- diag(q-r)
Q <- diag(c(rep(1,r),rep(0,q-r)))
C <- st$loadings %*% do.call(cbind,lapply(0:H,function(h) {
  sapply(seq_len(r),function(j)coeff(st,j,1L,h))
}))
D <- diag(st$variance)
mu <- numeric(q)
P <- diag(q)
loglik <- 0
pred <- filt <- vector("list",n)
for (i in seq_len(n)) {
  pred[[i]] <- list(m=mu,P=P)
  innov <- as.numeric(Y[i,]-offset[i,]-C%*%mu)
  V <- C%*%P%*%t(C)+D
  loglik <- loglik+marginal(innov,V)
  gain <- P%*%t(C)%*%solve(V)
  mu <- as.numeric(mu+gain%*%innov)
  update <- diag(q)-gain%*%C
  P <- update%*%P%*%t(update)+gain%*%D%*%t(gain)
  filt[[i]] <- list(m=mu,P=P)
  mu <- as.numeric(A%*%mu)
  P <- A%*%P%*%t(A)+Q
}
check("symmetric_marginal_loglik",dense_loglik,loglik)
smoother <- filt
for (i in (n-1L):1L) {
  G <- filt[[i]]$P%*%t(A)%*%solve(pred[[i+1L]]$P)
  smoother[[i]] <- list(m=filt[[i]]$m+G%*%(smoother[[i+1L]]$m-pred[[i+1L]]$m),
    P=filt[[i]]$P+G%*%(smoother[[i+1L]]$P-pred[[i+1L]]$P)%*%t(G))
}
for (i in seq_len(n)) {
  k <- as.vector(outer(0:(r-1)*Traw,H+i-0:H,"+"))
  check(paste0("smoothed_mean_t",i),smoothed_u[k],smoother[[i]]$m)
  check(paste0("smoothed_cov_t",i),post_cov[k,k],smoother[[i]]$P)
}
# The banded solver uses date-major coordinates. Returning its u matrix
# restores the innovation-major ordering of the smoother reference above.
oracle <- getFromNamespace("fair_factor_joint_check_cpp", "FAIRR")
get_path <- function(z) oracle(Y,Z,st,TRUE,list(block="shock",first=1L,dates=Traw,
                                               normal=z,log_uniform=-1))$state$u
mu0 <- get_path(numeric(r*Traw))
directions <- diag(r*Traw)
root <- vapply(seq_len(r*Traw), function(i) as.numeric(get_path(directions[,i])-mu0),
               numeric(r*Traw))
check("joint_smoother_mean",as.numeric(mu0),smoothed_u,1e-10)
check("joint_smoother_cov",tcrossprod(root),post_cov,1e-10)
out <- Sys.getenv("FAIR_FACTOR_CHECKS_OUT")
if (nzchar(out)) write.csv(data.frame(test=names(errors),max_abs_difference=unname(errors)),out,row.names=FALSE)
