# Check the inverse and its Jacobian against a direct, dated factor convolution.
# Impact signs are structural slope signs. A negative shock supplies a negative regressor.
library(FAIRR)
chain <- getFromNamespace("fair_factor_chain_cpp", "FAIRR")
invert <- getFromNamespace("fair_factor_invert_cpp", "FAIRR")
site <- getFromNamespace("fair_factor_conditional_cpp", "FAIRR")
set.seed(217043)
H <- 2L
r <- 2L
n <- 8L
Traw <- n + H
z <- rnorm(Traw)
Z <- embed(z, H + 1L)
Y <- matrix(rnorm(n * 3L), n)
near <- function(x, y, tol = 2e-8) {
  stopifnot(length(x) == length(y), all(is.finite(x)), max(abs(x - y)) < tol)
}
fails <- function(expr) inherits(tryCatch(expr, error = identity), "error")
Dplus <- rbind(c(1, .3), c(-.4, .9))
Dminus <- rbind(c(.7, .15), c(-.2, 1.3))
mixed_det <- function(D) {
  branches <- expand.grid(rep(list(seq_len(dim(D)[3L])), r))
  apply(branches, 1, function(s) det(cbind(D[, 1, s[1]], D[, 2, s[2]])))
}
make_case <- function(mode, S) {
  shape <- c(r, r + 1L, S)
  impact <- array(c(Dplus, Dminus)[seq_len(r * r * S)], c(r, r, S))
  fixed <- matrix(NA_real_,r,(r + 1L) * S)
  sign <- matrix(0, nrow(fixed), ncol(fixed))
  for (s in seq_len(S)) {
    offset <- (s - 1L) * (r + 1L)
    fixed[1, offset + 1L] <- 0
    if (mode == "recursive") {
      fixed[1, offset + 3L] <- impact[1, 2, s] <- 0
      sign[cbind(1:r, offset + 1L + (1:r))] <- 1
    }
  }
  st <- list(alpha=c(.2, -.4, .5), variance=c(.8, .5, 1.2),
             loadings=rbind(diag(r), c(.6, -.5)),
             a=array(rnorm(prod(shape),sd=.45),shape),
             b=array(runif(prod(shape),0,H),shape), c=array(rep(.9,prod(shape)),shape),
             u=rbind(matrix(rnorm(H*r),H), matrix(rep(c(.6,.8,-.9,-.7,.5,-.6,-.7,.8),2L),
                                                     n, r, byrow=TRUE)),
             impact=impact, target_impact=matrix(c(0,.4,0,-.25)[seq_len(r*S)],r))
  k <- sum(is.na(fixed))
  spec <- list(mode=mode, fixed=fixed, sign=sign, mean=numeric(k), precision=diag(k))
  list(state=st, spec=spec)
}
forward <- function(st, target=z) {
  S <- dim(st$a)[3]
  out <- matrix(0, n, r)
  for (t in seq_len(n)) for (h in 0:H) {
    time <- H+t-h
    for (j in 0:r) for (s in seq_len(S)) {
      x <- if (j == 0L) target[time] else st$u[time,j]
      if (S == 2L) {
        x <- if (s == 1L) max(x,0) else min(x,0)
        if (j > 0L) x <- x - c(1,-1)[s]/sqrt(2*pi)
      }
      w <- if (h > 0L) {
        st$a[,j+1,s]*exp(-.5*((h-st$b[,j+1,s])/st$c[,j+1,s])^2)
      } else if (j == 0L) st$target_impact[,s] else st$impact[,j,s]
      out[t,] <- out[t,] + w*x
    }
  }
  out
}
for (mode in c("recursive","dense")) for (S in 1:2) {
  case <- make_case(mode,S)
  st <- case$state
  comp <- function(s) chain(Y,Z,s$loadings,H,0L,0L,1L,S==1L,s,FALSE,impact_spec=case$spec)
  f <- forward(st)
  near(comp(st)$final_factor, f)
  result <- invert(Y,Z,st,f,S==1L,impact_spec=case$spec)
  near(result$u, st$u)
  current <- which(row(st$u)>H)
  jac <- vapply(current, function(i) {
    hi <- lo <- st
    hi$u[i] <- hi$u[i] + 1e-5
    lo$u[i] <- lo$u[i] - 1e-5
    as.numeric(forward(hi)-forward(lo))/(2e-5)
  },numeric(n*r))
  logdet <- as.numeric(determinant(jac, logarithm=TRUE)$modulus)
  near(result$log_abs_det, logdet)
  near(result$log_path_kernel, -.5*sum(st$u[current]^2)-logdet)
  boundary <- st
  boundary$u[H + c(2,3),] <- rbind(c(0,.4),c(-.4,0))
  near(invert(Y,Z,boundary,forward(boundary),S==1L,impact_spec=case$spec)$u,boundary$u)

  # During sweeps the cached factors must agree with an independent rebuild.
  run <- chain(Y,Z,st$loadings,H,30L,0L,1L,S==1L,st,TRUE,impact_spec=case$spec)
  near(run$final_factor,forward(run$final))
  stopifnot(all(run$draws$target_impact[1,,,drop=FALSE]==0))
}

case <- make_case("dense",2L)
bad <- case$state
bad$impact[,,1] <- rbind(c(1,2),c(.1,1))
bad$impact[,,2] <- rbind(c(1,.1),c(2,1))
near(mixed_det(bad$impact),c(.8,-3,.99,.8))
stopifnot(fails(invert(Y,Z,bad,forward(bad),FALSE,impact_spec=case$spec)))
bad$impact[,,2] <- cbind(c(1,1),c(1,1))
stopifnot(fails(invert(Y,Z,bad,forward(bad),FALSE,impact_spec=case$spec)))
# Both signs of determinant are admissible. Swapping receiving rows reverses
# all four determinants while preserving one-to-one inversion.
negative <- case$state
negative$impact <- negative$impact[2:1,,,drop=FALSE]
stopifnot(all(mixed_det(negative$impact)<0))
near(invert(Y,Z,negative,forward(negative),FALSE,impact_spec=case$spec)$u,negative$u)

# Full target sign conditional, with missing proxy readings, integrated without
# the sampler's factor scores or analytic truncation probabilities.
st <- case$state
st$target <- z
st$proxy_mean <- c(.2,-.1)
st$proxy_omega <- c(1.1,.8)
st$proxy_rho <- c(.25,.55)
m <- cbind(z+rnorm(Traw),-z+rnorm(Traw))
m[5L,1] <- NA_real_
proxy <- getFromNamespace("fair_proxy_prepare","FAIRR")(fair_proxy(
  m,reliability=st$proxy_rho,direction=c(1,-1),center=0,scale=1))
for (date in c(1L,5L,Traw)) {
  logjoint <- function(x) {
    target <- z
    target[date] <- x
    predicted <- sweep(tcrossprod(forward(st,target),st$loadings),2,st$alpha,"+")
    reading_mu <- st$proxy_mean+c(1,-1)*st$proxy_omega*sqrt(st$proxy_rho)*x
    reading_sd <- st$proxy_omega*sqrt(1-st$proxy_rho)
    -.5*(x^2+sum(sweep((Y-predicted)^2,2,st$variance,"/"))+
           sum(((m[date,]-reading_mu)/reading_sd)^2,na.rm=TRUE))
  }
  base <- logjoint(0)
  probability <- function(x) exp(vapply(x,logjoint,numeric(1))-base)
  mass <- c(integrate(probability,0,Inf)$value,integrate(probability,-Inf,0)$value)
  ans <- site(Y,Z,st,FALSE,date,0L,proxy,impact_spec=case$spec)
  near(ans$prob_positive,mass[1]/sum(mass))
}
near(invert(Y,Z,st,forward(st),FALSE,proxy=proxy,impact_spec=case$spec)$u,st$u)

# A dense asymmetric background with no orientation restriction admits both
# D+ and D- positive or both negative. An entry-at-a-time chain gets stuck.
set.seed(146823)
one <- list(mode="dense", fixed=matrix(NA_real_,1,4), sign=matrix(0,1,4),
            mean=numeric(4), precision=diag(4))
reflected <- chain(Y[,1,drop=FALSE], Z, matrix(1,1,1), H, 160L, 0L, 1L,
                   FALSE, impact_spec=one)
orientation <- sign(reflected$draws$impact[1,1,1,])
stopifnot(all(orientation==sign(reflected$draws$impact[1,1,2,])),
          length(unique(orientation))==2L, reflected$impact_diagnostics[["reflection_accepted"]]>0)

# A signed, all-positive background with fixed unit diagonals cannot use a
# shock reflection. Off-diagonal products on either side of one give opposite
# determinant orientations. Only a multi-entry proposal can link them.
set.seed(5377)
Ysmall <- matrix(rnorm(6),3,2)
Zsmall <- embed(rnorm(4),2)
fixed <- matrix(NA_real_,2,6)
initial <- means <- signs <- matrix(0,2,6)
for (columns in list(2:3,5:6)) {
  own <- cbind(1:2,columns)
  fixed[own] <- 1
  initial[,columns] <- .5
  initial[own] <- 1
  signs[,columns] <- 1
  means[,columns] <- 1.02
}
blocked <- list(mode="dense",fixed=fixed,initial=initial,sign=signs,
                mean=means[is.na(fixed)],precision=diag(sum(is.na(fixed))))
set.seed(3214)
global <- chain(Ysmall,Zsmall,diag(2),1L,4000L,200L,4L,FALSE,save_states=FALSE,impact_spec=blocked)
bg <- global$draws$impact
stopifnot(length(unique(sign(1-bg[2,1,1,]*bg[1,2,1,])))==2L,
          global$impact_diagnostics[["joint_accepted"]]>0,
          global$impact_diagnostics[["reflection_accepted"]]==0)

# With three shocks, a column shared by both branches needs only one inverse
# per sign choice for the other two. All eight economic sign patterns still
# recover, including negative realizations of the shared shock.
T3 <- 9L
Z3 <- matrix(0,T3-1L,2L)
Y3 <- matrix(0,T3-1L,3L)
spec3 <- list(mode="dense",fixed=matrix(NA_real_,3,8),sign=matrix(0,3,8),
              mean=numeric(24),precision=diag(24))
st3 <- chain(Y3,Z3,diag(3),1L,0L,0L,1L,FALSE,impact_spec=spec3)$final
st3$a[] <- st3$target_impact[] <- 0
Dp <- rbind(c(.85,.15,-.2),c(.1,.9,.1),c(.12,-.14,.75))
Dn <- rbind(c(.65,.25,-.2),c(-.1,.8,.1),c(.22,-.35,.75))
st3$impact <- array(c(Dp,Dn),c(3,3,2))
u <- as.matrix(expand.grid(c(-.7,.5),c(-.6,.8),c(-.3,.9)))
st3$u[-1,] <- u
F3 <- (pmax(u,0)-1/sqrt(2*pi)) %*% t(Dp) + (pmin(u,0)+1/sqrt(2*pi)) %*% t(Dn)
near(invert(Y3,Z3,st3,F3,FALSE,impact_spec=spec3)$u,st3$u)
check3 <- chain(Y3,Z3,diag(3),1L,0L,0L,1L,FALSE,st3,impact_spec=spec3)
near(check3$final_factor,F3)
stopifnot(check3$impact_diagnostics[["dense_branches"]]==4L)

# A target observed only at the final date can change only the final
# innovation in a fixed-path impact move. Long unstable inversions used
# to corrupt earlier shocks even though the implied change was zero.
n <- 160L
set.seed(419)
u <- rnorm(n+1L)
Y <- matrix(.1*u[-1] + 1.3*u[-length(u)], n)
Z <- embed(c(rep(0, n), .01), 2L)
st <- list(alpha=0, variance=.02, loadings=matrix(1), u=matrix(u),
           a=array(c(0,1.3), c(1,2,1)), b=array(1,c(1,2,1)), c=array(1,c(1,2,1)),
           impact=array(.1,c(1,1,1)), target_impact=matrix(.1))
for (mode in c("recursive","dense")) {
  spec <- list(mode=mode, fixed=matrix(c(NA_real_,.1),1), sign=matrix(c(0,1),1),
               mean=0, precision=matrix(1))
  set.seed(72)
  ans <- chain(Y,Z,st$loadings,1L,100L,0L,1L,TRUE,st,TRUE,impact_spec=spec)
  stopifnot(ans$interweaving["impact","accepted"] > 75L)
  f <- ans$draws
  beta <- f$a[1,2,1,]*exp(-.5*((1-f$b[1,2,1,])/f$c[1,2,1,])^2)
  path <- .1*f$u[-1,1,]+sweep(f$u[1:n,1,],2,beta,"*")
  path[n,] <- path[n,]+.01*f$target_impact[1,1,]
  stopifnot(min(abs(beta)) > .13, max(abs(path - f$factor[,1,])) < 1e-10)
}
