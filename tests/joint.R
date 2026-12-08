# Deterministic target, sign-convention and wrapper regression checks.
suppressPackageStartupMessages(library(FAIRR))
suppressPackageStartupMessages(library(rstan))

checks <- list()
compare <- function(label, actual, expected, tolerance = 1e-8) {
  actual <- as.numeric(actual)
  expected <- as.numeric(expected)
  stopifnot(length(actual) == length(expected), length(actual) > 0L)
  error <- max(abs(actual - expected))
  if (!is.finite(error) || error > tolerance) stop(label, ": maximum difference ", error)
  checks[[length(checks) + 1L]] <<- data.frame(check = label, max_error = error)
}

# Independently generate the signal by accumulating each impulse forward in time.
curves <- function(d, p) {
  out <- matrix(0, d$S, d$H + 1L)
  for (s in seq_len(d$S)) for (k in seq_len(d$K)) {
    out[s, ] <- out[s, ] + p$a[s,k] * exp(-0.5 * ((0:d$H - p$b[s,k]) / p$c[s,k])^2)
  }
  out
}
signal <- function(z, psi) {
  mu <- numeric(length(z))
  for (i in seq_along(z)) {
    dates <- i:min(length(z), i + ncol(psi) - 1L)
    s <- if (nrow(psi) == 2L && z[i] < 0) 2L else 1L
    mu[dates] <- mu[dates] + z[i] * psi[s, seq_along(dates)]
  }
  mu
}

model <- getFromNamespace("stanmodels", "FAIRR")$FAIRjoint
z <- c(1.2, -.7, .8, 0, -1, 0, 0, .5, 0, 0, 0, 0, -.9)
H <- 4L
dates <- seq.int(H + 1L, length(z))
y <- sin(dates / 2) + dates / 13
fixed_fit <- function(d, p) rstan::sampling(model, data = d, init = list(p), seed = 907L,
  chains = 1, iter = 1, warmup = 0, algorithm = "Fixed_param", refresh = 0)
lp <- function(fit, p, adjust = FALSE) rstan::log_prob(fit, rstan::unconstrain_pars(fit, p),
                                                       adjust_transform = adjust)
for (K in 1:2) for (S in 1:2) {
  lags <- array(0, dim = c(S, length(y), H + 1L))
  lags[1,,] <- embed(if (S == 1L) z else pmax(z, 0), H + 1L)
  if (S == 2L) lags[2,,] <- embed(pmin(z, 0), H + 1L)
  d <- list(S = S, K = K, N = length(y), H = H, Y = y, Z_lags = lags,
            sigma_scale = 1.25, sdpar = .72, prior_a = as.array(c(.6,-.4)[1:K]),
            prior_b = as.array(c(.3,2.8)[1:K]), prior_c = as.array(c(.85,1.2)[1:K]))
  params <- function(v, shift) outer(seq_len(S) - 1, as.numeric(v), function(s, v) v + s * shift)
  p <- list(a = params(d$prior_a, -.32), b = params(d$prior_b, .38),
            c = params(d$prior_c, -.14), sigma = .88)
  truth_lp <- function(q) {
    mu <- signal(z, curves(d, q))[dates]
    value <- sum(dnorm(y, mu, q$sigma, log = TRUE)) + dexp(q$sigma, 1/d$sigma_scale, log = TRUE)
    for (s in seq_len(S)) {
      value <- value + sum(dnorm(q$a[s,], d$prior_a, d$sigma_scale, log = TRUE)) +
        sum(dnorm(q$b[s,], d$prior_b, d$sdpar, log = TRUE)) +
        sum(dnorm(q$c[s,], d$prior_c, d$sdpar, log = TRUE))
    }
    value
  }
  label <- paste0("K",K,"/S",S,"/")
  fit <- fixed_fit(d, p)
  compare(paste0(label, "curves"), rstan::extract(fit, "psi")$psi[1,,], curves(d,p))
  actual <- expected <- numeric()
  for (par in names(p)) for (j in seq_along(p[[par]])) {
    q <- p
    q[[par]][j] <- q[[par]][j] + .13
    actual <- c(actual, lp(fit, q) - lp(fit, p))
    expected <- c(expected, truth_lp(q) - truth_lp(p))
  }
  compare(paste0(label, "joint_density"), actual, expected)
  jac <- log(p$sigma) + sum(log(p$c))
  if (K == 2) jac <- jac + sum(log(p$b[,2] - p$b[,1]))
  compare(paste0(label, "jacobian"), lp(fit,p,TRUE) - lp(fit,p), jac)
  mu <- signal(z, curves(d,p))[dates]
  change <- numeric(length(y))
  for (t in seq_along(y)) {
    shifted <- d
    shifted$Y[t] <- y[t] + 1
    change[t] <- lp(fixed_fit(shifted, p), p) - lp(fit, p)
  }
  compare(paste0(label, "overlapping_impulses_by_date"), change,
          dnorm(y + 1,mu,p$sigma,log=TRUE) - dnorm(y,mu,p$sigma,log=TRUE))
  if (S == 1L) {
    symmetric_change <- change
  } else {
    for (par in c("a","b","c")) p[[par]][2,] <- p[[par]][1,]
    shifted <- d
    shifted$Y <- y + 1
    compare(paste0(label, "symmetric_limit"), lp(fixed_fit(shifted,p),p) - lp(fit,p),
            sum(symmetric_change))
  }
}

# Observe the actual Stan payload and draws from the exported functions.
capture <- new.env(parent = emptyenv())
save_fit <- quote({
  capture <- get("capture", .GlobalEnv)
  capture$data <- sdata
  capture$fit <- fit
})
for (fn in c("exofair","varfair")) trace(fn, where = asNamespace("FAIRR"), exit = save_fit, print = FALSE)
set.seed(20261207)
n <- 104
t <- seq_len(n)
z <- rnorm(n)
x <- .45*z + rnorm(n)
y <- 1.8 + .04*t + 1.2*x + .4*z + rnorm(n)
short <- list(chains=1L, cores=1L, iter=100L, sdpar=1.1, H=6L)
# With D=[1,time] or [1,X], compare the projected likelihood to least squares
# at arbitrary fixed curves, including the residual degrees of freedom.
projected <- function(label, Y, Z, D, d) {
  idx <- seq.int(d$H+1L, length(Z))
  h <- 0:d$H
  pos <- exp(-.5*((h-1.4)/.9)^2)
  neg <- .57*exp(-.5*((h-3.1)/1.2)^2)
  raw <- Y[idx] - signal(Z, rbind(pos,neg))[idx]
  ref <- lm.fit(D[idx,,drop=FALSE], raw)
  err <- as.numeric(d$Y) - d$Z_lags[1,,] %*% pos - d$Z_lags[2,,] %*% neg
  compare(paste0(label, "/residual_squares"), sum(err^2), sum(ref$residuals^2))
  compare(paste0(label, "/residual_dimension"), d$N, length(raw) - ref$rank)
}
exo <- suppressWarnings(do.call(FAIRR::exofair,c(list(Y=y,Z=z,asym=TRUE,detrend=2),short)))
stopifnot(identical(names(exo),c("fair","negative.stan","positive.stan","data","stan")))
projected("exo/trend", y, z, cbind(1,t), capture$data)
post <- rstan::extract(capture$fit)
u <- -post$psi[,2,]
compare("negative/mean", exo$fair$negative$unit_response$mean, colMeans(u))
compare("negative/lower", exo$fair$negative$unit_response$low, apply(u,2,quantile,.025))
compare("negative/upper", exo$fair$negative$unit_response$high, apply(u,2,quantile,.975))
compare("positive/mean", exo$fair$positive$unit_response$mean, colMeans(post$psi[,1,]))
compare("signed/negative_legacy", exo$fair$negative$psi$mean, -colMeans(u))
contrast <- post$psi[,1,] - post$psi[,2,]
compare("contrast/low", exo$fair$asymmetry$psi$low, apply(contrast,2,quantile,.025))
peak <- post$a[,1,1] - post$a[,2,1]
compare("contrast/peak90", unlist(exo$fair$asymmetry$peak[c("mean","low90","high90")]),
        c(mean(peak),quantile(peak,c(.05,.95))))
var_args <- c(list(Y=y,Z=z,X=x,asym=TRUE,maxvarlag=2L,varci=TRUE,varboot=12L),short)
v <- suppressWarnings(do.call(FAIRR::varfair,var_args))
stopifnot(identical(names(v),c("fair","var","negative.stan","positive.stan","data","stan")))
input <- data.frame(Z=z,X1=x,Y=y)
lag <- as.integer(vars::VARselect(input,lag.max=2,type="trend")$selection["AIC(n)"])
reference <- vars::VAR(input,p=lag,type="trend")
impact <- vars::Psi(reference,nstep=1L)[,,1L]
shock <- residuals(reference)[,1L] / impact[1L,1L]
compare("var/shock_unit", v$var$shocks$all, shock)
projected("var/controls", tail(y,n-lag), shock, cbind(1,tail(x,n-lag)), capture$data)
compare("var/peak_horizon", v$var$priors$b, which.max(abs(v$var$irf$mean))-1L)
stopifnot(identical(names(v$var$irf),c("mean","low","high")), all(is.finite(v$var$irf$low)),
          length(v$var$irf$high)==short$H+1L, all(v$var$irf$high>=v$var$irf$low))
for (fn in c("exofair","varfair")) untrace(fn, where=asNamespace("FAIRR"))
for (horizon in 1:2) {
  v <- suppressWarnings(FAIRR::varfair(y,z,H=horizon,maxvarlag=1L,chains=1,cores=1,iter=80))
  stopifnot(all(is.finite(unlist(v$var$priors))), v$var$priors$c>0)
}
prior_from_irf <- getFromNamespace("fair_var_priors", "FAIRR")
grid <- 0:14
two_peaks <- exp(-0.5*((grid-3)/1.1)^2) - 1.2*exp(-0.5*((grid-10)/1.15)^2)
prior <- prior_from_irf(two_peaks, 2L, .4)
compare("var/two_peak_horizons", prior[c("b1","b2")], c(3,10))
stopifnot(all(prior[c("c1","c2")] > 0))
empty <- try(FAIRR::exofair(y,z,H=n), silent=TRUE)
empty_after_projection <- try(FAIRR::exofair(y,z,H=n-2L,detrend=2), silent=TRUE)
stopifnot(inherits(empty,"try-error"), inherits(empty_after_projection,"try-error"))
result <- do.call(rbind,checks)
if (nzchar(Sys.getenv("FAIR_CHECKS_OUT"))) write.csv(result,Sys.getenv("FAIR_CHECKS_OUT"),row.names=FALSE)
print(result, row.names=FALSE)
