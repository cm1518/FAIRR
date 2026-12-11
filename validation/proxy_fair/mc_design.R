# Each replication reuses its target, background shock, measurement errors and proxy
# errors across both truths and every estimator. All proxies have population SD 1.
proxy_mc_methods <- c('oracle', 'naive_strong', 'naive_weak', 'one_strong_fixed',
  'one_strong_estimated', 'one_weak_fixed', 'one_weak_estimated', 'two_weak_fixed',
  'two_weak_estimated', 'one_weak_prior_low', 'one_weak_prior_high')
proxy_mc_families <- c('scalar','factor')
proxy_mc_truths <- c('symmetric','asymmetric')
proxy_mc_primary_h <- 2L
proxy_mc_data <- function(truth, replication, pilot=FALSE) {
  stopifnot(truth %in% proxy_mc_truths, replication %in% 1:64)
  data_seed <- 32107000L + 1000L*pilot + as.integer(replication)
  set.seed(data_seed)
  T <- 96L
  H <- 5L
  dates <- seq_len(T) + H
  target <- rnorm(T + H)
  background <- rnorm(T + H)
  proxy_errors <- matrix(rnorm(2L*T), T, 2L)
  scalar_noise <- rnorm(T, sd=.60)
  loadings <- c(1,.80,-.60,.50,1.15,-.90)
  panel_noise <- sweep(matrix(rnorm(T*6L),T,6L),2L,c(.40,.50,.46,.45,.53,.43),'*')
  gauss <- function(h,a,b,c) a*exp(-.5*((h-b)/c)^2)
  h <- 0:H
  positive <- gauss(h,.95,2,.95)
  negative <- if (truth=='symmetric') positive else gauss(h,.50,3.5,1.0)
  signal <- common <- numeric(T)
  for (lag in h) {
    s <- target[dates-lag]
    signal <- signal + pmax(s,0)*positive[lag+1L] + pmin(s,0)*negative[lag+1L]
    impact <- if(lag==0) .63 else gauss(lag,.14,2,1)
    common <- common + background[dates-lag]*impact
  }
  scalar <- signal+scalar_noise
  panel <- sweep(tcrossprod(signal+common,loadings)+panel_noise,2L,c(.04,-.10,.07,.14,0,-.08),'+')
  colnames(panel) <- sprintf('series%02d',seq_len(ncol(panel)))
  s <- target[dates]
  proxy1 <- function(reliability) sqrt(reliability)*s + sqrt(1-reliability)*proxy_errors[,1L]
  weak <- cbind(m1=proxy1(.25),m2=.5*s+sqrt(.75)*proxy_errors[,2L])
  list(truth=truth,replication=replication,data_seed=data_seed,T=T,H=H,target=s,
       background=background[dates],factor=signal+common,scalar=scalar,panel=panel,
       strong=cbind(m1=proxy1(.75)),weak=weak,loadings=loadings,
       positive=positive,negative=-negative,contrast=positive-negative)
}

proxy_mc_grid <- function(stage,methods=proxy_mc_methods,families=proxy_mc_families) {
  grid <- expand.grid(method=methods,family=families,truth=proxy_mc_truths,
                      replication=seq_len(if(stage=='pilot') 2L else 64L),stringsAsFactors=FALSE)
  subset(grid, !method %in% c('one_weak_prior_low','one_weak_prior_high') | replication<=8L)
}
proxy_mc_seed <- function(family,truth,replication,method,pilot) {
  # Four consecutive chain seeds in factorfair occupy only the low-order digit.
  as.integer(33100000L + 1000000L*pilot + 200000L*match(family,proxy_mc_families) +
    50000L*match(truth,proxy_mc_truths) + 2000L*match(method,proxy_mc_methods) + 10L*replication)
}
proxy_mc_reads <- function(sample,method) {
  if (method=='oracle') return(sample$target)
  if (method=='naive_strong') return(sample$strong[,1L])
  if (method=='naive_weak') return(sample$weak[,1L])
  two <- startsWith(method,'two_')
  rho <- if(grepl('strong',method)) .75 else .25
  m <- if(two) sample$weak else if(rho==.75) sample$strong else sample$weak[,1L,drop=FALSE]
  fixed <- endsWith(method,'fixed')
  shapes <- switch(method,one_weak_prior_low=c(2,6),one_weak_prior_high=c(6,2),c(1,1))
  FAIRR::fair_proxy(m, reliability=if(fixed) rep(rho,ncol(m)),
                    reliability_prior=if(!fixed) shapes,center=rep(0,ncol(m)),scale=rep(1,ncol(m)))
}
