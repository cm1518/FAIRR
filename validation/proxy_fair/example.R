# Rscript validation/proxy_fair/example.R [scalar|factor] [--refit] [OUTPUT_DIRECTORY]
# Inspect or exactly replay the first asymmetric panel with two estimated
# reliabilities. The stored fit has summaries, while a fresh fit retains draws.
source('validation/proxy_fair/mc_fit.R')
args <- commandArgs(TRUE)
family <- if(length(args)) match.arg(args[1],proxy_mc_families) else 'scalar'
extra <- setdiff(args,c(family,'--refit'))
if(length(extra)>1) stop('Expected a single study directory.')
output <- if(length(extra)) extra[1] else 'validation/proxy_fair/results'
record <- readRDS(file.path(output,paste0('example-',family,'.rds')))
d <- proxy_mc_data('asymmetric',1L)
stopifnot(identical(record$sample,d),record$config$stage=='report')
fit <- record$fit
if('--refit' %in% args) {
  cfg <- record$config
  replay <- proxy_mc_fit(d,family,'two_weak_estimated',record$seed,cfg$iter,cfg$warmup,cfg$thin)
  field <- if(family=='scalar') 'fair' else 'irf'
  for(component in c(field,'proxy')) {
    stopifnot(isTRUE(all.equal(replay[[component]],fit[[component]],tolerance=1e-10)))
  }
  fit <- replay
}
print(fit$proxy$measurement[fit$proxy$measurement$parameter=='reliability',],row.names=FALSE)
if(family=='factor') {
  irf <- fit$irf$asymmetry
  summary <- data.frame(horizon=0:d$H,mean=irf$mean['series01','target',],
    low90=irf$low90['series01','target',],high90=irf$high90['series01','target',])
} else {
  irf <- fit$fair$asymmetry$psi
  summary <- data.frame(horizon=0:d$H,mean=irf$mean,low90=irf$low90,high90=irf$high90)
}
print(cbind(summary,truth=d$contrast),row.names=FALSE,digits=3)
print(head(fit$proxy$shock),row.names=FALSE,digits=3)
