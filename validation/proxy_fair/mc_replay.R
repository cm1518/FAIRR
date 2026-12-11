# Replay the published exact-shock examples and the two proxy examples on the
# installed FAIRR build. Run from the repository root after the MC summary.
# Rscript --vanilla validation/proxy_fair/mc_replay.R [study_results]
source('validation/proxy_fair/mc_fit.R')
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)<=1L)
out <- if(length(args)) args[1] else 'validation/proxy_fair/results'
loadNamespace('FAIRR')
native_digest <- unname(tools::md5sum(getLoadedDLLs()[['FAIRR']][['path']]))
record <- function(example,family,reference,compared,tolerance,max_error=NA_real_) {
  data.frame(example,family,reference=basename(reference),reference_md5=unname(tools::md5sum(reference)),
             compared,tolerance,max_absolute_error=max_error,matched=TRUE,installed_library_md5=native_digest)
}

# The original scalar publication saved its posterior endpoints in CSV. Its
# h0,...,h12 rows contain actual +1 and -1 unit responses.
old_data <- 'validation/corrected/slides/data/worked_example.rds'
old_values <- 'validation/corrected/slides/data/worked_example_estimates.csv'
s <- readRDS(old_data)
reference <- read.csv(old_values)
result <- list()
for(method in c('exofair','varfair')) {
  set.seed(s$seed+match(method,c('exofair','varfair')))
  fit <- getExportedValue('FAIRR',method)(s$Y,s$Z,H=12,K=1,asym=TRUE)
  errors <- vapply(c('positive','negative'),function(side) {
    q <- reference[reference$method==method & reference$side==side & grepl('^h[0-9]+$',reference$target),]
    stopifnot(identical(q$target,paste0('h',0:12)))
    z <- fit$fair[[side]]$unit_response
    max(abs(c(q$estimate-z$mean,q$lower-z$low,q$upper-z$high)))
  },numeric(1))
  stopifnot(max(errors)<1e-12)
  result[[method]] <- record('historical corrected scalar',method,old_values,
                         'both unit responses, h0-h12, means and 95% limits',1e-12,max(errors))
}

source('validation/factor_fair/mc_design.R')
old_factor <- 'validation/factor_fair/results/worked_example.rds'
archive <- readRDS(old_factor)
d <- factor_mc_data('asymmetric',1L)
stopifnot(identical(d,archive$sample))
cfg <- archive$config
fit <- FAIRR::factorfair(d$Y,d$Z,r=2,anchors=c('series01','series02'),H=12,K=1,asym=TRUE,
     chains=cfg$chains,iter=cfg$iter,warmup=cfg$warmup,thin=cfg$thin,cores=1,seed=d$fit_seed,impact="legacy")
stopifnot(isTRUE(all.equal(fit$irf,archive$fit$irf,tolerance=1e-12)))
result[['factor']] <- record('historical factor','factorfair',old_factor,
                             'full posterior IRF summaries',1e-12)

for(family in proxy_mc_families) {
  ref <- file.path(out,paste0('example-',family,'.rds'))
  archive <- readRDS(ref)
  d <- proxy_mc_data('asymmetric',1L)
  stopifnot(identical(d,archive$sample))
  cfg <- archive$config
  fit <- proxy_mc_fit(d,family,'two_weak_estimated',archive$seed,cfg$iter,cfg$warmup,cfg$thin)
  fields <- c(if(family=='scalar') 'fair' else 'irf','proxy')
  for(field in fields) stopifnot(isTRUE(all.equal(fit[[field]],archive$fit[[field]],tolerance=1e-10)))
  result[[paste0('proxy-',family)]] <- record('asymmetric two estimated weak proxies',family,ref,
                  'full posterior IRF, measurement, shock and diagnostic summaries',1e-10)
}
write.csv(do.call(rbind,result),file.path(out,'replays.csv'),row.names=FALSE)
