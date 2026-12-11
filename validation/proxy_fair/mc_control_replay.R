# Cross-build check for the pre-extension estimator used in the reporting
# controls. Supply the published results, then an optional output directory.
# Rscript --vanilla validation/proxy_fair/mc_control_replay.R [results] [out]
source('validation/proxy_fair/mc_fit.R')
args <- commandArgs(TRUE)
stopifnot(length(args)<=2L)
dir <- if(length(args)) args[1] else 'validation/proxy_fair/results'
out <- if(length(args)==2L) args[2] else dir
config <- read.csv(file.path(dir,'configuration.csv'))
source_id <- read.csv(file.path(dir,'source_id.csv'))
raw <- read.csv(file.path(dir,'irfs_replications.csv.gz'))
d <- proxy_mc_data('asymmetric',1L)
raw <- raw[raw$design=='asymmetric' & raw$replication==1,]
loadNamespace('FAIRR')
native <- unname(tools::md5sum(getLoadedDLLs()[['FAIRR']][['path']]))
checks <- list()
for(family in proxy_mc_families) for(method in c('oracle','naive_weak')) {
  cfg <- config[config$family==family & config$method==method,]
  prev <- raw[raw$family==family & raw$method==method,]
  seed <- unique(prev$fit_seed)
  stopifnot(nrow(cfg)==1L,length(seed)==1L)
  fit <- proxy_mc_fit(d,family,method,seed,cfg$iter,cfg$warmup,cfg$thin)
  fresh <- proxy_mc_score(fit,d,family,method)$irfs
  keys <- c('series','horizon','quantity')
  joined <- merge(prev,fresh,by=keys,suffixes=c('_old','_new'))
  stopifnot(!anyDuplicated(joined[keys]),nrow(joined)==nrow(prev),nrow(joined)==nrow(fresh))
  gaps <- vapply(c('estimate','low','high'),function(k) {
    max(abs(joined[[paste0(k,'_old')]]-joined[[paste0(k,'_new')]]))
  },numeric(1))
  stopifnot(max(gaps)<1e-12)
  tag <- paste(family,method,sep='-')
  original <- source_id$md5[source_id$configuration==tag & source_id$file=='installed shared library']
  stopifnot(length(original)==1L)
  checks[[tag]] <- data.frame(family,method,replication=1L,data_seed=d$data_seed,fit_seed=seed,
       rows=nrow(prev),ordinates=3L*nrow(prev),max_absolute_error=max(gaps),
       tolerance=1e-12,matched=TRUE,reference_library_md5=original,replay_library_md5=native)
}
write.csv(do.call(rbind,checks),file.path(out,'control_replays.csv'),row.names=FALSE)
