# Rscript validation/proxy_fair/mc_pilots.R OUTPUT_CSV PILOT_DIRECTORY...
args <- commandArgs(TRUE)
stopifnot(length(args)>=2L)
records <- lapply(args[-1L],function(dir) {
  files <- list.files(file.path(dir,'checkpoints'),pattern='[.]rds$',full.names=TRUE)
  do.call(rbind,lapply(files,function(path) {
    s <- readRDS(path)
    id <- s$status
    tag <- paste0(id$family,'-',id$method)
    md <- read.csv(file.path(dir,paste0('source-',tag,'.csv')))
    diag <- if(id$returned) s$mixing[s$mixing$quantity=='contrast',c('rhat','ess_bulk','ess_tail')] else
      data.frame(rhat=NA_real_,ess_bulk=NA_real_,ess_tail=NA_real_)
    # The final scalar holdout at 1,600 sweeps uses 0.95. The preliminary
    # 600/1,400-sweep runs and exact-data comparisons used 0.90.
    delta <- if(id$family!='scalar') NA_real_ else if(s$config$iter==1600L) .95 else .90
    hmc <- s$hmc
    cbind(s$config,id[setdiff(names(id),'family')],diag,adapt_delta=delta,
          divergences=if(is.null(hmc)) NA_integer_ else sum(hmc$divergences),
          treedepth_hits=if(is.null(hmc)) NA_integer_ else sum(hmc$treedepth_hits),
          library_md5=md$md5[md$file=='installed shared library'])
  }))
})
write.csv(do.call(rbind,records),args[1L],row.names=FALSE)
