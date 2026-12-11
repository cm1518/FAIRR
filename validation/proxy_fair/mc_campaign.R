# Recreate the four prespecified reporting schedules in a new or compatible
# checkpoint directory. Run from the repository root with the package installed.
# Rscript --vanilla validation/proxy_fair/mc_campaign.R CHECKPOINT_DIR RESULTS_DIR [WORKERS]
source('validation/proxy_fair/mc_run.R')
source('validation/proxy_fair/mc_summarize.R')
args <- commandArgs(TRUE)
if(!length(args)%in%2:3) stop('Expected CHECKPOINT_DIR RESULTS_DIR [WORKERS].')
workers <- if(length(args)==3L) as.integer(args[3]) else 4L
controls <- proxy_mc_methods[1:3]
joint <- setdiff(proxy_mc_methods,controls)
run <- function(family,methods,iter,warmup,thin) {
  proxy_mc_run(c('report',args[1],family,paste(methods,collapse=','),iter,warmup,thin,workers))
}
run('scalar',controls,2000,1000,1)
run('scalar',joint,1600,800,1)
run('factor',controls,120000,60000,75)
run('factor',joint,120000,60000,75)
proxy_mc_summary(args[1],args[2])
