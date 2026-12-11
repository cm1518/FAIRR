# From the checkout root: Rscript validation/proxy_fair/mc_run.R stage output_dir family methods iter warmup thin workers
# Configurations are separated so the samplers can have different chain lengths.
source("validation/proxy_fair/mc_fit.R")

proxy_mc_code <- function() {
  ns <- asNamespace('FAIRR')
  r_files <- list.files('R',full.names=TRUE)
  source_files <- c(r_files,list.files('inst/stan',pattern='[.]stan$',full.names=TRUE),list.files('src',pattern='fair.*cpp$',full.names=TRUE),
                    'validation/proxy_fair/mc_design.R','validation/proxy_fair/mc_fit.R','validation/proxy_fair/mc_run.R')
  marker <- tempfile()
  on.exit(unlink(marker))
  objs <- ls(ns,all.names=TRUE)
  funs <- Filter(function(n) is.function(get(n,ns,inherits=FALSE)) && !startsWith(n,'.__'),objs)
  writeLines(unlist(lapply(sort(funs),function(n)c(n,deparse(body(get(n,ns)))))),marker)
  hash <- as.character(tools::md5sum(c(source_files,marker,getLoadedDLLs()[['FAIRR']][['path']])))
  data.frame(file=c(source_files,'installed R functions','installed shared library'),md5=hash)
}

proxy_mc_one <- function(job,config,dir) {
  truth <- job$truth
  id <- job$replication
  family <- job$family
  method <- job$method
  tag <- sprintf('%s-%s-%s-%03d',family,method,truth,id)
  dest <- file.path(dir,'checkpoints',paste0(tag,'.rds'))
  if(file.exists(dest)) return(TRUE)
  sample <- proxy_mc_data(truth,id,config$stage=='pilot')
  seed <- proxy_mc_seed(family,truth,id,method,config$stage=='pilot')
  warnings <- character()
  start <- proc.time()[['elapsed']]
  fit <- tryCatch(suppressMessages(withCallingHandlers(
    proxy_mc_fit(sample,family,method,seed,config$iter,config$warmup,config$thin),
    warning=function(w) {
      warnings <<- unique(c(warnings,conditionMessage(w)))
      invokeRestart('muffleWarning')
    })),error=identity)
  elapsed <- proc.time()[['elapsed']]-start
  returned <- !inherits(fit,'error')
  status <- data.frame(family,method,design=truth,replication=id,data_seed=sample$data_seed,fit_seed=seed,
                elapsed,returned,error=if(returned) '' else conditionMessage(fit),warning=paste(warnings,collapse=' | '))
  result <- if(returned) proxy_mc_score(fit,sample,family,method) else list()
  if(returned && id==1L && truth=='asymmetric' && method=='two_weak_estimated') {
    fit$draws <- NULL
    saveRDS(list(sample=sample,config=config,seed=seed,fit=fit),file.path(dir,paste0('example-',family,'.rds')))
  }
  tmp <- tempfile(tmpdir=dirname(dest))
  saveRDS(c(list(status=status,config=config),result),tmp)
  stopifnot(file.rename(tmp,dest))
  message(sprintf('%s returned=%s elapsed=%.2f',tag,returned,elapsed))
  TRUE
}

proxy_mc_run <- function(args) {
  if(length(args)!=8L) stop('Expected stage dir family methods iter warmup thin workers.')
  stage <- match.arg(args[1],c('pilot','report'))
  dir <- args[2]
  family <- match.arg(args[3],proxy_mc_families)
  methods <- strsplit(args[4],',',fixed=TRUE)[[1]]
  stopifnot(length(methods)>0,all(methods %in% proxy_mc_methods),!anyDuplicated(methods))
  controls <- as.integer(args[5:8])
  stopifnot(all(controls>0),controls[2]<controls[1],(controls[1]-controls[2])%%controls[3]==0L)
  dir.create(file.path(dir,'checkpoints'),recursive=TRUE,showWarnings=FALSE)
  loadNamespace('FAIRR')
  config <- data.frame(stage,family,T=96L,H=5L,p=if(family=='factor')6L else 1L,r=if(family=='factor')1L else NA_integer_,
                       K=1L,chains=4L,iter=controls[1],warmup=controls[2],thin=controls[3],
                       R=getRversion() |> as.character(),package=as.character(packageVersion('FAIRR')))
  code <- proxy_mc_code()
  record <- function(frame,file) {
    if(file.exists(file)) {
      old <- read.csv(file,colClasses='character',stringsAsFactors=FALSE,na.strings='NA')
      cur <- data.frame(lapply(frame,as.character),stringsAsFactors=FALSE)
      if(!identical(old,cur)) stop('Incompatible configuration/source manifest: ',file)
    } else write.csv(frame,file,row.names=FALSE)
  }
  for(m in methods) {
    tag <- paste0(family,'-',m)
    record(cbind(config,method=m),file.path(dir,paste0('config-',tag,'.csv')))
    record(code,file.path(dir,paste0('source-',tag,'.csv')))
  }
  jobs <- proxy_mc_grid(stage,methods,family)
  fn <- with(jobs,paste0(sprintf('%s-%s-%s-%03d',family,method,truth,replication),'.rds'))
  todo <- which(!file.exists(file.path(dir,'checkpoints',fn)))
  if(length(todo)) {
    result <- parallel::mclapply(todo,function(i) proxy_mc_one(jobs[i,],config,dir),
                          mc.cores=min(length(todo),controls[4]),mc.preschedule=FALSE,mc.set.seed=FALSE)
    failed <- which(!vapply(result,isTRUE,logical(1)))
    if(length(failed)) stop('Harness error. First incomplete job: ',fn[todo[failed[1]]],': ',result[[failed[1]]])
  }
}
if(sys.nframe()==0L) proxy_mc_run(commandArgs(TRUE))
