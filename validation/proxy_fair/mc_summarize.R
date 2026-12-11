# Rscript validation/proxy_fair/mc_summarize.R checkpoint_directory output_directory
source('validation/proxy_fair/mc_design.R')
proxy_mc_summary <- function(dir,out,stage='report',complete=TRUE) {
  dir.create(out,showWarnings=FALSE,recursive=TRUE)
  files <- list.files(file.path(dir,'checkpoints'),pattern='[.]rds$',full.names=TRUE)
  stopifnot(length(files)>0)
  runs <- lapply(files,readRDS)
  bind <- function(rows) {
    rows <- Filter(Negate(is.null),rows)
    if(length(rows)) do.call(rbind,rows) else NULL
  }
  keys <- c('family','method','design','replication','data_seed','fit_seed')
  stack <- function(tag) bind(lapply(runs,function(x) {
    y <- x[[tag]]
    if(is.null(y)||!nrow(y)) return(NULL)
    cbind(x$status[rep(1L,nrow(y)),keys],y)
  }))
  put <- function(x,name,raw=FALSE) {
    if(is.null(x)) return()
    if(raw) {
      con <- gzfile(file.path(out,paste0(name,'.csv.gz')),'wt')
      on.exit(close(con))
      write.csv(x,con,row.names=FALSE)
    } else write.csv(x,file.path(out,paste0(name,'.csv')),row.names=FALSE)
  }
  groups <- function(x,by,fn) {
    if(is.null(x)||!nrow(x)) return(NULL)
    indices <- split(seq_len(nrow(x)),interaction(x[by],drop=TRUE,lex.order=TRUE))
    bind(lapply(indices,function(i) cbind(x[i[1],by,drop=FALSE],fn(x[i,,drop=FALSE]))))
  }
  se <- function(x) if(length(x)>1L) sd(x)/sqrt(length(x)) else NA_real_
  metric <- function(x) {
    d <- x$estimate-x$truth
    ok <- x$low<=x$truth & x$truth<=x$high
    rms <- sqrt(mean(d^2))
    data.frame(returned=nrow(x),truth=mean(x$truth),mean_estimate=mean(x$estimate),bias=mean(d),bias_mcse=se(d),
               rmse=rms,rmse_mcse=if(rms>0) se(d^2)/(2*rms) else 0,coverage=mean(ok),coverage_mcse=se(ok),
               width=mean(x$high-x$low),width_mcse=se(x$high-x$low))
  }
  status <- bind(lapply(runs,'[[','status'))
  stopifnot(!anyDuplicated(status[keys[1:4]]))
  grid <- proxy_mc_grid(stage)
  names(grid)[names(grid)=='truth'] <- 'design'
  if(complete) stopifnot(nrow(grid)==nrow(status),nrow(merge(grid,status,by=keys[1:4]))==nrow(grid))
  group <- c('family','method','design')
  attempts <- groups(status,group,function(x) data.frame(attempted=nrow(x),returned=sum(x$returned),
                    failed=sum(!x$returned),warned=sum(nzchar(x$warning)),median_elapsed=median(x$elapsed)))
  put(status,'status')
  put(attempts,'attempts')
  config <- unique(bind(lapply(runs,function(x) cbind(x$config,method=x$status$method))))
  joint <- !config$method %in% c('oracle','naive_strong','naive_weak')
  config$retained_per_chain <- (config$iter-config$warmup)/config$thin
  config$likelihood_dates <- config$T-config$H
  config$primary_horizon <- proxy_mc_primary_h
  high_delta <- joint & (config$stage=='report' | config$iter==1600L)
  config$adapt_delta <- ifelse(config$family=='factor',NA_real_,ifelse(high_delta,.95,.90))
  config$max_treedepth <- ifelse(config$family=='factor',NA_integer_,12L)
  config$reference_center <- ifelse(joint,0,NA_real_)
  config$reference_scale <- ifelse(joint,1,NA_real_)
  config$reading_count <- ifelse(config$method=='oracle',0L,ifelse(startsWith(config$method,'two_'),2L,1L))
  config$true_reliability_per_reading <- ifelse(config$reading_count==0L,NA_real_,
                                                 ifelse(grepl('strong',config$method),.75,.25))
  estimated <- joint & !endsWith(config$method,'fixed')
  config$estimate_reliability <- estimated
  config$prior_alpha <- ifelse(estimated,ifelse(endsWith(config$method,'_low'),2,
                                      ifelse(endsWith(config$method,'_high'),6,1)),NA_real_)
  config$prior_beta <- ifelse(estimated,ifelse(endsWith(config$method,'_low'),6,
                                     ifelse(endsWith(config$method,'_high'),2,1)),NA_real_)
  put(config,'configuration')
  manifests <- list.files(dir,pattern='^source-.*[.]csv$',full.names=TRUE)
  put(bind(lapply(manifests,function(f) cbind(configuration=sub('[.]csv$','',sub('^source-','',basename(f))),read.csv(f)))), 'source_id')
  irfs <- stack('irfs')
  paths <- stack('paths')
  mix <- stack('mixing')
  full <- stack('full')
  hmc <- stack('hmc')
  calibration <- stack('calibration')
  meas <- stack('measurement')
  moments <- stack('moments')
  stopifnot(is.null(irfs) || !anyDuplicated(irfs[c(keys,'series','horizon','quantity')]))
  for (tag in c('irfs','paths','mix','full','calibration','meas','moments')) put(get(tag),paste0(tag,'_replications'),TRUE)
  if(!is.null(hmc)) {
    put(hmc,'hmc_chains',TRUE)
    put(groups(hmc,group,function(x) data.frame(fits=length(unique(x$replication)),chains=nrow(x),
      postwarmup=sum(x$postwarmup_draws),divergences=sum(x$divergences),treedepth_hits=sum(x$treedepth_hits),
      fits_divergent=length(unique(x$replication[x$divergences>0])),
      fits_depth_hit=length(unique(x$replication[x$treedepth_hits>0])),
      chains_low_ebfmi=sum(!is.finite(x$ebfmi)|x$ebfmi<.3))), 'hmc')
  }
  if (is.null(irfs)) return(invisible(FALSE))
  fit_score <- function(x) {
    tab <- groups(x,c(group,'series','horizon','quantity'),metric)
    tab <- merge(tab, attempts[c(group,'attempted')],by=group)
    tab$returned_and_covered <- tab$coverage*tab$returned/tab$attempted
    tab
  }
  by_h <- fit_score(irfs)
  put(by_h,'irf_by_horizon')
  put(subset(by_h,series %in% c('Y','series01') & horizon==proxy_mc_primary_h),'primary_irfs')
  # Aggregate first within dataset so Monte Carlo precision reflects independent panels.
  by_dataset <- groups(irfs,c(keys,'series','quantity'),function(x) {
    d <- x$estimate-x$truth
    data.frame(mse=mean(d^2),bias=mean(d),cover=mean(x$low<=x$truth & x$high>=x$truth))
  })
  curves <- groups(by_dataset,c(group,'series','quantity'),function(x) {
    rmse <- sqrt(mean(x$mse))
    data.frame(returned=nrow(x),rmse=rmse,rmse_mcse=if(rmse>0) se(x$mse)/(2*rmse) else 0,
               bias=mean(x$bias),bias_mcse=se(x$bias),coverage=mean(x$cover),coverage_mcse=se(x$cover))
  })
  put(curves,'irf_by_curve')
  contrast <- subset(irfs,quantity=='contrast' & series %in% c('Y','series01') & horizon==proxy_mc_primary_h)
  contrast$detected <- contrast$low>0 | contrast$high<0
  mix$pass <- with(mix,is.finite(rhat)&is.finite(ess_bulk)&is.finite(ess_tail)&rhat<1.01&ess_bulk>=400&ess_tail>=400)
  c_mix <- mix[mix$quantity=='contrast',c(keys,'rhat','ess_bulk','ess_tail','pass')]
  contrast <- merge(contrast,c_mix,by=keys)
  stopifnot(nrow(contrast)==sum(status$returned))
  detect <- groups(contrast,group,function(x) {
    relevant <- sum(x$detected)
    b <- binom.test(relevant,nrow(x))
    data.frame(returned=nrow(x),truth=x$truth[1L],mean_estimate=mean(x$estimate),detected=relevant,
               positive_detections=sum(x$low>0),negative_detections=sum(x$high<0),
               fraction=mean(x$detected),mcse=se(x$detected),binomial_low=b$conf.int[1],binomial_high=b$conf.int[2],
               qualified=sum(x$pass),qualified_detections=sum(x$pass&x$detected))
  })
  detect <- merge(detect,attempts[c(group,'attempted')],by=group)
  detect$returned_and_detected <- detect$detected/detect$attempted
  put(detect,'primary_detection')
  null <- subset(contrast,design=='symmetric')
  alt <- subset(contrast,design=='asymmetric')
  pairs <- merge(null,alt,by=c('family','method','replication','data_seed'),suffixes=c('_null','_alt'))
  p <- groups(pairs,c('family','method'),function(x) {
    d <- as.integer(x$detected_alt)-as.integer(x$detected_null)
    data.frame(pairs=nrow(x),difference=mean(d),paired_mcse=se(d))
  })
  put(p,'paired_detection')
  # Compare estimators using the same latent innovations, outcome and proxy
  # errors. Pair each weak prior against the neutral prior on the same 8 seeds.
  match_methods <- function(x,base,method,by) {
    fit <- x[x$method==method,]
    ref <- x[x$method==base,]
    merge(fit,ref,by=by,suffixes=c('_fit','_reference'))
  }
  comparisons <- bind(lapply(setdiff(proxy_mc_methods,'oracle'),function(m) {
    reference <- 'oracle'
    if(!startsWith(m,'naive')) reference <- c(reference,if(grepl('strong',m)) 'naive_strong' else 'naive_weak')
    if(m=='two_weak_estimated') reference <- c(reference,'one_weak_estimated','two_weak_fixed')
    if(m=='two_weak_fixed') reference <- c(reference,'one_weak_fixed')
    if(m %in% c('one_weak_prior_low','one_weak_prior_high')) reference <- c(reference,'one_weak_estimated')
    bind(lapply(reference,function(ref) {
      by <- c('family','design','replication','data_seed')
      t <- match_methods(contrast,ref,m,by)
      s <- match_methods(paths,ref,m,by)
      if(!nrow(t)||!nrow(s)) return(NULL)
      stopifnot(nrow(t)==nrow(s))
      z <- merge(t,s[c(by,'brier_fit','brier_reference')],by=by)
      groups(z,c('family','design'),function(x) {
        detect <- as.integer(x$detected_fit)-as.integer(x$detected_reference)
        fit_err <- (x$estimate_fit-x$truth_fit)^2
        ref_err <- (x$estimate_reference-x$truth_reference)^2
        brier <- x$brier_fit-x$brier_reference
        data.frame(method=m,reference=ref,pairs=nrow(x),primary_mse_difference=mean(fit_err-ref_err),
          primary_mse_difference_mcse=se(fit_err-ref_err),detection_difference=mean(detect),
          detection_difference_mcse=se(detect),brier_difference=mean(brier),brier_difference_mcse=se(brier))
      })
    }))
  }))
  put(comparisons,'paired_estimators')
  put(groups(mix,c(group,'quantity'),function(x) data.frame(returned=nrow(x),passed=sum(x$pass),
      nonfinite=sum(!is.finite(x$rhat)|!is.finite(x$ess_bulk)|!is.finite(x$ess_tail)),
      median_rhat=median(x$rhat,na.rm=TRUE),median_bulk=median(x$ess_bulk,na.rm=TRUE),
      median_tail=median(x$ess_tail,na.rm=TRUE))), 'target_diagnostics')
  if(!is.null(full)) put(groups(full,group,function(x) data.frame(returned=nrow(x),
    flagged=sum(x$nonfinite>0|x$max_rhat>=1.01|x$min_bulk<400|x$min_tail<400),
    nonfinite=sum(x$nonfinite>0),median_max_rhat=median(x$max_rhat),median_min_bulk=median(x$min_bulk),
    median_min_tail=median(x$min_tail))), 'full_diagnostics')
  qualified <- merge(irfs[irfs$series %in% c('Y','series01') & irfs$horizon==proxy_mc_primary_h,],
                     mix[c(keys,'quantity','pass')],by=c(keys,'quantity'))
  put(groups(qualified,c(group,'quantity'),function(x) {
    z <- x[x$pass,]
    data.frame(returned=nrow(x),qualified=nrow(z),rmse_all=sqrt(mean((x$estimate-x$truth)^2)),
      rmse_qualified=if(nrow(z)) sqrt(mean((z$estimate-z$truth)^2)) else NA_real_,
      coverage_all=mean(x$low<=x$truth & x$high>=x$truth),
      coverage_qualified=if(nrow(z)) mean(z$low<=z$truth & z$high>=z$truth) else NA_real_)
  }), 'qualified_targets')
  path_tab <- groups(paths,group,function(x) {
    rmse <- sqrt(mean(x$mse))
    data.frame(returned=nrow(x),dates=x$dates[1],correlation=mean(x$correlation),correlation_mcse=se(x$correlation),
      rmse=rmse,rmse_mcse=if(rmse>0) se(x$mse)/(2*rmse) else 0,brier=mean(x$brier),brier_mcse=se(x$brier),
      sign_accuracy=mean(x$sign_accuracy),sign_accuracy_mcse=se(x$sign_accuracy),
      coverage=mean(x$coverage),coverage_mcse=se(x$coverage))
  })
  put(path_tab,'shock_recovery')
  put(groups(calibration,c(group,'bin'),function(x) {
    freq <- sum(x$positive)/sum(x$n)
    pred <- sum(x$sum_probability)/sum(x$n)
    # Dataset-level ratio influence, with zero contribution from absent bins.
    i <- Reduce('&',lapply(group,function(k) status[[k]]==x[[k]][1]))
    total <- sum(status$returned[i])
    residual <- c(x$positive-freq*x$n,rep(0,total-nrow(x)))
    data.frame(datasets=total,contributing=nrow(x),dates=sum(x$n),mean_probability=pred,
      positive_frequency=freq,frequency_mcse=se(residual)*total/sum(x$n))
  }), 'sign_calibration')
  if(!is.null(meas)) {
    meas$estimate <- meas$mean
    put(groups(meas,c(group,'proxy','parameter'),metric), 'proxy_parameters')
  }
  if(!is.null(moments)) {
    # Empty sets contain nothing; one-interval and disjoint sets may have missing bounds.
    first <- with(moments,!is.na(lo1)&!is.na(hi1)&lo1<=truth&hi1>=truth)
    second <- with(moments,!is.na(lo2)&!is.na(hi2)&lo2<=truth&hi2>=truth)
    moments$covered <- (first|second|moments$set=='all') & moments$set!='unavailable'
    # The same external estimate appears in fixed/estimated reliability fits; count it once.
    ids <- c('family','design','replication','series','horizon')
    moments <- moments[!duplicated(moments[ids]),]
    put(groups(moments,c('family','design','series','horizon'),function(x) {
      ok <- x$set!='unavailable'
      data.frame(truth=x$truth[1],datasets=nrow(x),available=sum(ok),bounded=sum(x$set=='bounded'),
        disjoint=sum(x$set=='disjoint'),all_real=sum(x$set=='all'),empty=sum(x$set=='empty'),
        half_line=sum(x$set=='half_line'),unavailable=sum(!ok),covered=sum(x$covered),
        coverage=if(any(ok)) mean(x$covered[ok]) else NA_real_,coverage_mcse=if(any(ok)) se(x$covered[ok]) else NA_real_,
        median_estimate=if(any(is.finite(x$estimate))) median(x$estimate[is.finite(x$estimate)]) else NA_real_,
        median_denominator=median(x$denominator,na.rm=TRUE))
    }), 'two_proxy_moment')
  }
  for(fam in unique(status$family)) {
    file <- file.path(dir,paste0('example-',fam,'.rds'))
    if(file.exists(file) && normalizePath(dir)!=normalizePath(out)) {
      stopifnot(file.copy(file,out,overwrite=TRUE))
    }
  }
  invisible(TRUE)
}
if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(length(args)==2L)
  proxy_mc_summary(args[1],args[2])
}
