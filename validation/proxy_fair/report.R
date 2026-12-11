# Build the README exhibits and matching Beamer inputs from the archived study.
proxy_report_root <- "validation/proxy_fair"
proxy_method_labels <- c(oracle="Known shock", naive_strong="Naive strong", naive_weak="Naive weak",
  one_strong_fixed="One strong, fixed", one_strong_estimated="One strong, estimated",
  one_weak_fixed="One weak, fixed", one_weak_estimated="One weak, estimated",
  two_weak_fixed="Two weak, fixed", two_weak_estimated="Two weak, estimated")
proxy_families <- c(scalar="Scalar outcome", factor="Panel anchor")

proxy_plot_responses <- function(irf, file) {
  methods <- c("oracle","naive_weak","two_weak_estimated")
  colors <- c("#263E43","#00776B","#AD541F","#5351A0")
  styles <- c(1L,3L,4L,2L)
  grDevices::pdf(file,width=8,height=3.10,pointsize=10,useDingbats=FALSE)
  on.exit(grDevices::dev.off())
  par(mfrow=c(2,2),mar=c(1.25,2.9,1.0,.5),oma=c(2.25,.5,0,0),
      cex=1,mgp=c(1.7,.35,0),las=1,tcl=-.23,bty="n",col.axis="#29464A")
  for (quantity in c("positive","negative")) {
    view <- irf[irf$quantity==quantity & irf$method %in% methods, ]
    lim <- range(c(0,view$truth,view$mean_estimate))
    lim <- range(pretty(lim,n=4))
    for (family in names(proxy_families)) {
      tab <- view[view$family==family, ]
      set <- tab[tab$method=="oracle", ]
      set <- set[order(set$horizon),]
      h <- set$horizon
      stopifnot(identical(as.integer(h),0:5))
      plot(range(h),lim,type="n",axes=FALSE,xlab="",ylab="")
      abline(h=pretty(lim,4),col="#E0E8E8")
      abline(h=0,col="#AABABA")
      axis(1,at=h); axis(2,at=pretty(lim,4),tick=FALSE)
      mtext(paste(proxy_families[family],if(quantity=="positive") "+1 shock" else "-1 shock",sep="  /  "),
            side=3,adj=0,line=.15,font=2,cex=.88)
      for (k in seq_along(methods)) {
        sub <- tab[tab$method==methods[k],]
        stopifnot(nrow(sub)==length(h))
        lines(h,sub$mean_estimate[match(h,sub$horizon)],col=colors[k+1L],lty=styles[k+1L],lwd=2.0)
      }
      lines(h,set$truth,col=colors[1],lwd=1.65)
    }
  }
  mtext("Horizon",side=1,outer=TRUE,line=.1,cex=.84)
  par(fig=c(0,1,0,1),mar=rep(0,4),oma=rep(0,4),new=TRUE)
  plot.new()
  legend(.5,.007,xjust=.5,yjust=.5,horiz=TRUE,bty="n",cex=.88,
    legend=c("Truth", "Known shock", "Naive weak", "Two weak, estimated"),
    col=colors,lty=styles,lwd=2.0)
}

proxy_plot_calibration <- function(tab,file) {
  methods <- c("one_weak_estimated","two_weak_estimated")
  colors <- c("#00776B","#7C4C9B")
  grDevices::pdf(file,width=6.7,height=2.58,pointsize=10,useDingbats=FALSE)
  on.exit(grDevices::dev.off())
  par(mfrow=c(1,2),mar=c(3.25,3.3,1.2,.8),oma=c(1.8,0,0,0),
      mgp=c(1.7,.37,0),las=1,tcl=-.25,bty="n",col.axis="#29464A")
  for (family in names(proxy_families)) {
    plot(0:1,0:1,type="n",xlab="Mean posterior probability",ylab="",axes=FALSE)
    axis(1,at=c(0,.25,.5,.75,1)); axis(2,at=c(0,.25,.5,.75,1),tick=FALSE)
    mtext("Share truly positive",side=2,line=2.45,las=0,cex=.83)
    mtext(if(family=="scalar") "Scalar outcome" else "Factor model",3,adj=0,line=.15,font=2,cex=.91)
    abline(0,1,col="#8B9899",lty=3,lwd=1.4)
    for(k in seq_along(methods)) {
      sub <- tab[tab$family==family & tab$method==methods[k],]
      sub <- sub[order(sub$bin),]
      lines(sub$mean_probability, sub$positive_frequency,col=colors[k],lwd=1.6,lty=k)
      points(sub$mean_probability, sub$positive_frequency,col=colors[k],pch=c(16,1)[k],cex=.72)
    }
  }
  par(fig=c(0,1,0,1),mar=rep(0,4),oma=rep(0,4),new=TRUE)
  plot.new()
  legend(.5,.017,xjust=.5,yjust=.5,horiz=TRUE,bty="n",cex=.9,
    legend=c("One weak proxy","Two weak proxies","Perfect calibration"),
    col=c(colors,"#8B9899"),lty=1:3,lwd=1.8,pch=c(16,1,NA))
}

proxy_prior_sensitivity <- function(results) {
  irfs <- read.csv(file.path(results, "irfs_replications.csv.gz"))
  meas <- read.csv(file.path(results, "meas_replications.csv.gz"))
  priors <- c(one_weak_prior_low="Beta(2,6)", one_weak_estimated="Beta(1,1)",
              one_weak_prior_high="Beta(6,2)")
  contrasts <- subset(irfs, method %in% names(priors) & replication <= 8L &
                      design == "asymmetric" & quantity == "contrast" & horizon == 2L &
                      series %in% c("Y", "series01"))
  reliability <- subset(meas, method %in% names(priors) & replication <= 8L &
                        design == "asymmetric" & parameter == "reliability")
  keys <- c("family","method","data_seed","replication")
  stopifnot(!anyDuplicated(contrasts[keys]), !anyDuplicated(reliability[keys]))
  paired <- merge(contrasts[c(keys,"estimate")], reliability[c(keys,"mean")], by=keys)
  rows <- lapply(names(proxy_families), function(family) {
    sub <- paired[paired$family == family,]
    seeds <- Reduce(intersect, lapply(names(priors), function(m) sub$data_seed[sub$method == m]))
    do.call(rbind, lapply(names(priors), function(m) {
      x <- sub[sub$method == m & sub$data_seed %in% seeds,]
      data.frame(family=family, prior=priors[[m]], datasets=nrow(x),
                 reliability=mean(x$mean), contrast=mean(x$estimate))
    }))
  })
  do.call(rbind, rows)
}

proxy_report <- function(results=file.path(proxy_report_root,"results"),
                         slides=file.path(proxy_report_root,"slides"),
                         readme=file.path(proxy_report_root,"README.md")) {
  read <- function(name) read.csv(file.path(results,name),stringsAsFactors=FALSE)
  status <- read("status.csv")
  config <- read("configuration.csv")
  if (!is.null(readme)) {
    stopifnot(nrow(status)==2368L, all(config$stage=="report"),
              !anyDuplicated(status[c("method","replication","family","design")]))
  }
  det <- read("primary_detection.csv")
  irf <- read("irf_by_horizon.csv")
  outcome <- irf$series %in% c("Y","series01")
  paths <- subset(read("shock_recovery.csv"), design=="asymmetric")
  mixing <- subset(read("target_diagnostics.csv"),quantity=="contrast" & design=="asymmetric")
  moment <- subset(read("two_proxy_moment.csv"), design=="asymmetric" & horizon==2L & series %in% c("Y","series01"))
  calibration <- subset(read("sign_calibration.csv"),design=="asymmetric")
  dir.create(file.path(slides,"figures"),showWarnings=FALSE,recursive=TRUE)
  proxy_plot_responses(irf[outcome & irf$design=="asymmetric",],file.path(slides,"figures","irf_recovery.pdf"))
  proxy_plot_calibration(calibration,file.path(slides,"figures","sign_calibration.pdf"))
  one <- function(d,f,m,truth=NULL) {
    use <- d$family==f & d$method==m
    if(!is.null(truth)) use <- use & d$design==truth
    row <- d[use,,drop=FALSE]
    stopifnot(nrow(row)==1L)
    row
  }
  rate <- function(m,f,truth) {
    x <- one(det,f,m,truth)
    sprintf("%d/%d",x$detected,x$returned)
  }
  methods <- names(proxy_method_labels)
  result_rows <- t(vapply(methods,function(m) c(proxy_method_labels[[m]],
    rate(m,"scalar","symmetric"),rate(m,"scalar","asymmetric"),rate(m,"factor","symmetric"),rate(m,"factor","asymmetric")),character(5L)))
  foot <- function(f) {
    row <- one(mixing,f,"two_weak_estimated")
    sprintf("%d/%d",row$returned-row$passed,row$returned)
  }
  fieller_rows <- t(vapply(names(proxy_families),function(f) {
    v <- moment[moment$family==f,,drop=FALSE]
    stopifnot(nrow(v)==1L)
    c(proxy_families[[f]],sprintf("%d/%d",v$bounded,v$available),sprintf("%d/%d",v$covered,v$available),
      sprintf("%.3f",v$median_denominator))
  },character(4L)))
  gw <- function(name) {
    x <- read(name)
    vapply(c(FALSE,TRUE),function(control) {
      p <- x$holm_p[if(control) x$arm!="production" else x$arm=="production"]
      stopifnot(length(p)>0L,all(is.finite(p)))
      sprintf("%d/%d",sum(p<.05),length(p))
    },character(1L))
  }
  scalar_gw <- gw("geweke_scalar.csv")
  factor_gw <- gw("factor_geweke.csv")
  gw_steps <- unique(subset(read("geweke_scalar.csv"),arm=="production",
                            select=c(sides,proxies,steps,divergences,depth_hits)))
  sens <- proxy_prior_sensitivity(results)
  prior_rows <- t(vapply(unique(sens$prior), function(p) {
    x <- sens[sens$prior==p,]
    x <- x[match(names(proxy_families),x$family),]
    c(p, sprintf("%.2f",c(x$reliability[1L], x$contrast[1L], x$reliability[2L], x$contrast[2L])))
  }, character(5)))
  mac <- function(key,value) paste0("\\newcommand{\\",key,"}{",value,"}")
  body <- function(m) paste(apply(m,1,paste,collapse=" & "),collapse=paste0(" ",strrep("\\",2),"\n"))
  show <- c("oracle","naive_weak","one_strong_estimated","one_weak_estimated","two_weak_estimated")
  scores <- function(f) sprintf("%.3f to %.3f",one(paths,f,"one_weak_estimated")$brier,
                                one(paths,f,"two_weak_estimated")$brier)
  tx <- c("% Rebuild with Rscript --vanilla validation/proxy_fair/report.R",
      mac("StudyN",sum(status$returned)),mac("AttemptsN",nrow(status)),
      mac("ScalarGW",scalar_gw[1]),mac("ScalarControl",scalar_gw[2]),
      mac("FactorGW",factor_gw[1]),mac("FactorControl",factor_gw[2]),
      mac("ScalarGWDiv",sum(gw_steps$divergences)),mac("ScalarGWSteps",sum(gw_steps$steps)),
      mac("ScalarFlag",foot("scalar")),mac("FactorFlag",foot("factor")),
      mac("ScalarBrier",scores("scalar")),mac("FactorBrier",scores("factor")),
      mac("FiellerUnbounded",moment$all_real[moment$family=="scalar"]+
          moment$disjoint[moment$family=="scalar"]+moment$half_line[moment$family=="scalar"]),
      mac("FiellerTested",moment$available[moment$family=="scalar"]),
      mac("PrimaryRows",body(result_rows[show,,drop=FALSE])),mac("FiellerRows",body(fieller_rows)),
      mac("PriorRows",body(prior_rows)))
  writeLines(tx,file.path(slides,"results.tex"))
  if(is.null(readme)) return(invisible(NULL))
  markdown <- function(m) apply(m,1,function(row) paste("|",paste(row,collapse=" | "),"|"))
  f3 <- function(x) sprintf("%.3f",x)
  pct <- function(x) sprintf("%.1f%%",100*x)
  m <- "two_weak_estimated"
  primary <- subset(read("primary_irfs.csv"),design=="asymmetric" & method=="two_weak_estimated")
  primary <- primary[order(match(primary$family,names(proxy_families)), match(primary$quantity,c("positive","negative","contrast"))),]
  score_methods <- c("naive_weak","one_weak_fixed","one_weak_estimated","two_weak_estimated")
  path_rows <- paths[paths$method %in% score_methods,]
  path_rows <- path_rows[order(match(path_rows$family,names(proxy_families)),match(path_rows$method,score_methods)),]
  pairs <- subset(read("paired_estimators.csv"), design=="asymmetric" & method=="two_weak_estimated" &
                  reference %in% c("naive_weak","one_weak_estimated"))
  pairs <- pairs[order(match(pairs$family,names(proxy_families)),
                       match(pairs$reference,c("naive_weak","one_weak_estimated"))),]
  hmc <- read("hmc.csv")
  warm <- subset(hmc,family=="scalar" & method=="two_weak_estimated" & design=="asymmetric")
  stopifnot(nrow(warm)==1L)
  target_all <- subset(read("primary_irfs.csv"), design=="asymmetric" & quantity=="contrast")
  recovery <- function(f) sprintf("%.3f to %.3f",one(target_all,f,"one_weak_estimated")$rmse,
                                  one(target_all,f,"two_weak_estimated")$rmse)
  md <- c(sprintf("**%s of %s fits returned.** Each main comparison uses 64 matched datasets per truth and estimator. The two additional prior-sensitivity specifications use the first eight datasets. With two weak proxies and estimated reliability, the 90%% interval for the horizon-2 sign contrast excluded zero in **%s** asymmetric scalar datasets and **%s** asymmetric panels. Under symmetric truth the corresponding counts were %s and %s.",sum(status$returned),nrow(status),rate(m,"scalar","asymmetric"),rate(m,"factor","asymmetric"),rate(m,"scalar","symmetric"),rate(m,"factor","symmetric")),
    "", sprintf("With estimated reliabilities, adding a second independent weak reading reduced the root mean squared error of the contrast from %s for the scalar outcome and from %s for the panel anchor. The panel reduction is small relative to its Monte Carlo uncertainty. Posterior sign probabilities became more accurate in both models. Only %d of %d two-reading panel fits under asymmetric truth met the prespecified mixing diagnostics for this contrast.",recovery("scalar"),recovery("factor"),one(mixing,"factor",m)$passed,one(mixing,"factor",m)$returned),
    "", "The table counts detections among returned fits at the prespecified horizon. The naive fits use the raw reading, whose population standard deviation is one, as the shock. The known-shock fits see the generating innovation. In the main comparison, each joint fit uses either an external calibration or a Beta(1,1) prior for each reliability.",
    "", "| Shock input | Scalar, symmetric | Scalar, asymmetric | Factor, symmetric | Factor, asymmetric |",
    "|---|---:|---:|---:|---:|",markdown(result_rows),
    "", "[Detection counts, exact binomial intervals and MC errors](results/primary_detection.csv) · [Paired differences between designs](results/paired_detection.csv)",
    "", "For two weak readings under asymmetric truth, these are the effects of equally sized structural shocks on the scalar outcome and the panel anchor. Coverage is scored at horizon 2, using a pointwise 95% interval for signed interventions and a central 90% interval for their slope contrast.",
    "", "| Outcome | Estimand | Truth | Mean estimate | Bias | RMSE | Coverage (MCSE in pp) |",
    "|---|---|---:|---:|---:|---:|---:|",
    markdown(with(primary,cbind(proxy_families[family],quantity,f3(truth),f3(mean_estimate),f3(bias),f3(rmse),
        sprintf("%s (%.1f)",pct(coverage),100*coverage_mcse)))),
    "", "[All horizons and measured series](results/irf_by_horizon.csv) · [Recovery averaged over the full curve](results/irf_by_curve.csv) · [Response figure](slides/figures/irf_recovery.pdf)",
    "", "Shock histories are scored over the 91 likelihood dates. Sign accuracy uses a 0.5 posterior probability cutoff. The Brier score is the mean squared error of the probability of a positive shock. Smaller Brier scores indicate more accurate probabilities.",
    "", "| Outcome | Shock input | Correlation | Sign accuracy | Brier score |",
    "|---|---|---:|---:|---:|",markdown(with(path_rows,cbind(proxy_families[family],proxy_method_labels[method],
        f3(correlation),pct(sign_accuracy),f3(brier)))),
    "", "[Shock recovery and MC errors](results/shock_recovery.csv) · [Calibration bins](results/sign_calibration.csv) · [Calibration figure](slides/figures/sign_calibration.pdf)",
    "", "How much does a second independent reading change the estimate? The table compares the joint fit with two weak readings to a fit using the first reading alone on the same asymmetric datasets. Differences equal the two-reading error minus the comparison error. Negative values favor the two-reading fit. Parentheses give paired Monte Carlo standard errors.",
    "", "| Outcome | Single-reading comparison | Pairs | Change in horizon-2 contrast MSE | Change in sign Brier score |",
    "|---|---|---:|---:|---:|", markdown(with(pairs,cbind(proxy_families[family],proxy_method_labels[reference],pairs,
      sprintf("%.3f (%.3f)",primary_mse_difference,primary_mse_difference_mcse),
      sprintf("%.3f (%.3f)",brier_difference,brier_difference_mcse)))),
    "", "With two weak readings, the independence-based moment uses the same observations for both proxy covariances. The number of bounded sets measures how often the ratio was informative at horizon 2 under asymmetric truth. Coverage includes the disjoint and unbounded sets.",
    "", "| Outcome | Bounded / available | Covered / available | Median proxy covariance |",
    "|---|---:|---:|---:|",markdown(fieller_rows),"", "[Fieller sets at every horizon](results/two_proxy_moment.csv)",
    "", sprintf("For the two-weak estimated-reliability fits under asymmetric truth, the primary contrast triggered a mixing flag in **%s** scalar datasets and **%s** panels. Passing requires finite R-hat below 1.01 and bulk and tail ESS of at least 400. All returned fits enter the reported recovery rates. [Target diagnostics](results/target_diagnostics.csv) · [All returned and diagnostic-qualified estimates](results/qualified_targets.csv)",foot("scalar"),foot("factor")),
    "", sprintf("The Holm-adjusted Geweke tests at 5%% rejected %s production moments for the scalar sampler and %s for the factor sampler. With the proxy deliberately misdated, the counts were %s and %s. These are checks of posterior invariance for the moments and transitions tested. [Scalar Geweke results](results/geweke_scalar.csv) · [Factor Geweke results](results/factor_geweke.csv) · [Scalar numerical checks](results/scalar_checks.csv) · [Factor numerical checks](results/factor_checks.csv)",scalar_gw[1],factor_gw[1],scalar_gw[2],factor_gw[2]))
  sampler_notes <- c("", sprintf("Among the %d asymmetric scalar fits with two weak readings and estimated reliability, %d had at least one divergent post-warmup transition, and %d reached maximum tree depth. The scalar Geweke experiment used a separate fixed-step transition and recorded %d divergences in %d production transitions and %d tree-depth hits. [HMC diagnostics by design](results/hmc.csv) · [Diagnostics by chain](results/hmc_chains.csv.gz)",warm$fits,warm$fits_divergent,warm$fits_depth_hit,sum(gw_steps$divergences),sum(gw_steps$steps),sum(gw_steps$depth_hits)))
  longer <- read("longer_example.csv")
  long_scalar <- subset(longer,family=="scalar" & multiplier==4L)
  chain_check <- c("", "For the first asymmetric dataset with two weak readings, we also quadrupled the length of each chain, including warmup. These additional fits check the two worked examples and are excluded from the study counts.",
    "", "| Outcome | Iterations per chain | Mean contrast | 90% interval | R-hat | Bulk ESS | Tail ESS |",
    "|---|---:|---:|---:|---:|---:|---:|",
    markdown(with(longer,cbind(proxy_families[family],iter,f3(mean),sprintf("[%.3f, %.3f]",low90,high90),
                               f3(rhat),round(ess_bulk),round(ess_tail)))), "",
    sprintf("The longer scalar run had %d divergences in %d post-warmup draws. These comparisons concern one fixed dataset. [Chain-length experiment](mc_longer_example.R) · [Unrounded results](results/longer_example.csv)",
            long_scalar$divergences,long_scalar$chains*(long_scalar$iter-long_scalar$warmup)))
  hmc_all <- sprintf("Across all %d scalar proxy fits, %d fits had at least one divergence. The sampler recorded %d divergences in %d post-warmup transitions, %d maximum-depth hits, and %d of %d chains with nonfinite E-BFMI or E-BFMI below 0.3.",
         sum(hmc$fits),sum(hmc$fits_divergent),sum(hmc$divergences),sum(hmc$postwarmup),
         sum(hmc$treedepth_hits),sum(hmc$chains_low_ebfmi),sum(hmc$chains))
  extra <- c(sampler_notes,"",hmc_all,chain_check, "", "The sensitivity comparison uses the same eight asymmetric datasets for each prior on a single weak reading. Its true reliability is 0.25 and the true contrast is 0.788. The last two columns average posterior means over datasets with all three fits available.",
    "", "| Outcome | Reliability prior | Matched datasets | Estimated reliability | Estimated contrast |",
    "|---|---|---:|---:|---:|", markdown(with(sens,cbind(proxy_families[family],prior,datasets,f3(reliability),f3(contrast)))), "",
    "Fixed-reliability fits use their calibrated signal share throughout. The estimated-reliability rows measure how well the data and priors recover that share. [Measurement parameter recovery](results/proxy_parameters.csv) · [Paired estimator comparisons and MC errors](results/paired_estimators.csv)")
  lines <- readLines(readme,warn=FALSE)
  first <- which(lines=="<!-- BEGIN PROXY RESULTS -->")
  last <- which(lines=="<!-- END PROXY RESULTS -->")
  stopifnot(length(first)==1L,length(last)==1L,first<last)
  writeLines(c(lines[seq_len(first)],md,extra,lines[last:length(lines)]),readme)
}

if (sys.nframe()==0L) proxy_report()
