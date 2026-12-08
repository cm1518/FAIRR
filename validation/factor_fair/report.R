# From the checkout root: Rscript --vanilla validation/factor_fair/report.R
# Both documents and vector figures use the same completed, seeded study.
root <- "validation/factor_fair"
source(file.path(root, "mc_design.R"))

response_figure <- function(tab, panels, filename) {
  use <- do.call(rbind, lapply(seq_len(nrow(panels)), function(j) {
    tab[tab$series == panels$series[j] & tab$shock == panels$shock[j], ]
  }))
  lim <- range(c(0,use$truth,use$mean_estimate))
  lim <- range(pretty(lim, n=5))
  colors <- c(positive="#00796F",negative="#A14D31")
  grDevices::pdf(filename, width=6.0, height=2.32, pointsize=9, useDingbats=FALSE)
  on.exit(grDevices::dev.off())
  par(mfrow=c(1,nrow(panels)), mar=c(2.2,2.6,1.25,.4), oma=c(2.25,0,0,0),
      las=1, bty="n", tcl=-.2, mgp=c(1.2,.25,0), fg="#15363C", col.axis="#38545B")
  for (j in seq_len(nrow(panels))) {
    g <- subset(use,series == panels$series[j] & shock == panels$shock[j])
    plot(NA, xlim=c(0,12),ylim=lim,xlab="",ylab="",axes=FALSE)
    abline(h=pretty(lim,4),col="#DFE8E8")
    abline(h=0,col="#9CAFB0")
    axis(1,at=c(0,3,6,9,12),cex.axis=.87)
    axis(2,at=pretty(lim,4),cex.axis=.87,tick=FALSE)
    mtext("Horizon",1,line=1.1,cex=.82)
    mtext(panels$title[j],3,adj=0,line=.16,font=2,cex=.95)
    for (s in names(colors)) {
      v <- g[g$sign==s, ]
      v <- v[order(v$horizon),]
      stopifnot(identical(as.integer(v$horizon),0:12))
      lines(v$horizon,v$truth,col=colors[s],lwd=2,lty=2)
      lines(v$horizon,v$mean_estimate,col=colors[s],lwd=1.8)
      points(v$horizon,v$mean_estimate,col=colors[s],pch=16,cex=.35)
    }
  }
  par(fig=c(0,1,0,1),oma=rep(0,4),mar=rep(0,4),new=TRUE)
  plot.new()
  legend(.5,.014,xjust=.5,yjust=.5,horiz=TRUE,bty="n",cex=.96,
         legend=c("+1 truth","+1 mean","-1 truth","-1 mean"),
         col=rep(colors,each=2),lwd=1.8,lty=c(2,1,2,1),pch=c(NA,16,NA,16),pt.cex=.48)
}

factor_report <- function(results, slides, readme=NULL, checks=results) {
  read <- function(f) read.csv(file.path(results,paste0(f,".csv")),stringsAsFactors=FALSE)
  config <- read("configuration")
  if (!is.null(readme)) stopifnot(config$stage=="report",config$replications==64L)
  dir.create(file.path(slides,"figures"),recursive=TRUE,showWarnings=FALSE)
  h <- subset(read("irf_by_horizon"),design=="asymmetric")
  peaks <- do.call(rbind,lapply(split(h,interaction(h[c("series","shock","sign")],drop=TRUE)),
       function(g) g[which.max(abs(g$truth)),,drop=FALSE]))
  selection <- factor_mc_targets[1:3,c("series","shock")]
  peaks <- merge(selection,peaks,by=c("series","shock"))
  peaks <- peaks[order(match(peaks$shock, selection$shock),match(peaks$sign,c("positive","negative"))),]
  stopifnot(nrow(peaks)==6)
  shock <- subset(read("shock_recovery"),design=="asymmetric")
  factor_paths <- subset(read("factor_recovery"),design=="asymmetric")
  loadings <- subset(read("loadings"),design=="asymmetric" & !fixed)
  d <- read("diagnostics")
  all <- subset(d,group=="all")
  stat <- read("status")
  det <- read("contrasts")
  alt <- subset(det,design=="asymmetric")
  null <- subset(det,design=="symmetric")
  contrast <- merge(null,alt,by=c("series","shock","horizon","role"),suffixes=c("_null","_alt"))
  contrast <- contrast[match(factor_mc_targets$role,contrast$role),]
  stopifnot(!anyNA(contrast$role))
  gw <- read.csv(file.path(checks,"geweke.csv"))
  gw_count <- function(which_arm) {
    p <- gw$holm_p[gw$arm==which_arm]
    stopifnot(length(p)==54L,all(is.finite(p)))
    sprintf("%d/%d",sum(p<.05),length(p))
  }
  example <- readRDS(file.path(results,"worked_example.rds"))
  ex <- example$fit$irf$unit_response$mean["series03","observed","negative","3"]
  lbl <- c(observed="Observed",latent1="Latent 1",latent2="Latent 2")
  to_sign <- function(x) ifelse(x=="positive","+1","-1")
  f3 <- function(x) sprintf("%.3f",x)
  pct <- function(x) sprintf("%.1f",100*x)
  peak_rows <- with(peaks,cbind(paste0(lbl[shock]," $h=",horizon,"$"),to_sign(sign),
      f3(truth),f3(mean_estimate),f3(rmse),pct(coverage),pct(coverage_mcse)))
  ct_rows <- with(contrast[1:3,],cbind(lbl[shock],paste0(detected_null,"/",tested_null),
                                        paste0(detected_alt,"/",tested_alt)))
  sh_rows <- with(shock,cbind(lbl[shock],f3(correlation),pct(sign_accuracy),pct(coverage)))
  table_body <- function(m) paste(apply(m,1,paste,collapse=" & "),collapse=" \\\\ \n")
  mac <- function(n,x) paste0("\\newcommand{\\",n,"}{",x,"}")
  complete <- paste(sum(stat$returned),"of",nrow(stat),"fits returned")
  flag <- paste(sum(all$flagged),"of",sum(all$returned),"returned fits triggered at least one diagnostic flag")
  # Evaluate mixing for the exact reported estimands. A fit-wide maximum can
  # come from a different shock, horizon, or Gaussian shape parameter.
  targeted <- subset(read("diagnostic_qualified_targets"),design=="asymmetric" & kind=="contrast")
  targeted <- targeted[match(factor_mc_targets$role,targeted$role),]
  stopifnot(!anyNA(targeted$role))
  exact_pass <- with(targeted,sprintf("%d/%d",qualified,returned))
  tx <- c("% Auto-generated by validation/factor_fair/report.R from saved study results.",
         mac("PeakRows",table_body(peak_rows)),mac("ContrastRows",table_body(ct_rows)),
         mac("ShockRows",table_body(sh_rows)),mac("Completion",complete),mac("FlagCount",flag),
         mac("GewekeActual",gw_count("production")),mac("GewekeControl",gw_count("shifted")),
         mac("ExampleValue",f3(ex)),mac("ChainIters",as.character(config$iter)),
         mac("WarmIters",as.character(config$warmup)),mac("ThinIters",as.character(config$thin)),
         mac("ObservedPass",exact_pass[1]),mac("FirstLatentPass",exact_pass[2]),
         mac("SecondLatentPass",exact_pass[3]),
         mac("MixedDetect",sprintf("%d/%d",contrast$detected_alt[4],contrast$tested_alt[4])),
         mac("LagDetect",sprintf("%d/%d",contrast$detected_alt[5],contrast$tested_alt[5])))
  writeLines(tx,file.path(slides,"results.tex"))
  response_figure(h,transform(selection,title=c("Observed / anchor 1","Latent 1 / anchor 1","Latent 2 / anchor 2")),
                  file.path(slides,"figures/anchor_recovery.pdf"))
  response_figure(h,transform(factor_mc_targets[4:5,c("series","shock")],title=c("Observed / series 3","Latent 1 / series 4")),
                  file.path(slides,"figures/panel_recovery.pdf"))
  if(is.null(readme)) return(invisible(NULL))
  dx <- function(rows) apply(as.matrix(rows),1,function(row) paste("|",paste(row,collapse=" | "),"|"))
  obs <- peaks[peaks$shock=="observed",]
  head_result <- sprintf("At the observed shock's two true peak horizons, the mean responses on the first anchor were **%.3f** for a +1 shock (truth %.3f) and **%.3f** for a −1 shock (truth %.3f). At horizon 3 the signed-slope difference excluded zero in **%d/%d asymmetric panels** and **%d/%d symmetric panels**. The chains met the mixing thresholds for this contrast in %s asymmetric panels.",
      obs$mean_estimate[1],obs$truth[1],obs$mean_estimate[2],obs$truth[2],contrast$detected_alt[1],
      contrast$tested_alt[1],contrast$detected_null[1],contrast$tested_null[1],exact_pass[1])
  md <- c(head_result,"",sprintf("Each design used %d datasets. Across the two designs, %s. Each of four chains ran for %s sweeps, including %s warmup. Thinning by %d retained %d draws per chain. %s. [Run settings](results/configuration.csv) · [All attempts](results/status.csv) · [Mixing by parameter group](results/diagnostics.csv)",
     config$replications,complete,format(config$iter,big.mark=","),format(config$warmup,big.mark=","),
     config$thin,(config$iter-config$warmup)%/%config$thin, paste0(toupper(substr(flag,1,1)),substring(flag,2))),
     "", "The table compares unit responses at their true peak horizons in the asymmetric design. Each mean averages the posterior means across datasets. Coverage is the frequency with which the pointwise 95% interval includes the true ordinate, conditional on a fit returning. The final column is its Monte Carlo standard error in percentage points.",
     "", "| Shock | Series | Unit shock | Horizon | Truth | Mean | RMSE | Coverage | MCSE (pp) |",
     "|---|---|---:|---:|---:|---:|---:|---:|---:|",
     with(peaks,dx(cbind(lbl[shock],series,to_sign(sign),horizon,f3(truth),f3(mean_estimate),f3(rmse),paste0(pct(coverage),"%"),pct(coverage_mcse)))),
     "", "[Every horizon including failed-attempt denominators](results/irf_by_horizon.csv) · [Coverage averaged over estimable horizons](results/irf_by_curve.csv)",
     "", "The asymmetry test compares signed slopes at a common horizon. It counts samples whose central 90% interval excludes zero. All five contrasts were selected before the reporting runs. The final column counts asymmetric datasets whose chains met the diagnostic thresholds for that specific contrast. All returned fits contribute to the detection counts.",
     "", "| Series | Shock | Horizon | True contrast under asymmetry | Detections under symmetry | Detections under asymmetry | Passed mixing check under asymmetry |",
     "|---|---|---:|---:|---:|---:|---:|",
     with(contrast,dx(cbind(series,lbl[shock],horizon,f3(truth_alt),paste0(detected_null,"/",tested_null),paste0(detected_alt,"/",tested_alt),exact_pass))),
     "", "The mixing check requires finite rank-normalized split R-hat below 1.01 and both bulk and tail effective sample sizes of at least 400. When a contrast fails, posterior simulation adds uncertainty to the estimated interval and detection decision. The files below also give Monte Carlo coverage and RMSE among the fits that met each target's thresholds. [Contrast estimates and exact binomial intervals](results/contrasts.csv) · [Paired detection differences and Monte Carlo errors](results/paired_detection.csv) · [Target-specific mixing](results/target_mixing.csv) · [All fits and diagnostic-qualified fits](results/diagnostic_qualified_targets.csv)",
     "", "Latent histories are measured on the 188 likelihood dates, in the original recursive orientation. Sign accuracy classifies an innovation as positive when its posterior probability is at least one half.",
     "", "| Latent shock | Mean correlation (MCSE) | Path RMSE | Sign accuracy (MCSE, pp) | 95% coverage |", "|---|---:|---:|---:|---:|",
     with(shock,dx(cbind(lbl[shock],sprintf("%.3f (%.3f)",correlation,correlation_mcse),f3(rmse),sprintf("%s%% (%s)",pct(sign_accuracy),pct(sign_accuracy_mcse)),paste0(pct(coverage),"%")))),
     "", sprintf("Under asymmetric truth the posterior mean factor histories correlated %.3f and %.3f with their generating paths for anchors 1 and 2. Across the %d free loading coefficients, posterior means had RMSE %.3f. [Shock histories](results/shock_recovery.csv) · [Factors](results/factor_recovery.csv) · [Loadings](results/loadings.csv)",
       factor_paths$correlation[match("factor1",factor_paths$factor)],
       factor_paths$correlation[match("factor2",factor_paths$factor)],nrow(loadings),
       sqrt(weighted.mean(loadings$rmse^2,loadings$returned))),
     "", sprintf("With 1,024 independent prior-predictive paths per specification, %s production moments rejected after Holm adjustment at 5%%. A one-period lag error in the observed shock rejected %s moments across the two specifications using 256 paths each. [Geweke moment estimates](results/geweke.csv) · [Exact numerical checks](results/checks.csv)",gw_count("production"),gw_count("shifted")))
  lines <- readLines(readme)
  first <- which(lines=="<!-- BEGIN GENERATED FACTOR RESULTS -->")
  last <- which(lines=="<!-- END GENERATED FACTOR RESULTS -->")
  stopifnot(length(first)==1L,length(last)==1L,first<last)
  writeLines(c(lines[seq_len(first)],md,lines[last:length(lines)]),readme)
}

if (sys.nframe()==0L) factor_report(file.path(root,"results"),file.path(root,"slides"),file.path(root,"README.md"))
