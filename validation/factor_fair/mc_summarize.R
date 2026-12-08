# Rscript --vanilla validation/factor_fair/mc_summarize.R [results directory]
source("validation/factor_fair/mc_design.R")
args <- commandArgs(trailingOnly=TRUE)
dir <- if(length(args)) args[1] else "validation/factor_fair/results"
config <- read.csv(file.path(dir,"configuration.csv"))
jobs <- expand.grid(design=factor_mc_designs,replication=seq_len(config$replications),stringsAsFactors=FALSE)
paths <- file.path(dir,"checkpoints",sprintf("%s-%03d.rds",jobs$design,jobs$replication))
stopifnot(all(file.exists(paths)))
runs <- lapply(paths,readRDS)
stack <- function(tag) do.call(rbind,lapply(runs,"[[",tag))
put <- function(x,stem) write.csv(x,file.path(dir,paste0(stem,".csv")),row.names=FALSE)
raw <- function(x,stem) {
  con <- gzfile(file.path(dir,paste0(stem,".csv.gz")),"wt")
  on.exit(close(con))
  write.csv(x,con,row.names=FALSE)
}
groups <- function(x,keys) split(x,interaction(x[keys],drop=TRUE,lex.order=TRUE))
combine <- function(x,keys,fn) do.call(rbind,lapply(groups(x,keys),function(g) cbind(g[1,keys,drop=FALSE],fn(g))))
se <- function(x) if (length(x)>1L) sd(x)/sqrt(length(x)) else NA_real_
root_se <- function(v) if (mean(v)>0) se(v)/(2*sqrt(mean(v))) else 0
status <- stack("status")
stopifnot(!anyDuplicated(status[c("design","replication")]),nrow(status)==nrow(jobs))
put(status,"status")
attempts <- table(status$design)
put(combine(status,"design",function(g) data.frame(attempted=nrow(g),returned=sum(g$returned),
            failed=sum(!g$returned),median_elapsed=median(g$elapsed),max_elapsed=max(g$elapsed))),
    "attempts")
if (!any(status$returned)) stop("No attempted fit returned usable posterior summaries; inspect status.csv.")

score <- function(g) {
  attempted <- unname(attempts[g$design[1]])
  returned <- nrow(g)
  all_cover <- c(g$covered,rep(0,attempted-returned))
  data.frame(truth=mean(g$truth),attempted,returned,mean_estimate=mean(g$estimate),
    bias=mean(g$error),bias_mcse=se(g$error),rmse=sqrt(mean(g$mse)),rmse_mcse=root_se(g$mse),
    coverage=mean(g$covered),coverage_mcse=se(g$covered),returned_and_covered=mean(all_cover),
    returned_and_covered_mcse=se(all_cover),average_width=mean(g$width))
}
make_loss <- function(x) transform(x,error=estimate-truth,mse=(estimate-truth)^2,
                                    covered=as.numeric(low<=truth & truth<=high),width=high-low)
irfs <- stack("irfs")
raw(irfs,"irf_replications")
irfs <- make_loss(irfs)
keys <- c("design","series","shock","sign")
summary <- combine(irfs,c(keys,"horizon","fixed"),score)
put(summary,"irf_by_horizon")
peaks <- do.call(rbind,lapply(groups(summary,keys),function(g) {
  g <- g[order(g$horizon),]
  g[which.max(abs(g$truth)),,drop=FALSE]
}))
put(peaks,"peak_responses")
# Average each independent dataset's errors/coverage over its estimable horizons.
# Exclude the sole deterministic impact zero from this denominator.
x <- irfs[!irfs$fixed, ]
values <- c("truth","estimate","error","mse","covered","width")
curves <- aggregate(x[values],x[c(keys,"replication")],mean)
put(combine(curves,keys,score),"irf_by_curve")
targets <- merge(summary,factor_mc_targets,by=c("series","shock","horizon"))
put(targets,"target_responses")

contrast <- stack("contrasts")
raw(contrast,"contrast_replications")
contrast <- make_loss(contrast)
summarize_contrast <- function(g) {
  s <- score(g)
  detected <- sum(g$low>0 | g$high<0)
  ci <- binom.test(detected,nrow(g))$conf.int
  cbind(s,detected,tested=nrow(g),detection_rate=detected/nrow(g),
        exact_lo=ci[1],exact_hi=ci[2],returned_and_detected=detected/s$attempted)
}
put(combine(contrast,c("design","series","shock","horizon","role"),summarize_contrast),"contrasts")
tests <- expand.grid(replication=seq_len(config$replications),role=factor_mc_targets$role,stringsAsFactors=FALSE)
tests <- merge(tests,factor_mc_targets,by="role")
for (design in factor_mc_designs) {
  d <- contrast[contrast$design==design,c("replication","role","low","high")]
  d$reject <- d$low>0 | d$high<0
  d$returned <- TRUE
  d <- d[c("replication","role","reject","returned")]
  names(d)[3:4] <- paste0(names(d)[3:4],"_",design)
  tests <- merge(tests,d,by=c("replication","role"),all.x=TRUE)
}
put(combine(tests,c("series","shock","horizon","role"),function(g) {
  paired <- !is.na(g$returned_symmetric) & !is.na(g$returned_asymmetric)
  null <- !is.na(g$reject_symmetric) & g$reject_symmetric
  alt <- !is.na(g$reject_asymmetric) & g$reject_asymmetric
  change <- as.integer(alt)-as.integer(null)
  data.frame(pairs_attempted=nrow(g),pairs_returned=sum(paired),null_returned_and_detected=mean(null),
             alt_returned_and_detected=mean(alt),difference=mean(change),paired_mcse=se(change))
}),"paired_detection")
path_summary <- function(g) {
  out <- data.frame(attempted=unname(attempts[g$design[1]]),returned=nrow(g),dates_per_fit=g$dates[1],
    correlation=mean(g$correlation),correlation_mcse=se(g$correlation),rmse=sqrt(mean(g$mse)),
    rmse_mcse=root_se(g$mse),coverage=mean(g$coverage),coverage_mcse=se(g$coverage))
  if ("sign_accuracy" %in% names(g)) {
    out$sign_accuracy <- mean(g$sign_accuracy)
    out$sign_accuracy_mcse <- se(g$sign_accuracy)
    out$brier <- mean(g$brier)
    out$brier_mcse <- se(g$brier)
  }
  out
}
shocks <- stack("shocks")
raw(shocks,"shock_replications")
put(combine(shocks,c("design","shock"),path_summary),"shock_recovery")
factors <- stack("factors")
raw(factors,"factor_replications")
put(combine(factors,c("design","factor"),path_summary),"factor_recovery")
loadings <- stack("loadings")
raw(loadings,"loading_replications")
put(combine(make_loss(loadings),c("design","series","factor","fixed"),score),"loadings")
dg <- stack("diagnostics")
raw(dg,"diagnostic_replications")
weave <- stack("interweaving")
if (!is.null(weave)) {
  raw(weave,"interweaving_chains")
  put(combine(weave,c("design","move"),function(g) data.frame(
    returned=length(unique(g$replication)), chains=nrow(g), attempted=sum(g$attempted),accepted=sum(g$accepted),
    rejection_rate=sum(g$rejected)/sum(g$attempted),acceptance_rate=sum(g$accepted)/sum(g$attempted),
    nonfinite=sum(g$nonfinite),median_tuning=median(g$tuning))),"interweaving")
}
put(combine(dg,c("design","group"),function(g) {
  data.frame(attempted=unname(attempts[g$design[1]]),returned=nrow(g),terms_per_fit=g$terms[1],
             flagged=sum(g$rhat_flag|g$ess_flag),rhat_flagged=sum(g$rhat_flag),ess_flagged=sum(g$ess_flag),
             nonfinite_fits=sum(g$nonfinite>0),median_max_rhat=median(g$max_rhat,na.rm=TRUE),
             median_min_bulk=median(g$min_bulk,na.rm=TRUE),median_min_tail=median(g$min_tail,na.rm=TRUE))
}),"diagnostics")
target_mixing <- stack("target_mixing")
if (!is.null(target_mixing)) {
  raw(target_mixing,"target_mixing_replications")
  put(combine(target_mixing,c("design","series","shock","horizon","role","kind"),function(g) {
    good <- is.finite(g$rhat)&is.finite(g$ess_bulk)&is.finite(g$ess_tail)
    data.frame(attempted=unname(attempts[g$design[1]]),returned=nrow(g),
               flagged=sum(!good|g$rhat>=1.01|g$ess_bulk<400|g$ess_tail<400),
               median_rhat=median(g$rhat,na.rm=TRUE),median_ess_bulk=median(g$ess_bulk,na.rm=TRUE),
               median_ess_tail=median(g$ess_tail,na.rm=TRUE))
  }),"target_mixing")
  target_irfs <- merge(irfs,factor_mc_targets,by=c("series","shock","horizon"))
  target_irfs$kind <- target_irfs$sign
  contrast$kind <- "contrast"
  key <- c("design","replication","series","shock","horizon","role","kind")
  scores <- rbind(target_irfs[c(key,"error","mse","covered")],contrast[c(key,"error","mse","covered")])
  tagged <- merge(scores,target_mixing[c(key,"rhat","ess_bulk","ess_tail")],by=key)
  stopifnot(nrow(tagged)==nrow(scores))
  put(combine(tagged,setdiff(key,"replication"),function(g) {
    pass <- with(g,is.finite(rhat)&is.finite(ess_bulk)&is.finite(ess_tail)&rhat<1.01&ess_bulk>=400&ess_tail>=400)
    x <- g[pass,]
    data.frame(attempted=unname(attempts[g$design[1]]),returned=nrow(g),qualified=nrow(x),
               nominal_coverage=if(g$kind[1]=="contrast") .90 else .95,
               coverage_all_returned=mean(g$covered),coverage_qualified=if(nrow(x)) mean(x$covered) else NA_real_,
               rmse_all_returned=sqrt(mean(g$mse)),rmse_qualified=if(nrow(x)) sqrt(mean(x$mse)) else NA_real_)
  }),"diagnostic_qualified_targets")
}
