# Verify exported tables from per-dataset quantities without loading FAIRR.
impact_verify <- function(out) {
  read <- function(f) utils::read.csv(file.path(out,f),stringsAsFactors=FALSE)
  stopifnot(all(file.exists(file.path(out,c("status.csv","resources.csv","budget.csv","pilots.csv",
    "production.tsv","selected.csv","source.rds","jobs.tsv","resource_attempts.csv")))))
  s <- read("status.csv"); r <- read("resources.csv"); b <- read("budget.csv")
  p <- read("pilots.csv"); sel <- read("selected.csv")
  j <- read.delim(file.path(out,"jobs.tsv"))
  plan <- read.delim(file.path(out,"production.tsv"))
  stopifnot(nrow(b)==1L,nrow(j)==1L,b$pilot_job==j$pilot,b$tasks==12*b$replications,
    b$tasks==nrow(s),identical(s$task,plan$task),identical(s$iter,plan$iter),
    identical(s$replication,plan$replication),identical(s$cell,plan$cell),
    nrow(r)==12L,sum(r$planned)==b$tasks,sum(r$returned)==sum(s$state=="returned"),
    sum(r$failed)==sum(s$state=="failed"),sum(r$missing)==sum(s$state=="missing"),
    all(s$state %in% c("returned","failed","missing")),nrow(sel)==12L,
    setequal(p$cell,1:12),all(p$job==j$pilot),b$startup_seconds==60,
    all(sel$allowance==ceiling(b$safety_factor*sel$elapsed+b$startup_seconds)))
  if(identical(b$parameter_update,"joint")) {
    ok <- s$state=="returned"
    stopifnot(b$safety_factor==1.95,b$shock_update=="current",b$replications==23L,
              all(c("parameter_update","shock_update","block_attempts","block_accepts") %in% names(s)),
              all(s$parameter_update=="joint"),all(s$shock_update=="current"),
              all(plan$allowance==sel$allowance[match(plan$cell,sel$cell)]),
              all(s$block_attempts[ok]==4*6*s$iter[ok]/2),
              all(s$block_accepts[ok]>=0 & s$block_accepts[ok]<=s$block_attempts[ok]))
  } else stopifnot(b$safety_factor==1.5)
  same <- function(a,b) stopifnot(isTRUE(all.equal(as.numeric(a),as.numeric(b),tolerance=1e-8)))
  for(i in seq_len(nrow(r))) {
    z <- s[s$cell==r$cell[i],]
    same(r$planned[i],nrow(z))
    same(r$returned[i],sum(z$state=="returned")); same(r$passed[i],sum(z$passed,na.rm=TRUE))
    same(r$failed[i],sum(z$state=="failed")); same(r$missing[i],sum(z$state=="missing"))
  }
  done <- s[s$state=="returned",]
  if(!nrow(done)) return(invisible(TRUE))
  tar <- read("targets_datasets.csv.gz"); paths <- read("paths_datasets.csv.gz"); panel <- read("panel_datasets.csv.gz")
  stopifnot(nrow(tar)==21*nrow(done),nrow(panel)==81*nrow(done),
    nrow(paths)==sum(ifelse(done$input=="oracle",5L,6L)),
    all(tar$low<=tar$high),!anyDuplicated(tar[c("task","role","kind")]),
    !anyDuplicated(panel[c("task","shock","kind","horizon")]),!anyDuplicated(paths[c("task","path")]),
    all(panel$ordinates==243L),all(paths$dates==263L))
  for(d in list(tar,paths,panel)) {
    idx <- match(d$task,done$task)
    stopifnot(!anyNA(idx),all(d$cell==done$cell[idx]),all(d$truth_design==done$truth[idx]),
              all(d$input==done$input[idx]),all(d$estimator==done$estimator[idx]),all(d$replication==done$replication[idx]))
  }
  key <- function(df,cols) do.call(paste,c(df[cols],sep="/"))
  check <- function(data,summary,groups,fun) {
    k <- key(summary,groups); raw <- split(data,key(data,groups))
    stopifnot(!anyDuplicated(k),setequal(k,names(raw)))
    for(i in seq_len(nrow(summary))) {
      z <- raw[[k[i]]]
      same(summary$n[i],nrow(z))
      recovered <- fun(z)
      for(key in names(recovered)) same(summary[[key]][i],recovered[[key]])
    }
  }
  mean1 <- function(z) if(all(is.na(z))) NA_real_ else mean(z,na.rm=TRUE)
  mcse <- function(z) sd(z)/sqrt(length(z))
  check(tar,read("recovery.csv"),c("cell","role","kind"),function(z) {
    e <- z$estimate-z$truth; cover <- z$low<=z$truth & z$truth<=z$high
    err <- sqrt(as.numeric(crossprod(e))/length(e))
    exc <- z$low>0 | z$high<0
    passed <- !z$constant & is.finite(z$rhat) & z$rhat<1.01 &
      is.finite(z$bulk) & z$bulk>=400 & is.finite(z$tail) & z$tail>=400
    list(truth_value=z$truth[1],mean=mean(z$estimate),bias=mean(e),bias_mcse=mcse(e),rmse=err,
         rmse_mcse=if(length(e)<2L) NA_real_ else if(err==0) 0 else mcse(e^2)/(2*err),
         coverage=mean(cover),coverage_mcse=mcse(cover),excluded_zero=mean(exc),
         detection_mcse=mcse(exc),estimated=sum(!z$constant),pass=sum(passed))
  })
  check(panel,read("panel.csv"),c("cell","shock","kind","horizon"),function(z)
    list(rmse=sqrt(mean(z$mse)),bias=mean(z$bias),coverage=mean(z$coverage)))
  check(paths,read("paths.csv"),c("cell","path"),function(z)
    list(rmse=sqrt(mean1(z$mse)),correlation=mean1(z$correlation),coverage=mean1(z$coverage),
      brier=mean1(z$brier),accuracy=mean1(z$accuracy)))
  # Independently join each named estimator pair on the same simulated dataset.
  comparison <- read("paired.csv")
  for(pair in list(c("recursive","legacy"),c("dense","recursive"),c("dense","legacy"))) {
    k <- c("truth_design","input","role","kind","replication")
    left <- tar[tar$estimator==pair[1],]; right <- tar[tar$estimator==pair[2],]
    idx <- match(key(left,k),key(right,k))
    kept <- !is.na(idx); left <- left[kept,]; right <- right[idx[kept],]
    sub <- comparison[comparison$first==pair[1] & comparison$second==pair[2],]
    if(nrow(left)==0) {stopifnot(!nrow(sub)); next}
    left$diff <- (left$truth-left$estimate)^2-(right$truth-right$estimate)^2
    check(left,sub,k[-5],function(z) list(mse_difference=mean(z$diff),paired_mcse=mcse(z$diff)))
  }
  invisible(TRUE)
}
if(sys.nframe()==0L) {args <- commandArgs(TRUE);stopifnot(length(args)==1);impact_verify(args[1]);cat("Verified all returned dataset, pairing, and budget tables.\n")}
