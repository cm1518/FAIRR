# Independent check on each reporting cell, using only compressed per-dataset
# scores and recorded seeds. Run from the repository root. The optional
# replication count checks a complete prefix of the paired design.
# Rscript --vanilla validation/proxy_fair/mc_verify.R results_dir [replications]
source('validation/proxy_fair/mc_design.R')
args <- commandArgs(TRUE)
dir <- if(length(args)) args[1] else 'validation/proxy_fair/results'
replications <- if(length(args)>1L) as.integer(args[2L]) else 64L
stopifnot(length(args)<=2L,replications %in% 1:64)
read <- function(n) read.csv(file.path(dir,n),stringsAsFactors=FALSE)
status <- read('status.csv')
grid <- proxy_mc_grid('report')
stopifnot(nrow(grid)==2368L)
grid <- grid[grid$replication<=replications,]
key <- function(x,cols) do.call(paste,c(as.list(x[cols]),sep='/'))
eq <- function(a,b) {
  stopifnot(identical(length(a),length(b)),isTRUE(all.equal(as.numeric(a),as.numeric(b),tolerance=1e-9)))
}
names(grid)[names(grid)=='truth'] <- 'design'
ids <- c('family','method','design','replication')
stopifnot(identical(sort(key(status,ids)),sort(key(grid,ids))),
          !anyDuplicated(status[ids]),!anyDuplicated(as.vector(outer(status$fit_seed,0:3,'+'))))
eq(status$data_seed,32107000+status$replication)
fp <- read('source_id.csv')
stopifnot(all(nchar(fp$md5[fp$file=='installed shared library'])==32L),
          all(nchar(fp$md5[fp$file=='installed R functions'])==32L))
irfs <- read('irfs_replications.csv.gz')
metrics <- read('irf_by_horizon.csv')
keys <- c('family','method','design','series','horizon','quantity')
groups <- split(seq_len(nrow(irfs)),key(irfs,keys))
stopifnot(nrow(metrics)==length(groups),!anyDuplicated(irfs[c(ids,'series','horizon','quantity')]))
sums <- vapply(groups,function(i) {
  diff <- irfs$estimate[i]-irfs$truth[i]
  c(length(i),sum(irfs$estimate[i])/length(i),sqrt(sum(diff^2)/length(i)),
    sum(irfs$low[i]<=irfs$truth[i]&irfs$high[i]>=irfs$truth[i])/length(i))
},numeric(4))
eq(t(sums[,key(metrics,keys)]),as.matrix(metrics[c('returned','mean_estimate','rmse','coverage')]))
prespecified <- irfs[irfs$series %in% c('Y','series01') & irfs$quantity=='contrast' & irfs$horizon==2,]
tab <- read('primary_detection.csv')
first <- keys[1:3]
freq <- tapply(prespecified$low>0 | prespecified$high<0,key(prespecified,first),sum)
eq(freq[key(tab,first)],tab$detected)
eq(tab$positive_detections+tab$negative_detections,tab$detected)
# Check the retained likelihood dates and score the deterministic baseline
# estimates directly from the simulated target and readings in each replication.
paths <- read('paths_replications.csv.gz')
baselines <- paths[paths$method %in% c('oracle','naive_strong','naive_weak'),]
fields <- c('correlation','mse','sign_accuracy','brier')
for(id in unique(baselines$replication)) {
  x <- proxy_mc_data('symmetric',id)
  idx <- seq.int(x$H+1L,x$T)
  truth <- x$target[idx]
  signals <- list(oracle=truth,naive_strong=x$strong[idx,1L],naive_weak=x$weak[idx,1L])
  for(method in names(signals)) {
    s <- signals[[method]]
    error_sign <- (s>0)!=(truth>0)
    ref <- c(cor(s,truth),mean((s-truth)^2),1-mean(error_sign),mean(error_sign))
    rows <- baselines[baselines$replication==id & baselines$method==method,]
    stopifnot(all(rows$dates==length(idx)))
    eq(t(as.matrix(rows[fields])),rep(ref,nrow(rows)))
  }
}
# Independently reconstruct covariances for saved Fieller numerator/denominator
# in every dataset at the prespecified horizon, with centered readings.
mom <- read('moments_replications.csv.gz')
pick <- mom[mom$horizon==2 & mom$series %in% c('series01','Y'),]
pick <- pick[!duplicated(pick[c('family','replication','design')]),]
for(i in seq_len(nrow(pick))) {
  g <- pick[i,]
  x <- proxy_mc_data(g$design,g$replication)
  idx <- seq_len(x$T-2L)
  a <- x$weak[idx,1]; b <- x$weak[idx,2]
  y <- if(g$family=='scalar') x$scalar[idx+2L] else x$panel[idx+2L,1]
  den <- mean(a*b)-mean(a)*mean(b)
  num <- mean((a-mean(a))*(b-mean(b))*(y-mean(y)))
  eq(c(g$denominator,g$numerator,g$estimate),c(den,num,2*num/den/sqrt(2/pi)))
}
# Invert the HAC test at the true contrast without using the stored Fieller
# endpoints. Count a fixed/estimated measurement pair once for each dataset.
mkeys <- c('family','design','series','horizon')
unique_mom <- mom[!duplicated(mom[c(mkeys,'replication')]),]
ratio <- unique_mom$truth*sqrt(2/pi)/2
v <- with(unique_mom,se_numerator^2-2*ratio*cov_num_den+ratio^2*se_denominator^2)
included <- with(unique_mom,(numerator-ratio*denominator)^2<=qnorm((1+level)/2)^2*v)
covered <- tapply(included,key(unique_mom,mkeys),sum,na.rm=TRUE)
fieller <- read('two_proxy_moment.csv')
eq(covered[key(fieller,mkeys)],fieller$covered)
cal <- read('calibration_replications.csv.gz')
signs <- read('sign_calibration.csv')
bin_keys <- c(first,'bin')
positive <- tapply(cal$positive,key(cal,bin_keys),sum)
n <- tapply(cal$n,key(cal,bin_keys),sum)
eq(signs$positive_frequency,(positive/n)[key(signs,bin_keys)])
totals <- tapply(cal$n,key(cal,ids),sum)
eq(totals[key(paths,ids)],paths$dates)
hmc <- read('hmc_chains.csv.gz')
expected <- status$returned & status$family=='scalar' & !status$method %in% proxy_mc_methods[1:3]
stopifnot(nrow(hmc)==4L*sum(expected),all(hmc$postwarmup_draws==800L),
          !anyDuplicated(hmc[c(ids,'chain')]))
cat(sprintf('Verified %d attempted and %d returned fits, %d IRF scores, %d aggregate cells, %d Fieller moment pairs and %d HMC chains.\n',
            nrow(status),sum(status$returned),nrow(irfs),nrow(metrics),nrow(pick),nrow(hmc)))
