# Rscript --vanilla validation/impact_crc/selected_pilot.R
# Rebuild the selected-tier pilot tables from the frozen CRC chain traces.
source("validation/impact_crc/design.R")
out <- "validation/impact_crc/selected_pilot"
sel <- read.csv(file.path(out, "selected.csv"), stringsAsFactors=FALSE)
launch <- read.delim("validation/impact_crc/cluster/records/launch.tsv")
source_id <- readRDS("validation/impact_crc/pilot_results/source.rds")
near <- function(x, y) isTRUE(all.equal(unname(x), unname(y), tolerance=1e-8, check.attributes=FALSE))
stopifnot(identical(sel$cell, 1:12), all(sel$job==launch$pilot), all(sel$task==sel$cell))

data <- lapply(c("recursive","dense"), impact_data, rep=1L, stage="pilot")
names(data) <- c("recursive","dense")
all_targets <- list()
summary <- list()
for (i in seq_len(nrow(sel))) {
  row <- sel[i,]
  f <- file.path(out, "checkpoints", sprintf("cell-%02d.rds", i))
  stopifnot(unname(tools::md5sum(f))==row$md5)
  x <- readRDS(f)
  cfg <- x$config
  stopifnot(identical(x$source,source_id),cfg$cell==i,cfg$iter==row$iter,
    cfg$stage=="pilot",cfg$replication==1,cfg$truth==row$truth,cfg$input==row$input,
    cfg$estimator==row$estimator,all(unlist(cfg[names(impact_dim)])==impact_dim),
    cfg$cores==4L,cfg$warmup==cfg$iter/2,cfg$thin*400L==cfg$warmup,
    x$status$job_id==row$job,x$status$task_id==i,
    x$status$fit_seed==impact_chain_seed("pilot",1L,i),x$status$data_seed==data[[cfg$truth]]$data_seed,
    identical(x$status$passed,row$passed),identical(row$passed,impact_quality(x$targets,cfg$estimator)))
  d <- data[[cfg$truth]]
  targets <- x$targets
  for (j in seq_len(nrow(targets))) {
    t <- targets[j,]
    draws <- x$traces[[t$role]][,t$kind,]
    stopifnot(identical(dim(draws),c(400L,4L)), all(is.finite(draws)))
    spec <- impact_targets[match(t$role,impact_targets$role),]
    branches <- d$slopes[spec$series,spec$shock,,spec$horizon+1L]
    truth <- switch(t$kind, positive=branches[1],negative=-branches[2],contrast=branches[1]-branches[2])
    probs <- if(t$kind=="contrast") c(.05,.95) else c(.025,.975)
    constant <- all(draws==draws[1])
    stopifnot(near(truth,t$truth),identical(constant,t$constant),
      near(c(mean(draws),quantile(draws,probs)),c(t$estimate,t$low,t$high)))
    if(!constant) {
      metrics <- c(posterior::rhat(draws),posterior::ess_bulk(draws),posterior::ess_tail(draws))
      stopifnot(near(metrics,c(t$rhat,t$bulk,t$tail)))
    }
  }
  all_targets[[i]] <- cbind(row[rep(1L,nrow(targets)),c("cell","truth","input","estimator","iter","passed")], targets)
  names(all_targets[[i]])[2L] <- "truth_design"
  pick <- function(role,kind) targets[targets$role==role & targets$kind==kind,]
  a <- pick("target_impact","positive"); b <- pick("target_lag","contrast"); c <- pick("cross_impact","positive")
  summary[[i]] <- data.frame(row[c("cell","truth","input","estimator","iter","passed")],
    positive_impact=a$estimate,positive_impact_truth=a$truth,
    lag3_contrast=b$estimate,lag3_truth=b$truth,lag3_rhat=b$rhat,lag3_bulk=b$bulk,lag3_tail=b$tail,
    cross_impact=c$estimate,cross_truth=c$truth,fit_seconds=x$status$elapsed)
}
z <- do.call(rbind,summary)
write.csv(do.call(rbind,all_targets),file.path(out,"targets.csv"),row.names=FALSE)
write.csv(z,file.path(out,"summary.csv"),row.names=FALSE)
m <- z$iter/1e6
label <- ifelse(z$input=="oracle","observed","two proxies")
rows <- sprintf("| %s | %s | %s | %.1f | %.3f | %.3f | %.3f | %.3f | %.3f | %s |",
  z$truth,label,z$estimator,m,z$positive_impact,z$lag3_contrast,z$cross_impact,z$cross_truth,
  z$lag3_rhat,ifelse(z$passed,"yes","no"))
writeLines(c("# Selected chain lengths on one matched CRC pilot dataset","",
  "The 12 fits use the same held-out innovations and measurement errors. Each has 245 series, 271 quarters, four chains and 400 saved draws per chain. The first chain length meeting the prespecified mixing criteria is selected. When no tier qualified, the longest completed tier enters the table. These are the pilot draws used to set production lengths.","",
  sprintf("The true positive target impact is zero. The true lag-three signed-slope contrast is %.3f. The background cross-impact is the activity anchor’s response to a positive second background innovation.",z$lag3_truth[1]),"",
  "| Generating impacts | Target | Estimator | Million sweeps per chain | Target impact | Lag-three contrast | Cross-impact | True cross-impact | Lag-three R-hat | All checks passed |",
  "|---|---|---|---:|---:|---:|---:|---:|---:|---|",rows,"",
  sprintf("%d/12 selected fits passed the target-specific mixing checks. The four remaining cells are retained. Each point estimate and interval was independently reconstructed from the four chains and checked with the simulator truth and target-specific R-hat and ESS.",sum(z$passed)),"",
  "The complete table includes the two unit effects, the signed-slope difference, interval limits, and bulk and tail ESS for each target. The checkpoints contain the retained target traces and source fingerprints. [All targets](targets.csv) · [Pilot selection and checkpoint checksums](selected.csv) · [Rebuild and verification code](../selected_pilot.R)"),file.path(out,"RESULTS.md"))
ix <- z$input=="two_weak_estimated"
writeLines(c("\\begin{frame}{Longer chains on the full-size pilot panel}",
  "\\small Two weak readings measure one shock. True target impact is zero, and the true quarter-three slope contrast is 0.743.\\par\\medskip",
  "\\centering\\begin{tabular}{llrrrr}\\toprule",
  "Truth & Fit & Sweeps (M) & Target impact & Lag-3 contrast & Cross-impact \\\\ \\midrule",
  sprintf("%s & %s & %.1f & %.2f & %.2f & %.2f \\\\",z$truth[ix],z$estimator[ix],m[ix],z$positive_impact[ix],z$lag3_contrast[ix],z$cross_impact[ix]),
  "\\bottomrule\\end{tabular}\\par\\medskip\\raggedright",
  sprintf("%d of six proxy fits and %d of six observed-target fits passed all mixing checks. True cross-impact is zero under recursive truth and 0.48 under dense truth. All estimates use one matched dataset.",sum(z$passed[ix]),sum(z$passed[!ix])),
  "\\end{frame}"),file.path(out,"slides.tex"))
