# Assemble a one-dataset first-tier report. Verify against raw retained chains.
source("validation/impact_crc/design.R")
args <- commandArgs(TRUE);stopifnot(length(args)==3L)
root <- args[1]; job <- args[2]; out <- args[3]
stopifnot(!dir.exists(out)); dir.create(out,recursive=TRUE)
rows <- list(); summary <- list(); paths <- list(); common <- NULL
for(cell in 1:12) {
  file <- file.path(root,sprintf("runs/pilot/cell-%02d/iter-120000.rds",cell))
  z <- readRDS(file); cfg <- z$config; s <- z$status
  if(is.null(common)) common <- z$source
  stopifnot(cfg$iter==120000L,cfg$cell==cell,cfg$replication==1,cfg$stage=="pilot",
    identical(z$source,common),s$job_id==job,s$task_id==cell,
    identical(s$fit_seed,impact_chain_seed("pilot",1L,cell)),s$data_seed==51300401L,
    all(unlist(cfg[names(impact_dim)])==impact_dim),cfg$cores==4L,
    cfg$truth==impact_cells$truth[cell],cfg$input==impact_cells$input[cell],
    cfg$estimator==impact_cells$estimator[cell],identical(s$passed,impact_quality(z$targets,cfg$estimator)))
  for(i in seq_len(nrow(z$targets))) {
    t <- z$targets[i,]
    d <- z$traces[[t$role]][,t$kind,]; stopifnot(identical(dim(d),c(400L,4L)))
    prob <- if(t$kind=="contrast") c(.05,.95) else c(.025,.975)
    stopifnot(max(abs(c(mean(d),quantile(d,prob))-c(t$estimate,t$low,t$high)))<1e-8)
  }
  row <- data.frame(cfg[c("cell","truth","input","estimator")]);names(row)[2] <- "truth_design"
  rows[[cell]] <- cbind(row,z$targets)
  paths[[cell]] <- cbind(row,z$paths)
  summary[[cell]] <- cbind(row,s,checkpoint=unname(tools::md5sum(file)))
}
t <- do.call(rbind,rows); st <- do.call(rbind,summary); pp <- do.call(rbind,paths)
write.csv(t,file.path(out,"targets.csv"),row.names=FALSE)
write.csv(st,file.path(out,"status.csv"),row.names=FALSE)
write.csv(pp,file.path(out,"paths.csv"),row.names=FALSE)
saveRDS(common,file.path(out,"source.rds"))
select <- function(role,kind,field) {z<-t[t$role==role & t$kind==kind,]; z[[field]][match(st$cell,z$cell)]}
impact <- select("target_impact","positive","estimate")
cross <- select("cross_impact","positive","estimate")
crosstrue <- select("cross_impact","positive","truth")
lag <- select("target_lag","contrast","estimate")
rh <- select("target_lag","contrast","rhat")
true_lag <- unique(select("target_lag","contrast","truth"));stopifnot(length(true_lag)==1L)
labels <- ifelse(st$input=="oracle","observed","two proxies")
lines <- sprintf("| %s | %s | %s | %.3f | %.3f | %.3f | %.3f | %.3f | %s | %.1f |",st$truth_design,
  labels,st$estimator,impact,lag,crosstrue,cross,rh,ifelse(st$passed,"yes","no"),st$elapsed/60)
writeLines(c("# One matched calibration dataset","",
  sprintf("All 12 cells returned four chains on 245 series and 271 quarters. Each chain ran 120,000 sweeps and saved 400 draws after warmup. The dataset seed was %s and the CRC pilot job was %s.",st$data_seed[1],job),"",
  sprintf("Activity has zero true positive target impact and a lag-three target contrast of %.3f. The contrast equals the positive slope minus the negative slope. The background cross-impact is the response of activity to a positive second background shock.",true_lag),"",
  "| Truth | Target input | Estimator | Estimated target impact | Estimated lag-3 contrast | True cross-impact | Estimated cross-impact | Lag-3 R-hat | All mixing checks passed | Fit minutes |",
  "|---|---|---|---:|---:|---:|---:|---:|---|---:|",lines,"",
  sprintf("%d of 12 fits passed all prespecified diagnostics at this tier. Later calibration tiers may improve mixing. This is one dataset. Repeated-dataset coverage, bias and RMSE are reported separately in the production study.",sum(st$passed)),"",
  "The target table contains each posterior mean, interval, truth, R-hat and bulk/tail ESS. The paths table records sign probabilities through their Brier score and classification accuracy."),file.path(out,"RESULTS.md"))
i <- which(st$input=="two_weak_estimated")
writeLines(c("\\begin{frame}{One full-size calibration dataset}",
  "Two noisy readings of one target shock; 245 series, 271 quarters and four chains of 120,000 sweeps.\\par\\medskip",
  "\\centering\\small\\begin{tabular}{llrrrr}\\hline",
  "Truth & Fit & Target $h=0$ & Gap $h=3$ & Cross $h=0$ & $\\widehat R_{h=3}$ \\\\","\\hline",
  sprintf("%s & %s & %.2f & %.2f & %.2f & %.3f \\\\",st$truth_design[i],st$estimator[i],impact[i],lag[i],cross[i],rh[i]),
  "\\hline\\end{tabular}\\par\\medskip\\raggedright\\footnotesize",
  sprintf("Entries are posterior means. True target impact is zero, the true lag-three sign contrast is %.2f, and true cross-impact is 0 or 0.48.\\par",true_lag),
  sprintf("%d of six proxy fits passed all prespecified diagnostics at this tier. A single realization cannot estimate repeated-sample coverage.",sum(st$passed[i])),
  "\\end{frame}"),file.path(out,"slides.tex"))
