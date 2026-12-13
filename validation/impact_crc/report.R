# Run after verify.R. The TeX file contains a complete frame for the methods deck.
impact_report <- function(out) {
  s <- read.csv(file.path(out,"status.csv")); b <- read.csv(file.path(out,"budget.csv"))
  cfg <- read.csv(file.path(out,"selected.csv")); res <- read.csv(file.path(out,"resources.csv"))
  jobs <- read.delim(file.path(out,"jobs.tsv"))
  total <- sum(res$returned)
  content <- c("# Recovery at FRED-QD dimensions","",
    sprintf("The experiment returned %d of %d scheduled four-chain fits with 245 series, 271 quarters, two factors and eight lags. Each cell was assigned %d matched datasets.",total,nrow(s),b$replications),"",
    sprintf("CRC pilot %s began the 72-hour budget at %s. Production %s used %d slots of four cores at maximum concurrency. The budget assumed %d concurrent fits and reserved 12 hours for queueing and collection. The deadline was %s.",
      jobs$pilot,jobs$first_submission_utc,jobs$production,b$requested_concurrency,b$budgeted_concurrency,b$deadline_utc),"",
    sprintf("%d of 12 held-out calibration cells met every prespecified mixing threshold. Across the returned production fits, %d passed. All returned fits enter recovery estimates. There were %d reported task failures and %d further tasks without checkpoints.",
      sum(cfg$passed),sum(res$passed),sum(res$failed),sum(res$missing)),"")
  tex <- c("\\begin{frame}{Recovery with 245 series and 271 quarters}",
    sprintf("The two-proxy design uses two independent readings of the same target shock. Each has reliability $0.25$.\\par"))
  if(total) {
    rec <- read.csv(file.path(out,"recovery.csv"))
    cells <- res[order(res$cell),]
    get <- function(role,kind,field) {
      z <- rec[rec$role==role & rec$kind==kind,,drop=FALSE]
      z[[field]][match(cells$cell,z$cell)]
    }
    cells$impact <- get("target_impact","positive","rmse")
    cells$lag <- get("target_lag","contrast","rmse")
    cells$coverage <- get("target_lag","contrast","coverage")
    cells$cross <- get("cross_impact","positive","rmse")
    fmt <- function(x) ifelse(is.finite(x),sprintf("%.3f",x),"--")
    fmt_pct <- function(x) ifelse(is.finite(x),sprintf("%.0f",100*x),"--")
    content <- c(content,
      "The activity anchor has zero target impact on both branches. At three quarters the two signed slopes differ. The background cross-impact from shock 2 to the activity anchor is zero under recursive truth and 0.48 on the positive branch under dense truth.","",
      "| Truth | Target input | Estimator | Returned | Mixing passed | Target impact RMSE | Target lag-3 contrast RMSE | Lag-3 contrast coverage | Background cross-impact RMSE |",
      "|---|---|---|---:|---:|---:|---:|---:|---:|",
      sprintf("| %s | %s | %s | %d | %d | %s | %s | %s%% | %s |",
        cells$truth,ifelse(cells$input=="oracle","observed","two proxies"),cells$estimator,
        cells$returned,cells$passed,fmt(cells$impact),fmt(cells$lag),fmt_pct(cells$coverage),fmt(cells$cross)),"",
      "Impact RMSE uses the response to a +1 innovation. The lag-3 contrast is the positive signed slope minus the negative signed slope. The nominal credible level for this contrast is 90%. All recovery intervals and detection frequencies use data-level Monte Carlo variability.","",
      "The full recovery tables report bias, RMSE, coverage and Monte Carlo uncertainty for 21 selected response ordinates per cell. The paired comparisons report the first estimator’s squared error minus the second’s using their common datasets. Shock-path tables include target and background sign Brier scores and classification accuracy.","")
    rows <- cells[cells$input=="two_weak_estimated",]
    tex <- c(tex,"\\medskip\\centering\\small",
      "\\begin{tabular}{llrrrrr}\\hline",
      "Truth & Fit & $n$ & Target $h=0$ & Gap $h=3$ & Cov. & Cross $h=0$ \\\\",
      "\\hline",
      sprintf("%s & %s & %d & %s & %s & %s\\%% & %s \\\\",
        rows$truth,rows$estimator,rows$returned,fmt(rows$impact),fmt(rows$lag),fmt_pct(rows$coverage),fmt(rows$cross)),
      "\\hline\\end{tabular}\\par\\medskip\\raggedright\\footnotesize",
      "Columns report RMSE for the positive target impact, its lag-three sign contrast, and the positive background cross-impact. Cov. is coverage of the 90\\% interval for the contrast.\\par",
      sprintf("All returned proxy fits enter the table. %d of %d passed the mixing checks.",sum(rows$passed),sum(rows$returned)))
  } else {
    content <- c(content,"No production checkpoints returned. The resource and task-status tables document the scheduled fits.","")
    tex <- c(tex,"\\medskip No production checkpoints returned.")
  }
  content <- c(content,"The archived status, pilot timings, per-cell runtime and memory, and per-dataset scores support independent verification. Sampled process-tree PSS apportions shared memory across the four forked chains. Maximum process RSS is recorded separately.","",
    "Recheck the published files from the repository root with `Rscript --vanilla validation/impact_crc/verify.R validation/impact_crc/results`.")
  if(identical(b$parameter_update,"joint")) {
    content[1] <- "# Recovery with joint parameter proposals and single-shock updates"
    content[5] <- sprintf("CRC job %s repeated the chain schedules from the original pilot %s. The 72-hour window ran from %s to %s. The array requested up to %d simultaneous four-core fits and the budget assumed %d.",
      jobs$production,jobs$pilot,b$first_submission_utc,b$deadline_utc,b$requested_concurrency,b$budgeted_concurrency)
    content[7] <- sprintf("Of the returned fits, %d passed all prespecified mixing checks. All returned fits enter recovery estimates. There were %d reported failures and %d further tasks without checkpoints. [Comparison with the original sampler](SAMPLER.md)",
      sum(res$passed),sum(res$failed),sum(res$missing))
    content[length(content)] <- "Run `Rscript --vanilla validation/impact_crc/verify.R validation/joint_crc/results` and `Rscript --vanilla validation/joint_crc/compare.R` to check the tables and repeat the comparison."
    tex[1] <- "\\begin{frame}{Recovery with joint parameter proposals}"
  }
  writeLines(content,file.path(out,"RESULTS.md"))
  writeLines(c(tex,"\\end{frame}"),file.path(out,"slides.tex"))
}
if(sys.nframe()==0L) {args <- commandArgs(TRUE);stopifnot(length(args)==1L);impact_report(args[1])}
