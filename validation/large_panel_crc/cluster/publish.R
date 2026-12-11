# Publish already downloaded CRC tables, preserving any differing local results.
# Rscript publish.R DOWNLOADED_TABLES BUDGET.csv SUBMITTED_UTC DESTINATION_DIR
source("validation/large_panel_crc/verify.R")
source("validation/large_panel_crc/report.R")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==4L)
large_verify(args[1])
dir.create(args[4],recursive=TRUE,showWarnings=FALSE)
out <- normalizePath(args[4])
staged <- tempfile(".crc-results-",tmpdir=out)
report <- tempfile(".crc-report-",tmpdir=out)
dir.create(staged)
publish <- function() {
  on.exit({unlink(staged,recursive=TRUE);unlink(report)},add=TRUE)
  names <- list.files(args[1],pattern="[.]csv([.]gz)?$")
  stopifnot(length(names)>0L,all(file.copy(file.path(args[1],names),staged)))
  large_report(staged,args[2],report,submitted=args[3],link="results")
  manifest <- function(path) {
    fs <- list.files(path)
    stats::setNames(unname(tools::md5sum(file.path(path,fs))),fs)
  }
  target <- file.path(out,"results")
  document <- file.path(out,"RESULTS.md")
  same <- function(a,b) identical(unname(tools::md5sum(a)),unname(tools::md5sum(b)))
  if(file.exists(document) && !same(document,report)) stop("Existing RESULTS.md differs from the verified report.")
  if(dir.exists(target) && !identical(manifest(staged),manifest(target))) {
    stop("Existing results directory differs from the verified tables.")
  }
  if(!dir.exists(target) && !file.rename(staged,target)) stop("Could not publish verified tables.")
  if(!file.exists(document) && !file.rename(report,document)) stop("Could not publish verified report.")
  cat("Published verified result tables and report in",out,"\n")
}
publish()
