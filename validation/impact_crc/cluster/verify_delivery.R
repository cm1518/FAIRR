# Cross-check a published archive against its timed launch, frozen source and
# the remote reduction receipt. Called on the staged files before publication.
args <- commandArgs(TRUE)
stopifnot(length(args)==5L)
stage <- match.arg(args[1], c("pilot","report"))
dir <- args[2]
receipt <- read.delim(args[3], stringsAsFactors=FALSE)
stopifnot(nrow(receipt)==1L)
source_id <- readRDS(file.path(dir,"source.rds"))
frozen <- read.table(args[4], col.names=c("md5","file"), stringsAsFactors=FALSE)
source_files <- names(source_id)[!startsWith(names(source_id),"installed ")]
stopifnot(!anyDuplicated(frozen$file),all(source_files %in% frozen$file),
          identical(unname(source_id[source_files]),frozen$md5[match(source_files,frozen$file)]),
          identical(unname(source_id["installed FAIRR library"]),
                    frozen$md5[frozen$file=="runtime/lib/FAIRR/libs/FAIRR.so"]),
          file.exists(file.path(dir,"slides.tex")),file.exists(file.path(dir,"RESULTS.md")))
status <- read.csv(file.path(dir,"status.csv"),stringsAsFactors=FALSE)
if (stage=="pilot") {
  targets <- read.csv(file.path(dir,"targets.csv"),stringsAsFactors=FALSE)
  paths <- read.csv(file.path(dir,"paths.csv"),stringsAsFactors=FALSE)
  stopifnot(nrow(status)==12L,identical(status$cell,1:12),all(status$task_id==status$cell),
            all(status$job_id==receipt$pilot),length(unique(status$data_seed))==1L,
            !anyDuplicated(status$fit_seed),all(status$elapsed>0),
            nrow(targets)==252L,all(table(targets$cell)==21L),nrow(paths)==66L,
            all(targets$low<=targets$high), all(is.finite(targets$estimate)))
} else {
  complete <- read.delim(args[5], stringsAsFactors=FALSE)
  ids <- read.delim(file.path(dir,"jobs.tsv"), stringsAsFactors=FALSE)
  stopifnot(nrow(ids)==1L,nrow(complete)==1L,identical(receipt$pilot,ids$pilot),
            identical(receipt$controller,ids$controller),
            identical(receipt$deadline_utc,ids$deadline_utc),
            identical(receipt$first_submission_utc,ids$first_submission_utc),
            identical(ids$production,complete$production),identical(ids$reducer,complete$reducer),
            isTRUE(complete$verified),complete$planned==nrow(status),
            complete$returned==sum(status$state=="returned"),
            complete$status==if(complete$returned==complete$planned) "complete" else "partial")
  source("validation/impact_crc/verify.R")
  impact_verify(dir)
}
