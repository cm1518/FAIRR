# Stage matching CRAN sources before the compute-node build. Reuse existing
# cached files and record the exact versions and checksums actually used.
library(utils)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
repo <- normalizePath(args[1], mustWork = FALSE)
src <- file.path(repo, "src", "contrib")
dir.create(src, recursive = TRUE, showWarnings = FALSE)
lockfile <- file.path(repo, "sources.csv")
if (file.exists(lockfile)) {
  lock <- read.csv(lockfile)
  stopifnot(identical(unname(tools::md5sum(file.path(src, lock$file))), lock$md5))
  quit(status = 0)
}
repository <- "https://cloud.r-project.org"
record <- "validation/large_panel_crc/cluster/records/dependencies.csv"
if (file.exists(record)) {
  lock <- read.csv(record, stringsAsFactors = FALSE)
  for (i in seq_len(nrow(lock))) {
    dst <- file.path(src,lock$file[i])
    if (file.exists(dst) && unname(tools::md5sum(dst)) == lock$md5[i]) next
    urls <- paste(repository,"src","contrib",c(lock$file[i],
      file.path("Archive",lock$package[i],lock$file[i])),sep="/")
    fetched <- FALSE
    for (url in urls) {
      rc <- tryCatch(suppressWarnings(download.file(url,dst,mode="wb",quiet=TRUE)), error=function(e) 1L)
      if (rc==0L && unname(tools::md5sum(dst)) == lock$md5[i]) {
        fetched <- TRUE
        break
      }
    }
    if (!fetched) stop("Could not verify recorded CRAN source: ",lock$file[i])
  }
  tools::write_PACKAGES(src,type="source")
  write.csv(lock,lockfile,row.names=FALSE)
  quit(status=0)
}
db <- available.packages(repos = repository, type = "source")
direct <- c("Rcpp", "RcppEigen", "posterior")
dependencies <- tools::package_dependencies(direct, db, recursive = TRUE)
needed <- setdiff(unique(c(direct, unlist(dependencies))), rownames(installed.packages(priority = c("base","recommended"))))
downloaded <- download.packages(needed, destdir = src, available = db, repos = repository,
                                type = "source", quiet = TRUE)
stopifnot(setequal(needed, downloaded[, 1]))
lock <- data.frame(package = downloaded[, 1], version = db[downloaded[, 1], "Version"],
                   file = basename(downloaded[, 2]), md5 = unname(tools::md5sum(downloaded[, 2])))
stopifnot(all(tolower(db[lock$package, "MD5sum"]) == lock$md5))
tools::write_PACKAGES(src, type = "source")
write.csv(lock, lockfile, row.names = FALSE)
