# Construct the cluster's factor-only build from the same public and native sources.
args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
out <- args[1]
for(s in c("src","R")) dir.create(file.path(out,s),recursive=TRUE,showWarnings=FALSE)
d <- read.dcf("DESCRIPTION")
d[1,"Imports"] <- "methods, parallel, posterior, Rcpp, utils"
d[1,"LinkingTo"] <- "Rcpp, RcppEigen"
write.dcf(d,file.path(out,"DESCRIPTION"))
files <- c("R/factorfair.R","R/fair-impact.R","R/fair-fit.R","R/fair-proxy.R",
           "R/fair-proxy-moment.R","R/RcppExports.R","src/factorfair.cpp","src/factorimpact.h",
           "src/factorshocks.h","src/factorparameters.h","src/factorblocks.h","src/factorellipse.h","src/factortempering.h")
for(f in files) {
  dest <- file.path(out,f)
  stopifnot(file.copy(f,dest,overwrite=TRUE),
            unname(tools::md5sum(f))==unname(tools::md5sum(dest)))
}
exports <- readLines("src/RcppExports.cpp")
stan <- grepl("_rcpp_module_boot_stan_fit",exports,fixed=TRUE)
stopifnot(sum(stan)==4L)
writeLines(exports[!stan],file.path(out,"src/RcppExports.cpp"))
writeLines(c("useDynLib(FAIRR, .registration = TRUE)","import(Rcpp)","import(methods)",
             "importFrom(utils, head, tail)","export(factorfair, fair_impact, fair_proxy, fair_proxy_moment)"),
           file.path(out,"NAMESPACE"))
