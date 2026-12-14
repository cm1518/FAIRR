# Construct an isolated, factor-only install from the unchanged production
# sources. The scalar models use Stan and are outside this study.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
out <- args[1]
dir.create(file.path(out,"src"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out,"R"), showWarnings = FALSE)
d <- read.dcf("DESCRIPTION")
d[1,"Imports"] <- "methods, parallel, posterior, Rcpp, utils"
d[1,"LinkingTo"] <- "Rcpp, RcppEigen"
write.dcf(d, file.path(out,"DESCRIPTION"))
for (f in c("R/factorfair.R", "R/fair-fit.R", "R/fair-impact.R", "R/fair-proxy.R", "R/fair-proxy-moment.R",
            "R/RcppExports.R", "src/factorfair.cpp", "src/factorimpact.h",
            "src/factorshocks.h", "src/factorparameters.h","src/factorblocks.h","src/factorellipse.h","src/factortempering.h")) {
  target <- file.path(out, f)
  stopifnot(file.copy(f,target,overwrite=TRUE), unname(tools::md5sum(f)) == unname(tools::md5sum(target)))
}
# Drop only native declarations and registrations for the two unbuilt Stan DSOs.
exports <- readLines("src/RcppExports.cpp")
stan <- grepl("_rcpp_module_boot_stan_fit",exports,fixed=TRUE)
stopifnot(sum(stan)==4L)
writeLines(exports[!stan], file.path(out,"src","RcppExports.cpp"))
writeLines(c("useDynLib(FAIRR, .registration = TRUE)", "import(Rcpp)", "import(methods)",
             "importFrom(utils, head, tail)", "export(factorfair, fair_impact, fair_proxy, fair_proxy_moment)"),
           file.path(out,"NAMESPACE"))
