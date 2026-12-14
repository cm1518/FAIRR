# From the repository root. Recompute the independent reference distribution.
source("validation/factor_fair/square/fixed.R")
source("paper/us_mixing/arms.R")
args <- commandArgs(TRUE)
workers <- if(length(args)) as.integer(args[1]) else 2L
out <- if(length(args)>1L) args[2] else "paper/us_mixing/results"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
ref <- integrate_panel(workers)
tab <- do.call(rbind,lapply(methods_us[-1],function(method) {
  message(format(Sys.time())," ",method)
  a <- options_us(method)
  compare_panel(ref,workers,method,impact_update=if(a$elliptical) "elliptical" else "current",
    parameter_update=if(a$coupled) "coupled" else "joint",
    shock_update=if(a$joint_shock) "joint" else "current",
    inverse_temperatures=if(a$tempered) c(1,.60,.33,.16,.06,.02,.005,0) else 1,
    transport_update=a$transport_update)
}))
write.csv(tab,file.path(out,"fixed.csv"),row.names=FALSE)
print(with(tab,tapply(abs(z),method,max)))
stopifnot(all(is.finite(tab$z)),all(abs(tab$z)<4),all(tab$rhat<1.01))
