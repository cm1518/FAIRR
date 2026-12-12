# Repeat the same independent importance benchmark and both chain schedules.
# The source estimates the reference once from 200,000 nuisance draws.
args <- commandArgs(TRUE)
dest <- if (length(args)>1L) args[2] else "validation/factor_fair/joint_sampler/results"
source("validation/factor_fair/audit/fixed_panel.R")
dir.create(dest, recursive=TRUE, showWarnings=FALSE)
tab <- do.call(rbind,lapply(c("current","shocks","parameters","both"), function(method) {
  message(format(Sys.time())," running ",method)
  shocks <- if (method %in% c("shocks","both")) "joint" else "current"
  parameters <- if (method %in% c("parameters","both")) "joint" else "current"
  data.frame(method, rbind(compare(100000L,83825L,shocks,parameters),
                           compare(400000L,118373L,shocks,parameters)))
}))
print(with(tab, tapply(abs(z), list(method,iterations),max)))
write.csv(tab, file.path(dest,"fixed_panel.csv"),row.names=FALSE)
stopifnot(all(is.finite(tab$z)),all(abs(tab$z)<4),all(tab$rhat<1.01))
