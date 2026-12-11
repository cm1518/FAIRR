# All datasets, estimands and seeds are shared with the shorter calibration.
source("validation/factor_fair/impact_recovery/run.R")
recovery_settings$iter <- 120000L
recovery_settings$warmup <- 40000L
recovery_settings$thin <- 40L

args <- commandArgs(TRUE)
if (!length(args)) args <- "validation/factor_fair/impact_recovery/long"
dir.create(args[1L], recursive=TRUE, showWarnings=FALSE)
path <- file.path(args[1L], "schedule_id.csv")
script <- "validation/factor_fair/impact_recovery/long.R"
record <- data.frame(component=script, md5=unname(tools::md5sum(script)))
if (file.exists(path)) stopifnot(identical(read.csv(path),record)) else
  write.csv(record,path,row.names=FALSE)
recovery_main(args)
