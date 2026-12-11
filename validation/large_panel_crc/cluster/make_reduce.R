# Rscript make_reduce.R PLAN.tsv PRODUCTION_JOB_ID OUTPUT.sge [SUBMISSION_UTC]
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% 3:4,grepl("^[0-9]+$",args[2]),grepl("^[A-Za-z0-9_./-]+$",args[1]))
dir <- "validation/large_panel_crc"
plan <- args[1]
budget <- file.path(dirname(plan),"budget.csv")
deadline <- read.csv(budget)$deadline_utc
stamp <- "%Y-%m-%dT%H:%M:%SZ"
dt <- as.POSIXct(deadline,format=stamp,tz="UTC")
stopifnot(length(dt)==1L,is.finite(as.numeric(dt)),identical(format(dt,stamp,tz="UTC"),deadline))
submission <- if(length(args)==4L) args[4] else character()
if(length(submission)) {
  submitted <- as.POSIXct(submission,format=stamp,tz="UTC")
  stopifnot(is.finite(as.numeric(submitted)),identical(format(submitted,stamp,tz="UTC"),submission))
}
files <- c(plan,budget,file.path(dir,c("summarize.R","verify.R","report.R","design.R","run.R","score.R",
  "cluster/reduce.sh","cluster/resources.R")),"validation/factor_fair/mc_design.R")
stopifnot(all(file.exists(files)))
manifest <- sprintf("'%s  %s'",unname(tools::md5sum(files)),files)
writeLines(c("#!/bin/bash","#$ -N fair_lp_reduce","#$ -q long","#$ -l h_rt=01:00:00",
             paste("#$ -hold_jid",args[2]),"#$ -cwd","#$ -j y","#$ -o logs","set -eo pipefail",
             paste("printf '%s\\n'",paste(manifest,collapse=" "),"| md5sum -c -"),
             paste(c("exec bash validation/large_panel_crc/cluster/reduce.sh",plan,args[2],deadline,submission),
                   collapse=" ")),args[3])
