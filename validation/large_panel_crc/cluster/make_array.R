# Generate a Grid Engine array script from an immutable campaign plan.
# Run from the checkout root: Rscript make_array.R STAGE PLAN OUTPUT MAX_CONCURRENT [PILOT_DEADLINE_UTC]
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 4:5)
stage <- match.arg(args[1], c("pilot","report"))
if(length(args)==5L && stage!="pilot") stop("A production array uses its budget.csv cutoff.")
planpath <- args[2]
plan <- read.delim(planpath, stringsAsFactors = FALSE)
needed <- c("task_id","truth","method","replication","iter","warmup","thin","cores","reserve_seconds")
limit <- as.integer(args[4])
stopifnot(identical(names(plan),needed), nrow(plan)>0L, identical(plan$task_id,seq_len(nrow(plan))),
          !anyNA(plan), all(plan$truth %in% c("symmetric","asymmetric")),
          all(plan$method %in% c("oracle","two_weak_estimated")), all(plan$replication>=1),
          all(plan$cores==4), all(plan$iter>plan$warmup & plan$warmup>=1 & plan$thin>=1),
          all((plan$iter-plan$warmup) %% plan$thin==0), all(plan$reserve_seconds>=60),
          limit>=1L,limit<=16L,grepl("^[A-Za-z0-9_./-]+$",planpath))
dedup <- c("truth","method","replication",if(stage=="pilot") "iter")
stopifnot(!anyDuplicated(plan[dedup]))
deadline <- if(length(args)==5L) args[5] else "2026-12-13T16:15:00Z"
if (stage == "report") {
  budget <- read.csv(file.path(dirname(planpath), "budget.csv"))
  stopifnot(nrow(budget) == 1L, budget$fits == nrow(plan),
            limit <= budget$concurrent_fit_limit, "deadline_utc" %in% names(budget))
  deadline <- budget$deadline_utc
}
stamp <- "%Y-%m-%dT%H:%M:%SZ"
parsed <- as.POSIXct(deadline, format = stamp, tz = "UTC")
stopifnot(length(deadline) == 1L, !is.na(parsed), identical(format(parsed, stamp, tz = "UTC"), deadline))
# Leave room for slower hosts than the pilot node. The actual UTC cutoff
# applies to every task regardless of the scheduler's relative wall limit.
job_limit <- if(stage=="report") min(72L*3600L,max(4L*3600L,3L*max(plan$reserve_seconds))) else
  min(72L*3600L,max(plan$reserve_seconds)+600L)
wall <- sprintf("%02d:%02d:%02d",job_limit%/%3600L,(job_limit%%3600L)%/%60L,job_limit%%60L)
preflight <- character()
if(stage=="report") {
  inputs <- c("validation/factor_fair/mc_design.R",
              file.path("validation/large_panel_crc",c("run.R","score.R","design.R",
                "cluster/fit_task.sh","cluster/memory_sample.sh")))
  stopifnot(all(file.exists(inputs)))
  signed <- sprintf("'%s  %s'",unname(tools::md5sum(inputs)),inputs)
  preflight <- c("set -eo pipefail",paste("printf '%s\\n'",paste(signed,collapse=" "),"| md5sum --status -c -"),
                 "sha256sum --status --check runtime/source.sha256")
}
writeLines(c("#!/bin/bash",paste("#$ -N",paste0("fair_lp_",stage)),"#$ -q long",
  "#$ -pe smp 4",
  sprintf("#$ -t 1-%d",nrow(plan)),sprintf("#$ -tc %d",min(limit,nrow(plan))),
  paste("#$ -l h_rt=",wall,sep=""),"#$ -cwd","#$ -j y","#$ -o logs",preflight,
  paste("exec bash validation/large_panel_crc/cluster/fit_task.sh",stage,planpath,
        unname(tools::md5sum(planpath)),deadline)),args[3])
