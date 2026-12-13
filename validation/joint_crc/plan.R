# Match the original 276 production fits, including every difficult dataset.
# Run after the new factor-only build. This creates a plan, never submits jobs.
source("validation/impact_crc/run.R")
joint_plan <- function(start, out="plans", old="validation/impact_crc/results") {
  baseline <- read.csv(file.path(old,"status.csv"))
  jobs <- read.delim(file.path(old,"jobs.tsv"))
  chosen <- read.csv(file.path(old,"selected.csv"))
  plan <- read.delim(file.path(old,"production.tsv"))
  stopifnot(jobs$production==1934368L,jobs$pilot==1926803L,all(chosen$job==jobs$pilot),
            identical(chosen$cell,1:12),identical(plan$task,1:276),
            identical(plan$cell,rep(1:12,23L)),identical(plan$replication,rep(1:23,each=12L)),
            identical(plan,baseline[names(plan)]),all(baseline$state=="returned"),
            all(plan$iter==chosen$iter[plan$cell]),all(plan$iter%%800==0),
            all(baseline$data_seed==51200400L+plan$replication),
            all(baseline$fit_seed==impact_chain_seed("report",plan$replication,plan$cell)))
  for (field in c("truth","input","estimator"))
    stopifnot(identical(baseline[[field]], impact_cells[[field]][plan$cell]))
  # Add 30% to the previous calibration's 1.5x runtime allowance. Include
  # another 150 seconds per task in the scheduling bound for process overhead.
  chosen$allowance <- ceiling(1.95*chosen$elapsed+60)
  plan$allowance <- chosen$allowance[plan$cell]
  width <- 8L
  times <- plan$allowance+150
  hours <- (sum(times)/width+(1-1/width)*max(times))/3600
  stopifnot(max(times)<3*3600,hours+12<=72,all(plan$allowance>baseline$fit_seconds))
  begin <- as.POSIXct(start,format="%Y-%m-%dT%H:%M:%SZ",tz="UTC")
  end <- format(begin+72*3600,"%Y-%m-%dT%H:%M:%SZ",tz="UTC")
  b <- data.frame(pilot_job=jobs$pilot,baseline_job=jobs$production,first_submission_utc=start,
                  deadline_utc=end,requested_concurrency=16L,budgeted_concurrency=width,
                  safety_factor=1.95,startup_seconds=60,task_overhead_seconds=150,
                  queue_collection_hours=12,replications=23L,tasks=nrow(plan),
                  compute_hours=hours,worst_rate_mcse=sqrt(.25/23),
                  parameter_update="joint",shock_update="current")
  stopifnot(!is.na(end),dir.create(out))
  write.csv(b,file.path(out,"budget.csv"),row.names=FALSE)
  write.csv(chosen,file.path(out,"selected.csv"),row.names=FALSE)
  write.table(plan,file.path(out,"production.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
  stopifnot(file.copy(file.path(old,"pilots.csv"),out))
  saveRDS(impact_source(),file.path(out,"source.rds"))
  writeLines(c(start,end),file.path(out,"window"))
  print(b)
}
if (sys.nframe()==0L) joint_plan(readLines("budget-start.txt",n=1L))
