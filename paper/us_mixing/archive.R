# Run from paper/ after collect.sh verifies the CRC manifests. Preserve the
# fixed production ladders at round-trip precision without storing the draws.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 0:2)
root <- if(length(args)) args[1] else "cache/us-mixing"
dest <- if(length(args)>1) args[2] else "us_mixing"
plans <- file.path(root,"plans")
jobs <- read.delim(file.path(root,"jobs.tsv"),colClasses="character")
build <- jobs$job[jobs$type=="build"]
stopifnot(identical(readLines(file.path(plans,"READY")),jobs$job[jobs$type=="plan"]),
          identical(readLines(file.path(root,"runtime","TESTED")),build))
plan <- readRDS(file.path(plans,"plan.rds"))
read_plan <- function(name) read.csv(file.path(plans,paste0(name,".csv")))
x <- read_plan("timings")
s <- read_plan("selection")
e <- read_plan("edges")
stopifnot(nrow(x)==40L,nrow(s)==8L,nrow(e)==95L*nrow(x),length(plan$ladders)==8L,
          all(x$workers==8L),all(x$seconds>0),all(s$iter==plan$schedule[["iter"]]),
          identical(unname(plan$schedule),c(2400000L,1200000L,1000L,100L)))
grids <- do.call(rbind,lapply(seq_len(nrow(s)),function(i) {
  group <- function(z) z$target==s$target[i] & z$method==s$method[i]
  w <- x[group(x),]
  y <- s[i,]
  candidates <- w[w$stage>=3,]
  pick <- with(candidates,order(blocked,-trips/sweeps,-min_prob))[1]
  stopifnot(identical(w$stage,1:5),identical(w$sweeps,c(4000L,6000L,8000L,12000L,20000L)),
            candidates$seed[pick]==y$seed,y$stage==candidates$stage[pick])
  for(j in 1:5) {
    pair <- e[group(e) & e$stage==j,]
    stopifnot(identical(pair$edge,1:95),all(pair$attempts==w$sweeps[j]/4),
              all(pair$accepts>=0 & pair$accepts<=pair$attempts),
              sum(pair$accepts==0)==w$blocked[j],min(pair$accepts)==w$min_swaps[j],
              abs(min(pair$prob)-w$min_prob[j])<1e-12,
              abs(median(pair$prob)-w$median_prob[j])<1e-12)
  }
  g <- e[group(e) & e$stage==y$stage,]
  power <- plan$ladders[[paste(y$target,y$method,sep="_")]]
  stopifnot(length(power)==96L,power[1]==1,power[96]==0,all(diff(power)<0),
            max(abs(g$cold-head(power,-1)))<1e-14,max(abs(g$hot-tail(power,-1)))<1e-14)
  g$cold <- sprintf("%.17g",head(power,-1))
  g$hot <- sprintf("%.17g",tail(power,-1))
  # Some R builds round decimal input differently by one last-place bit.
  # Keep readable decimals and an exact representation for replay.
  g$cold_hex <- sprintf("%a",head(power,-1))
  g$hot_hex <- sprintf("%a",tail(power,-1))
  stopifnot(identical(as.numeric(g$cold_hex),head(power,-1)),
            identical(as.numeric(g$hot_hex),tail(power,-1)))
  g
}))
save_table <- function(z,name) {
  # The pilot CPU counter does not consistently include all child processes.
  z$cpu <- NULL
  write.csv(z,file.path(dest,"results",paste0(name,".csv")),row.names=FALSE)
}
save_table(grids,"temperatures")
save_table(x,"pilots")
save_table(s,"selection")
for(path in c("runtime/build.sha256","runtime/environment.txt","plans/plan.sha256",
              paste0("logs/fair_mix_check.o",build))) {
  name <- if(startsWith(path,"logs/")) "check.txt" else basename(path)
  writeLines(trimws(readLines(file.path(root,path)),which="right"),file.path(dest,"records",name))
}
cat("Verified 40 independent pilot runs and all eight fixed temperature ladders.\n")
