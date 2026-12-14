source("us_mixing/run.R")
args <- commandArgs(TRUE)
out <- args[2]
ladders <- list()
selection <- list()
timings <- edges <- list()
for(i in 1:8) {
  steps <- readRDS(file.path(args[1],as.character(i),"steps.rds"))
  t <- do.call(rbind,lapply(steps,"[[","timings"))
  e <- do.call(rbind,lapply(steps,"[[","edges"))
  stopifnot(nrow(t)==5L,nrow(e)==5L*95L,all(t$target==targets[1+(i-1)%%4]),
            all(t$method==if(i<=4) "tempered" else "full"),all(t$workers==8),
            all(t$seconds>0),all(is.finite(e$prob)))
  # Select by observed mobility, then the worst expected acceptance rate.
  # Use only the three longest, calibrated pilots. No production draw is used.
  score <- t$trips/(t$sweeps/2)
  pick <- order(t$blocked[3:5],-score[3:5],-t$min_prob[3:5])[1]+2L
  key <- paste(t$target[1],t$method[1],sep="_")
  ladders[[key]] <- steps[[pick]]$powers
  selection[[i]] <- t[pick,]
  timings[[i]] <- t
  edges[[i]] <- e
}
timings <- do.call(rbind,timings)
selection <- do.call(rbind,selection)
# Use the slowest calibrated pilot. Reserve 20% plus two hours for staging,
# reduce all methods together in 200,000-sweep increments when necessary.
calibrated <- subset(timings,stage>=3)
cost <- max(calibrated$seconds/calibrated$sweeps)
iter <- as.integer(min(2400000,floor((72*.8-2)*3600/cost/200000)*200000))
stopifnot(iter>=200000L)
schedule <- c(iter=iter,warmup=iter%/%2L,thin=1000L,block=100L)
selection$iter <- iter
selection$estimated_hours <- selection$seconds/selection$sweeps*iter/3600
print(selection,row.names=FALSE)
print(schedule)
write.csv(selection,file.path(out,"selection.csv"),row.names=FALSE)
write.csv(timings,file.path(out,"timings.csv"),row.names=FALSE)
write.csv(do.call(rbind,edges),file.path(out,"edges.csv"),row.names=FALSE)
publish_file(list(schedule=schedule,ladders=ladders),file.path(out,"plan.rds"))
