# Comparing Linux and macOS is a reproducibility check, not a pooled sample.
args <- commandArgs(TRUE)
stopifnot(length(args)==1L,dir.exists(args[1]))
source("us_crc/design.R")
source("us_crc/diagnose.R")
base <- file.path("cache",paste0("us-",job),"runs",job)
result <- bind(lapply(1:4,function(j) {
  name <- paste0(targets[j],"_observed_2400000")
  local <- readRDS(file.path("cache",paste0(name,".rds")))
  bind(lapply(1:4,function(k) {
    old <- responses(local$draws[[k]],local$scales)
    obj <- read_task(base,4L*(j-1L)+k,2L)
    new <- obj$trace
    stopifnot(identical(local$scales,obj$meta$scales),
              local$data$chain_seeds[k]==obj$meta$seed,
              nrow(old)==original,nrow(new)==original)
    bind(lapply(primary,function(s) {
      diff <- old[,s]-new[,s]
      data.frame(target=targets[j],field=s,chain=k,seed=obj$meta$seed,
                 draws=original, mean_local=mean(old[,s]),mean_crc=mean(new[,s]),
                 mean_absolute_error=mean(abs(diff)),max_absolute_error=max(abs(diff)),
                 correlation=cor(old[,s],new[,s]),
                 determinant_disagreements=sum(old[,"orientation"]!=new[,"orientation"]))
    }))
  }))
}))
write.csv(result,file.path(args[1],"platforms.csv"),row.names=FALSE)
print(result,digits=4,row.names=FALSE)
