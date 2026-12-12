# Independent follow-up of the unrestricted dense parameter-update family.
# Keep the first experiment on disk. Increase the sample eightfold and
# evaluate every moment in the flagged family on new seeds.
source("validation/factor_fair/joint_sampler/geweke.R")
offset <- 410000000L
spec <- prepare(dense_prior,1L,TRUE)
sampler <- function(...) kernel(...,joint_shock=FALSE,joint_parameter=TRUE)
tab <- measure("orientation",2L,2L,"dense",FALSE,32768L,function(i) {
  a <- one(i,2L,TRUE,TRUE,FALSE,spec,sampler,extra)
  stopifnot(a$error<1e-9)
  a$diff
})
tab$method <- "parameters"
tab$seed_offset <- offset
tab$holm_p <- p.adjust(tab$p,"holm")
print(head(tab[order(tab$p),],3L))
write.csv(tab,file.path(out,"replicate.csv"),row.names=FALSE)
