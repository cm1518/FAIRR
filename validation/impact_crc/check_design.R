source("validation/impact_crc/design.R")
for(stage in c("pilot","report")) for(rep in 1:2) {
  a <- impact_data("recursive",rep,stage)
  b <- impact_data("dense",rep,stage)
  stopifnot(identical(a$m,b$m),identical(a$L,b$L),identical(a$background,b$background),
            identical(a$target,b$target),identical(dim(a$Y),c(271L,245L)),
            all(a$kernel[1,1,,1]==0),all(a$kernel[1,1,,4]>0),
            max(abs(a$Y-b$Y-tcrossprod(a$F-b$F,a$L)))<1e-12,
            identical(a$kernel[,,,-1],b$kernel[,,,-1]),
            identical(as.numeric(a$slopes[1,1,,4]),as.numeric(a$kernel[1,1,,4])))
}
ids <- expand.grid(stage=c("pilot","report"),rep=seq_len(100),cell=1:12,
                   stringsAsFactors=FALSE)
starts <- mapply(impact_chain_seed,ids$stage,ids$rep,ids$cell)
stopifnot(!anyDuplicated(as.vector(outer(starts,0:3,"+"))))
cat("Verified matched datasets, delayed response, branch orientation, independent convolution and disjoint chain seeds.\n")
