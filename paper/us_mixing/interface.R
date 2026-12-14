# Exercise parity of exchange edges with odd warmup, missing readings,
# one to three factors and all supported impact specifications.
library(FAIRR)
tiny_fit <- function(expr) withCallingHandlers(expr,warning=function(w) {
  if(grepl("The ESS has been capped",conditionMessage(w),fixed=TRUE))
    invokeRestart("muffleWarning")
  stop(w)
})
set.seed(736)
n <- 24L
Y <- matrix(rnorm(n*4),n)
z <- rnorm(n)
m <- cbind(z+rnorm(n),-z+rnorm(n))
m[3,] <- m[6,2] <- NA_real_
measured <- fair_proxy(m,direction=c(1,-1),reliability=c(.45,NA),reliability_prior=c(1,3),center=0,scale=1)
modes <- expand.grid(r=1:3,proxy=c(FALSE,TRUE),asym=c(FALSE,TRUE),shape=c("square","additional"),
                     mode=c("recursive","dense","legacy"),stringsAsFactors=FALSE)
modes <- subset(modes,mode!="legacy"|shape=="additional")
for(k in 1:nrow(modes)) with(modes[k,],{
  beta <- if (k%%2) c(1,.8,.25,.1,0) else c(1,.98,.3,.02)
  res <- tiny_fit(factorfair(Y,if(proxy)measured else z,r,anchors=rev(1:r),
        H=2L,asym=asym,iter=56L,warmup=19L,thin=3L,chains=2L,cores=1L,
        seed=1200+k,keep_draws=TRUE,impact=mode,shock_structure=shape,shock_update="joint",
        impact_update=if(mode=="dense") "elliptical" else "current",column_update=TRUE,
        parameter_update="coupled",transport_update=TRUE,inverse_temperatures=beta))
  stopifnot(identical(res$data$inverse_temperatures,beta),
            length(res$diagnostics$tempering)==2L,all(is.finite(res$irf$unit_response$mean)))
  for(j in 1:2) {
    pt <- res$diagnostics$tempering[[j]]
    stopifnot(identical(as.numeric(pt$attempted),rep_len(c(18,19),length(beta)-1L)),
              all(pt$accepted<=pt$attempted),all(pt$expected_accepts<=pt$attempted))
    if(mode=="dense") stopifnot(res$diagnostics$ellipse[[j]]["completed"]>0)
  }
})
# All impacts fixed, dense orientation check remains active.
prior <- fair_impact("dense",fixed=c("factor1:target:positive"=1,"factor1:target:negative"=.5))
res <- tiny_fit(factorfair(Y,z,1,1L,H=3L,asym=TRUE,iter=34L,warmup=0L,chains=1L,
    seed=13L,keep_draws=TRUE,impact=prior,shock_structure="square",
    impact_update="elliptical",parameter_update="coupled",inverse_temperatures=c(1,.7,.01,0)))
stopifnot(res$diagnostics$ellipse[[1]]["attempted"]==0,all(res$draws[[1]]$target_impact[1,1,]==1))
cat(nrow(modes)+1L,"public interface configurations passed\n")
