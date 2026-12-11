# Recreate the first asymmetric reporting dataset and inspect its saved public fit.
# Rscript --vanilla validation/factor_fair/example.R [results_directory] [--refit]
source("validation/factor_fair/mc_design.R")
args <- commandArgs(trailingOnly=TRUE)
dir <- if (length(args) && args[1]!="--refit") args[1] else "validation/factor_fair/results"
record <- readRDS(file.path(dir,"worked_example.rds"))
input <- factor_mc_data("asymmetric",1L)
stopifnot(identical(input,record$sample))
settings <- record$config
fit <- if ("--refit" %in% args) {
  FAIRR::factorfair(Y=input$Y,Z=input$Z,r=2,anchors=c("series01","series02"),H=12,K=1,asym=TRUE,
                    chains=settings$chains,iter=settings$iter,warmup=settings$warmup,thin=settings$thin,
                    cores=1,seed=input$fit_seed,impact="legacy")
} else record$fit
if ("--refit" %in% args) stopifnot(isTRUE(all.equal(fit$irf,record$fit$irf,tolerance=1e-12)))
response <- fit$irf$unit_response
print(data.frame(horizon=0:12,truth=input$truth$units["series03","observed","negative",],
                 mean=response$mean["series03","observed","negative",],
                 low95=response$low["series03","observed","negative",],
                 high95=response$high["series03","observed","negative",]), row.names=FALSE,digits=3)
print(fit$irf$asymmetry$mean["series01","observed","3"])
