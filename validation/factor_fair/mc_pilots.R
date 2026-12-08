# Rscript --vanilla validation/factor_fair/mc_pilots.R OUTFILE LABEL PILOT_DIR [LABEL PILOT_DIR ...]
# Each row describes one held-out pilot dataset; these seeds never enter reporting results.
args <- commandArgs(TRUE)
stopifnot(length(args)>=3L, length(args)%%2L==1L)
out <- args[1]
pilot <- function(kernel,dir) {
  config <- read.csv(file.path(dir,"configuration.csv"))
  version <- read.csv(file.path(dir,"source_id.csv"))
  cpp <- version$md5[version$file=="src/factorfair.cpp"]
  native <- version$md5[version$file=="installed FAIRR native library"]
  runs <- lapply(list.files(file.path(dir,"checkpoints"),pattern="[.]rds$",full.names=TRUE),readRDS)
  do.call(rbind,lapply(runs,function(p) {
    table <- cbind(data.frame(kernel,iter=config$iter,warmup=config$warmup,thin=config$thin,chains=config$chains,
                             sampler_source_md5=cpp,native_md5=native),
                    p$status[c("design","replication","data_seed","fit_seed","elapsed","returned")])
    for (group in c("all","irf","impact","kernel")) {
      d <- if (p$status$returned) p$diagnostics[p$diagnostics$group==group,] else NULL
      table[[paste0(group,"_max_rhat")]] <- if(!is.null(d)&&nrow(d)) d$max_rhat else NA_real_
      table[[paste0(group,"_min_bulk")]] <- if(!is.null(d)&&nrow(d)) d$min_bulk else NA_real_
    }
    # The first exploratory run predated recording diagnostics at precisely the selected horizons.
    q <- p$target_mixing
    table$exact_target_max_rhat <- if (is.null(q)) NA_real_ else max(q$rhat)
    table$exact_target_min_bulk <- if (is.null(q)) NA_real_ else min(q$ess_bulk)
    obs <- if (!is.null(q)) subset(q,role=="primary_observed" & kind=="contrast")
    table$observed_contrast_rhat <- if(is.null(obs)||!nrow(obs)) NA_real_ else obs$rhat
    table$observed_contrast_bulk <- if(is.null(obs)||!nrow(obs)) NA_real_ else obs$ess_bulk
    table
  }))
}
samples <- lapply(seq.int(2L,length(args),by=2L),function(i) pilot(args[i],args[i+1L]))
dir.create(dirname(out),recursive=TRUE,showWarnings=FALSE)
write.csv(do.call(rbind,samples),out,row.names=FALSE)
