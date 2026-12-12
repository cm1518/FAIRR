# Rscript --vanilla validation/factor_fair/joint_sampler/benchmark_score.R <scratch> [results]
source("validation/factor_fair/joint_sampler/benchmark.R")

# All quantities in the target table are reconstructed from the retained chains.
bench_targets <- function(meta, fit, d) {
  traces <- function(fun) do.call(cbind,lapply(fit$draws,fun))
  scalar <- function(term, truth, x, level=.95, expected=NULL) {
    stopifnot(all(is.finite(x)), ncol(x)==4L, nrow(x)==(meta$iter-meta$warmup)%/%meta$thin)
    summaries <- c(mean(x),as.numeric(quantile(x,c(1-level,1+level)/2)))
    if (!is.null(expected)) stopifnot(max(abs(summaries-expected))<1e-9)
    rh <- posterior::rhat(x)
    bulk <- posterior::ess_bulk(x)
    tail <- posterior::ess_tail(x)
    pass <- all(is.finite(c(rh,bulk,tail))) && rh<1.01 && min(bulk,tail)>=400
    data.frame(term, truth, estimate=summaries[1L], error=summaries[1L]-truth,
      level, low=summaries[2L], high=summaries[3L],
      cover=summaries[2L]<=truth & truth<=summaries[3L], rhat=rh,
      bulk, tail, pass, mcse=posterior::mcse_mean(x),
      bulk_per_second=bulk/meta$elapsed, tail_per_second=tail/meta$elapsed)
  }
  response <- function(label,i,j,h) {
    truth <- if (meta$size=="delayed") d$kernel[h+1L,] else d$kernel[i,j,,h+1L]
    slope <- function(s) traces(function(z) {
      if (h==0L) z$full_impact[i,j,s,] else
        z$a[i,j,s,]*exp(-.5*((h-z$b[i,j,s,])/z$c[i,j,s,])^2)
    })
    expected <- function(s) vapply(fit$irf$unit_response,function(z) z[i,j,s,h+1L],0)
    plus <- slope(1L)
    if (meta$model=="symmetric") {
      stopifnot(truth[1L]==truth[2L],all(abs(fit$irf$asymmetry$mean)<1e-12))
      return(scalar(paste0(label,"_shared"),truth[1L],plus,expected=expected(1L)))
    }
    minus <- slope(2L)
    delta <- vapply(fit$irf$asymmetry,function(z) z[i,j,h+1L],0)
    rbind(scalar(paste0(label,"_positive"),truth[1L],plus,expected=expected(1L)),
          scalar(paste0(label,"_negative"),-truth[2L],-minus,expected=expected(2L)),
          scalar(paste0(label,"_contrast"),truth[1L]-truth[2L],plus-minus,.90,delta))
  }
  mid <- ceiling(meta$T/2)
  out <- rbind(response("impact",1L,1L,0L),response("lag3",1L,1L,3L),
               scalar("background_mid",d$background[mid,1L],traces(function(z) z$u_mid)))
  if (meta$model=="symmetric") out <- rbind(out,response("cross",2L,2L,0L))
  if (meta$model=="dense") out <- rbind(out,response("cross",1L,3L,0L))
  if (meta$input=="proxy") {
    out <- rbind(out,scalar("target_mid",d$target[mid],traces(function(z) z$target_mid)))
    for (j in 1:2) {
      shares <- subset(fit$proxy$measurement, parameter=="reliability")
      out <- rbind(out,scalar(paste0("reliability",j),.25,
                              traces(function(z) z$proxy_rho[j,]),
                              expected=unlist(shares[j,c("mean","low","high")])))
    }
  }
  out
}

bench_paths <- function(meta, fit, d) {
  rows <- fit$data$likelihood_rows
  row <- function(shock, truth, mu, lo, hi, prob) {
    data.frame(shock, dates=length(rows), rmse=sqrt(mean((mu[rows]-truth[rows])^2)),
       correlation=cor(mu[rows],truth[rows]), coverage=mean(lo[rows]<=truth[rows] & truth[rows]<=hi[rows]),
       sign_accuracy=mean((prob[rows]>=.5)==(truth[rows]>=0)))
  }
  u <- fit$innovations
  out <- do.call(rbind,lapply(seq_len(meta$r),function(j) {
    row(paste0("latent",j),d$background[,j],u$mean[,j],u$low[,j],u$high[,j],u$prob_positive[,j])
  }))
  if (meta$input=="proxy") {
    z <- fit$proxy$shock
    out <- rbind(out,row("target",d$target,z$mean,z$low,z$high,z$prob_positive))
  }
  out
}

bench_proposals <- function(meta, fit) {
  dg <- fit$diagnostics
  rows <- list()
  add <- function(block, attempted, accepted, failures=0) {
    stopifnot(is.finite(attempted), is.finite(accepted), accepted<=attempted)
    rows[[length(rows)+1L]] <<- data.frame(block,attempted,accepted,
      rate=if (attempted>0) accepted/attempted else NA_real_, failures)
  }
  moves <- Reduce("+",dg$interweaving)
  for (m in rownames(moves)) add(paste0("interweave_",m),moves[m,1],moves[m,2],moves[m,4])
  n <- meta$iter-meta$warmup
  old <- unlist(dg$acceptance)
  add("shape",length(old)*n,round(sum(old)*n))
  if (meta$arm %in% c("shocks","both")) {
    stopifnot(length(dg$shock_blocks)==4L)
    count <- function(key) sum(vapply(dg$shock_blocks,function(x) x[[key]],0))
    add("shock",count("attempted"),count("accepted"),count("numerical_failures"))
    if (meta$model=="symmetric") stopifnot(count("accepted")==4L*n) else {
      add("shock_sign_change",count("sign_proposed"),count("sign_accepted"))
      add("shock_sign_coordinates",count("flips_proposed"),count("flips_accepted"))
    }
  }
  if (meta$arm %in% c("parameters","both")) {
    stopifnot(length(dg$parameter_blocks)==4L)
    count <- function(key) sum(vapply(dg$parameter_blocks,function(x) sum(x[[key]]),0))
    stopifnot(count("attempted")==4L*n*meta$r*(meta$r+1L))
    add("parameter",count("attempted"),count("accepted"),count("nonfinite"))
    outcomes <- c("accepted","rejected","sign_rejections","orientation_rejections",
                  "singular_rejections","nonfinite")
    stopifnot(sum(vapply(outcomes,count,0))==count("attempted"))
  }
  do.call(rbind,rows)
}

bench_score <- function(path) {
  x <- readRDS(path)
  m <- x$meta
  m$sweep_ms <- 1000*m$chain_seconds/m$iter
  if (!m$ok) return(list(fits=m))
  d <- bench_inputs(m$case)
  stopifnot(m$data_seed==d$data_seed)
  with_case <- function(z) cbind(m[rep(1L,nrow(z)),c("case","size","model","input","replication","arm")],z)
  list(fits=m, targets=with_case(bench_targets(m,x$fit,d)),
       paths=with_case(bench_paths(m,x$fit,d)), proposals=with_case(bench_proposals(m,x$fit)))
}

# Only compute an efficiency ratio when the same functional clears both mixing gates.
# Keep all failed gates in the output with their original R-hat and ESS values.
bench_pairs <- function(fits, targets) {
  focus <- targets[targets$term %in% c("lag3_shared","lag3_contrast"),
                   c("case","arm","term","truth","estimate","mcse","rhat","bulk","tail",
                     "pass","bulk_per_second","tail_per_second")]
  stopifnot(nrow(focus)==sum(fits$ok))
  joint <- merge(fits[c("case","size","model","input","replication","arm","ok","elapsed","sweep_ms")],
                 focus,by=c("case","arm"),all.x=TRUE)
  ref <- joint[joint$arm=="current",]
  ref <- ref[match(joint$case,ref$case),]
  stopifnot(all(ref$case==joint$case))
  joint$qualified_pair <- joint$ok & ref$ok & joint$pass & ref$pass
  joint$runtime_ratio <- ifelse(joint$ok & ref$ok,joint$elapsed/ref$elapsed,NA_real_)
  joint$bulk_ratio <- ifelse(joint$qualified_pair,joint$bulk_per_second/ref$bulk_per_second,NA_real_)
  joint$tail_ratio <- ifelse(joint$qualified_pair,joint$tail_per_second/ref$tail_per_second,NA_real_)
  joint[order(joint$case,match(joint$arm,bench_arms)),]
}

bench_summary <- function(pairs) {
  group <- with(pairs,interaction(size,model,input,arm,drop=TRUE))
  do.call(rbind,lapply(split(pairs,group),function(g) {
    use <- g[g$ok,]
    data.frame(g[1L,c("size","model","input","arm")], attempted=nrow(g),
       returned=nrow(use), pass=sum(use$pass), seconds=median(use$elapsed),
       ms_per_sweep=median(use$sweep_ms), median_rhat=median(use$rhat),
       median_bulk=median(use$bulk), median_tail=median(use$tail), truth=unique(use$truth)[1],
       mean_estimate=mean(use$estimate), rmse=sqrt(mean((use$estimate-use$truth)^2)),
       qualified_pairs=sum(g$qualified_pair), median_bulk_ratio=median(g$bulk_ratio,na.rm=TRUE),
       median_tail_ratio=median(g$tail_ratio,na.rm=TRUE))
  }))
}

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  out <- if (length(args)>1L) args[2L] else "validation/factor_fair/joint_sampler/results"
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  paths <- list.files(args[1L],pattern="^bench-[0-9]+-[a-z]+\\.rds$",full.names=TRUE)
  scored <- lapply(paths,bench_score)
  tab <- function(key) do.call(rbind,lapply(scored,"[[",key))
  m <- tab("fits")
  stopifnot(nrow(m)==4L*nrow(bench_cases), all(table(m$case,m$arm)==1L),length(unique(m$binary))==1L)
  for (k in unique(m$case)) stopifnot(nrow(unique(subset(m,case==k,
      select=c(data_seed,seed,iter,warmup,thin,chains,cores))))==1L)
  for (key in c("fits","targets","paths","proposals"))
    write.csv(tab(key),file.path(out,paste0("benchmark_",key,".csv")),row.names=FALSE)
  pairs <- bench_pairs(m,tab("targets"))
  write.csv(pairs,file.path(out,"benchmark_pairs.csv"),row.names=FALSE)
  write.csv(bench_summary(pairs),file.path(out,"benchmark_summary.csv"),row.names=FALSE)
  print(table(m$arm,m$ok))
}
