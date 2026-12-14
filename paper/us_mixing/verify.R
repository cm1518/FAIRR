# From paper/. The optional 'raw' argument also rechecks all cold traces.
args <- commandArgs(TRUE)
stopifnot(length(args)%in%1:2)
folder <- args[1]
raw <- length(args)==2L
if (raw) stopifnot(args[2]=="raw")
source("us_mixing/arms.R")
source("us_mixing/travel.R")
source("us_mixing/retry.R")
source("us_crc/rank.R")
read <- function(key) read.csv(file.path(folder,paste0(key,".csv")))
near <- function(x,y) stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)),
                               all(abs(x-y)<1e-8*(1+abs(y))))
v <- read("geweke")
s <- read("fixed")
x <- read("replicas")
for (check in list(v,x)) {
  near(check$p,2*pt(-abs(check$delta/check$mcse),check$paths-1))
  near(check$holm_p,ave(check$p,check$control,FUN=function(p) p.adjust(p,"holm")))
}
stopifnot(sum(!x$control)==88L,sum(x$control)==55L,
          all(x$holm_p[!x$control]>=.05),any(x$holm_p[x$control]<.05),
          all(x$trips>=x$travelers & x$travelers>0 & x$travelers<=x$paths),
          all(x$swaps<=32*x$paths),all(x$swaps>=8*x$trips))
stopifnot(nrow(v)==3564L,sum(!v$control)==2634L,nrow(s)==91L,all(abs(s$z)<4),all(s$rhat<1.01),
          all(v$holm_p[!v$control]>=.05),all(v$max_factor_error<1e-9),
          all(with(subset(v,control),tapply(holm_p<.05,interaction(arm,proxy,drop=TRUE),any))))
near(s$z,(s$chain-s$direct)/sqrt(s$chain_se^2+s$direct_se^2))
pilots <- read("pilots")
grid <- read("temperatures")
selection <- read("selection")
if(raw) original_grid <- readRDS("cache/us-mixing/plans/plan.rds")$ladders
stopifnot(nrow(pilots)==40L,nrow(grid)==760L,nrow(selection)==8L,
          all(selection$iter==2400000L),all(grid$accepts>0 & grid$accepts<=grid$attempts))
near(selection$estimated_hours,selection$seconds/selection$sweeps*selection$iter/3600)
for(i in seq_len(nrow(selection))) {
  a <- selection[i,]
  keep <- function(z) z$target==a$target & z$method==a$method
  u <- pilots[keep(pilots) & pilots$stage>=3L,]
  v <- grid[keep(grid),]
  idx <- with(u,order(blocked,-trips/sweeps,-min_prob))[1]
  stopifnot(identical(u$stage,3:5),a$seed==u$seed[idx],a$stage==u$stage[idx],
            all(v$stage==a$stage),identical(v$edge,1:95),
            v$cold[1]==1,v$hot[95]==0,all(v$cold>v$hot),all(v$hot[-95]==v$cold[-1]))
  near(min(v$prob),a$min_prob)
  near(median(v$prob),a$median_prob)
  exact <- c(v$cold_hex,tail(v$hot_hex,1L))
  stopifnot(identical(exact[-1L],v$hot_hex),
            all(abs(v$cold_hex-v$cold)<=.Machine$double.eps*v$cold),
            all(abs(v$hot_hex-v$hot)<=.Machine$double.eps*v$hot))
  if(raw) stopifnot(identical(exact,original_grid[[paste(a$target,a$method,sep="_")]]))
}
cat("Verified local correctness experiments, pilot selection and fixed temperatures.\n")
summary <- read("comparison")
overall <- read("by_method")
chains <- read("chains")
d <- read("diagnostics")
h <- read("histories")
p <- read("proposals")
e <- read("exchanges")
r <- read("ranks")
b <- read("batches")
thirds <- read("stability")
gaps <- read("stable_gaps")
agreement <- read("agreement")
hist_agreement <- read("history_agreement")
stopifnot(nrow(agreement)==56L,nrow(hist_agreement)==4L,
          all(agreement$max_cdf_difference>=0 & agreement$max_cdf_difference<=1),
          all(hist_agreement$mean_abs_prob_gap>=0 &
              hist_agreement$mean_abs_prob_gap<=hist_agreement$max_abs_prob_gap),
          all(hist_agreement$max_abs_prob_gap<=1),all(abs(hist_agreement$correlation)<=1))
near(4800*agreement$max_cdf_difference,round(4800*agreement$max_cdf_difference))
stopifnot(nrow(thirds)==48L,all(thirds$draws_per_chain==400L),
          all(thirds$pass==(thirds$rhat<1.01 & thirds$bulk>=400 & thirds$tail>=400)),
          nrow(gaps)==2L*sum(summary$all_pass & summary$method%in%c("tempered","full")),
          all(gaps$lower<=gaps$median & gaps$median<=gaps$upper),all(gaps$sd>0 & gaps$mcse>0))
jobs <- read.delim("us_mixing/records/jobs.tsv",colClasses="character")
retry <- read("retry")
stopifnot(nrow(retry)==10L,all(retry$job==1947132),all(retry$replacement==1948612),
          all(retry$task==13L),all(retry$seed==912400L),sum(retry$draws)==900L,
          all(retry$through==12:21*1e5),all(retry$draws==c(0L,rep(100L,9))),
          all(retry$identical_diagnostics),all(retry$identical_trace[-1]),
          all(retry$max_gap_difference[-1]==0),
          sum(chains$job==1948612 & chains$task==13L & chains$seed==912400L)==1L,
          !any(chains$job==1947132 & chains$task==13L))
if(raw) {
  ref <- compare_retries("cache/us-mixing",jobs)
  for(key in names(ref)) stopifnot(identical(as.character(ref[[key]]),as.character(retry[[key]])))
}
travel <- read("travel")
reference <- travel_table(chains,e)
stopifnot(nrow(travel)==32L,identical(travel[1:3],reference[1:3]))
for(field in names(travel)[-(1:3)]) near(travel[[field]],reference[[field]])
stopifnot(nrow(summary)==32L,nrow(chains)==128L,nrow(d)==448L,nrow(h)==192L,
          nrow(p)==512L,nrow(e)==3040L,nrow(r)==256L,nrow(b)==1536L,
          all(d$pass==(d$rhat<1.01 & d$bulk>=400 & d$tail>=400)),
          all(d$draws_per_chain==1200L),all(chains$seconds>=chains$warm_seconds),
          all(p$attempted==1200000L),all(p$nonfinite==0),
          all(p$attempted==rowSums(p[,c("accepted","rejected","sign_rejections",
                "orientation_rejections","singular_rejections","nonfinite")])),
          all(chains$switches>=chains$retained_switches),all(chains$negative_fraction>=0),
          all(chains$negative_fraction<=1),all(e$attempted==600000L),
          all(e$accepted>=0 & e$accepted<=e$attempted),all(e$expected>=0 & e$expected<=1),
          all(h$canonical_high<=1+1e-12 & h$canonical_low>=0 & h$canonical_low<=h$canonical_high),
          all(abs(h$activity_cor)<=h$canonical_high+1e-12 & abs(h$inflation_cor)<=h$canonical_high+1e-12),
          all(h$conflict>=0 & h$conflict<=h$dates),all(rowSums(r[,paste0("q",1:4)])==1200))
near(p$accepted/p$attempted,p$acceptance)
near(d$bulk/d$wall_hours,d$bulk_per_wall_hour)
near(d$bulk/d$allocated_cpu_hours,d$bulk_per_cpu_hour)
near(d$tail/d$wall_hours,d$tail_per_wall_hour)
near(d$tail/d$allocated_cpu_hours,d$tail_per_cpu_hour)
near(d$spread,apply(d[paste0("chain",1:4)],1,function(x) diff(range(x))))
stopifnot(identical(overall$method,methods_us))
for (i in seq_along(methods_us)) {
  row <- overall[i,]
  take <- function(x) x[x$method==row$method,]
  a <- take(summary)
  gap <- take(d)
  gap <- gap[gap$field%in%c("GDPC1","UNRATE"),]
  stopifnot(nrow(a)==4,nrow(gap)==8,row$primary_pass==sum(a$primary_pass),
            row$structural_pass==sum(a$structural_pass),row$floor_scales==sum(a$floor_scales),
            row$no_switches==sum(take(chains)$switches==0),
            row$median_conflict==median(take(h)$conflict),row$max_conflict==max(a$max_conflict))
  near(c(row$min_rhat,row$max_rhat),range(a$gdp_rhat,a$unrate_rhat))
  near(c(row$min_bulk,row$max_bulk),range(gap$bulk))
  near(c(row$min_tail,row$max_tail),range(gap$tail))
  near(row$min_acceptance,min(a$min_acceptance))
  near(row$max_hours,max(a$wall_hours))
  near(row$allocated_cpu_hours,sum(a$allocated_cpu_hours))
  if(i>6L) near(row$total_trips,sum(take(chains)$trips)) else stopifnot(is.na(row$total_trips))
}
ref_samples <- list()
for (name in methods_us) for (target in c("monetary","fiscal","technology","oil")) {
  rows <- function(x) x[x$target==target & x$method==name,]
  tab <- rows(summary)
  draws <- rows(d)
  chain <- rows(chains)
  flags <- options_us(name)
  stopifnot(nrow(tab)==1,nrow(draws)==14,identical(chain$chain,1:4),
            sum(draws$pass[draws$group=="primary"])==tab$primary_pass,
            sum(draws$pass[draws$group=="structural"])==tab$structural_pass,
            sum(rows(p)$tuning<=1e-4)==tab$floor_scales,
            tab$all_pass==all(draws$pass),tab$max_conflict==max(rows(h)$conflict),
            tab$median_conflict==median(rows(h)$conflict),
            all(chain$workers==if(flags$tempered) 8L else 1L),
            all(chain$windows>0)==flags$joint_shock,all(chain$transport>0)==flags$transport_update,
            all(chain$refreshes>0)==flags$coupled,all(is.finite(chain$angles))==flags$elliptical)
  near(tab$wall_hours,max(chain$seconds)/3600)
  near(tab$allocated_cpu_hours,sum(chain$seconds*chain$workers)/3600)
  main <- draws[draws$group=="primary",]
  near(c(tab$gdp_rhat,tab$unrate_rhat),main$rhat)
  near(c(tab$min_bulk,tab$min_tail,tab$max_spread),
       c(min(main$bulk),min(main$tail),max(main$spread)))
  near(tab$min_acceptance,min(rows(p)$acceptance))
  near(tab$median_sign_prob_gap,median(rows(h)$mean_abs_prob_gap))
  near(draws$wall_hours,rep(tab$wall_hours,14))
  near(draws$allocated_cpu_hours,rep(tab$allocated_cpu_hours,14))
  if(name=="baseline") {
    original <- read.csv("us_crc/results/diagnostics.csv")
    original <- original[original$target==target & original$through==2400000L &
                         original$window=="prefix",]
    stopifnot(identical(original$field,draws$field))
    for(key in c("rhat","bulk","tail",paste0("chain",1:4))) near(original[[key]],draws[[key]])
  }
  if (flags$elliptical) {
    near(chain$impact_completed,chain$impact_attempts)
    near(chain$angles,chain$impact_attempts+chain$sign_rejections+
              chain$orientation_rejections+chain$singular_rejections)
  }
  if(flags$tempered) {
    near(c(tab$min_trips,tab$max_trips),range(chain$trips))
    stopifnot(nrow(rows(gaps))==2L*tab$all_pass,nrow(rows(thirds))==6L)
    for(i in 1:4) {
      z <- rows(e)
      z <- z[z$chain==i,]
      stopifnot(nrow(z)==95L,z$cold[1]==1,z$hot[95]==0,all(z$cold>z$hot),
                chain$trips[i]<=min(z$accepted))
      near(z$cold[-1],z$hot[-95])
      near(z$cold,rows(grid)$cold)
      near(z$hot,rows(grid)$hot)
      near(min(z$accepted/z$attempted),chain$weakest[i])
      near(median(z$accepted/z$attempted),chain$median_swap[i])
    }
  }
  for (field in c("GDPC1","UNRATE")) {
    ranks <- rows(r)
    near(colSums(ranks[ranks$field==field,paste0("q",1:4)]),rep(1200,4))
    trace <- rows(b)
    means <- tapply(trace[[field]],trace$chain,mean)
    near(means,as.numeric(draws[draws$field==field,paste0("chain",1:4)]))
    if(flags$tempered) {
      z <- rows(thirds)
      z <- z[z$field==field,]
      near(z$through,c(1600000L,2000000L,2400000L))
      near(z$after,z$through-400000L)
      near(colMeans(z[paste0("chain",1:4)]),means)
      if(tab$all_pass) {
        g <- rows(gaps)
        near(g$mean[g$field==field],mean(means))
      }
    }
  }
  if(raw) {
    baseline <- name=="baseline"
    paths <- file.path(if(baseline) "cache/us-1946481" else "cache/us-mixing",
                       "runs",chain$job,chain$task)
    blocks <- lapply(paths,function(path) lapply(seq_len(if(baseline) 2L else 12L),
                     function(i) readRDS(file.path(path,sprintf("block-%02d.rds",i)))))
    tr <- lapply(blocks,function(xs) {
      z <- do.call(rbind,lapply(xs,"[[","trace"))
      z[,"GDPC1"] <- z[,"gdp_plus"]+z[,"gdp_minus"]
      z[,"UNRATE"] <- z[,"u_plus"]+z[,"u_minus"]
      z
    })
    for(k in seq_len(nrow(draws))) {
      a <- sapply(tr,function(z) z[,draws$field[k]])
      near(rank_split(a),draws$rhat[k])
      near(posterior::ess_bulk(a),draws$bulk[k])
      near(posterior::ess_tail(a),draws$tail[k])
      if(flags$tempered && draws$group[k]=="primary") {
        check <- rows(thirds)
        z <- check[check$field==draws$field[k],]
        for (i in 1:3) {
          part <- a[(i-1L)*400L+1:400,]
          near(c(rank_split(part),posterior::ess_bulk(part),posterior::ess_tail(part)),
               c(z$rhat[i],z$bulk[i],z$tail[i]))
        }
        if(tab$all_pass) {
          g <- rows(gaps)
          g <- g[g$field==draws$field[k],]
          near(c(mean(a),sd(c(a)),quantile(c(a),c(.025,.5,.975)),posterior::mcse_mean(a)),
               c(g$mean,g$sd,g$lower,g$median,g$upper,g$mcse))
        }
      }
    }
    prob <- sapply(blocks,function(xs) rowMeans(do.call(cbind,lapply(xs,"[[","prob_positive"))))
    prob <- prob[-(1:8),]
    factors <- lapply(blocks,function(xs) Reduce("+",lapply(xs,"[[","mean_factor"))/length(xs))
    history <- sapply(blocks,function(xs) Reduce("+",lapply(xs,"[[","mean_u"))/length(xs))
    history <- history[-(1:8),]
    if(flags$tempered) {
      ref_samples[[paste(target,name)]] <- list(y=do.call(rbind,tr),
        p=rowSums(round(prob*1200))/4800,u=rowMeans(history))
    }
    pairs <- rows(h)
    for(q in seq_len(nrow(pairs))) {
      left <- pairs$left[q]
      right <- pairs$right[q]
      a <- prob[,left]
      b2 <- prob[,right]
      # Compare integer counts to avoid rounding at the 5% boundaries.
      a <- round(1200*a)
      b2 <- round(1200*b2)
      near(sum((a>1140 & b2<60) | (b2>1140 & a<60)),pairs$conflict[q])
      near(mean(abs(a-b2))/1200,pairs$mean_abs_prob_gap[q])
      near(cor(history[,left],history[,right]),pairs$correlation[q])
      near(diag(cor(factors[[left]],factors[[right]])),c(pairs$activity_cor[q],pairs$inflation_cor[q]))
      near(cancor(factors[[left]],factors[[right]])$cor,c(pairs$canonical_high[q],pairs$canonical_low[q]))
    }
  }
}
for(target in c("monetary","fiscal","technology","oil")) {
  left <- d[d$target==target & d$method=="tempered",]
  right <- d[d$target==target & d$method=="full",]
  a <- agreement[agreement$target==target,]
  b2 <- hist_agreement[hist_agreement$target==target,]
  pass_all <- all(left$pass,right$pass)
  stopifnot(nrow(b2)==1L,b2$dates==unique(h$dates[h$target==target]),
            identical(left$field,right$field),identical(left$field,a$field),
            all(a$both_pass==pass_all),b2$both_pass==pass_all)
  # Variances reconstructed independently from within- and between-chain sums.
  total_var <- function(z) (4*1199*z$rms_within_sd^2+3*1200*z$between_sd^2)/4799
  avg <- function(z) rowMeans(z[paste0("chain",1:4)])
  near(a$abs_difference,abs(avg(left)-avg(right)))
  near(a$rms_sd,sqrt((total_var(left)+total_var(right))/2))
  near(a$scaled_difference,a$abs_difference/a$rms_sd)
  if(raw) {
    x <- ref_samples[[paste(target,"tempered")]]
    y <- ref_samples[[paste(target,"full")]]
    gap <- abs(x$p-y$p)
    near(c(b2$mean_abs_prob_gap,b2$max_abs_prob_gap,b2$correlation),
         c(mean(gap),max(gap),cor(x$u,y$u)))
    for(i in seq_len(nrow(a))) {
      z <- c(x$y[,a$field[i]],y$y[,a$field[i]])
      # Count the net difference in cumulative frequencies at the end of
      # each group of tied values. No use of ecdf() from the reduction.
      ix <- order(z)
      counts <- cumsum(ifelse(ix<=4800,1,-1))
      near(a$max_cdf_difference[i],max(abs(counts[c(diff(z[ix])!=0,TRUE)]))/4800)
    }
  }
}
cat("Verified all 32 comparisons, 128 chains and 3,040 swap edges.\n")
cat("Checked 56 cross-method comparisons of the tempered samplers.\n")
if(raw) cat("Verified 448 split R-hats and ESS values against cold draws and checked 192 history comparisons.\n")
