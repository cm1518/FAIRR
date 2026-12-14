# Cross-check reported diagnostics without the production summary functions.
# For full verification, give the directory with compact CRC blocks as a second
# argument, e.g. cache/us-1946481/runs/1946481. Otherwise use only release files.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:2)
folder <- args[1L]
read <- function(name) read.csv(file.path(folder,paste0(name,".csv")))
close_to <- function(x,y,tol=1e-9) {
  stopifnot(length(x)==length(y), all(is.finite(x)), all(is.finite(y)),
            all(abs(x-y) < tol*(1+abs(y))))
}
check_metrics <- function(x) {
  stopifnot(all(x$pass == with(x,is.finite(rhat) & is.finite(bulk) &
       is.finite(tail) & rhat < 1.01 & pmin(bulk,tail)>=400)),
       all(x$draws_per_chain*1000 == x$through-x$after))
  ch <- as.matrix(x[,paste0("chain",1:4)])
  close_to(apply(ch,1L,function(v) max(v)-min(v)),x$spread)
  close_to(apply(ch,1L,sd),x$between_sd)
}
source("us_crc/rank.R")
fields <- c("GDPC1","UNRATE")
targets <- c("monetary","fiscal","technology","oil")
geometry <- read("geometry")
g <- read("geometry_chains")
stopifnot(identical(geometry$target,c(targets,"all")),nrow(g)==16L,
          all(g$states==1200L),all(g$coordinates==8L*g$states),
          all(g$ub_max<1e-9),all(g$ub_median<=g$ub95),all(g$ub95<=g$ub_max),
          all(g$sd05>0 & g$sd05<=g$median_sd & g$median_sd<=g$sd95))
for(i in seq_len(nrow(geometry))) {
  a <- geometry[i,]
  b <- if(a$target=="all") g else g[g$target==a$target,]
  stopifnot(sum(b$states)==a$states,sum(b$coordinates)==a$coordinates,
            sum(b$less_than_one_per_million)==a$states)
  close_to(a$ub_mean/1e-15,mean(b$ub_mean)/1e-15)
  close_to(a$ub_max/1e-15,max(b$ub_max)/1e-15)
}
old <- read("original")
check_metrics(old)
for (j in targets) {
  a <- read.csv(paste0("results/posterior_",j,"_observed_2400000.csv"))
  aux <- a[a$check=="crc",]
  stopifnot(nrow(aux)==6L, !any(aux$pass))
  a <- a[a$check=="primary",]
  s <- old[old$target==j & old$through==2400000L & old$window=="prefix",]
  stopifnot(identical(s$field,fields),identical(a$series,fields))
  close_to(as.matrix(a[c("rhat","bulk","tail","first","second","third","fourth")]),
           as.matrix(s[c("rhat","bulk","tail",paste0("chain",1:4))]))
}
scores <- read("diagnostics")
fixed <- read("fixed")
check_metrics(scores)
check_metrics(fixed)
data <- scores[scores$field %in% fields,]
traces <- read("blocks")
chains <- read("chains")
orient <- read("orientation")
paths <- read("histories")
proposals <- read("proposals")
ranks <- rbind(read("original_ranks"),read("ranks"))
platforms <- read("platforms")
stopifnot(nrow(platforms)==32L, all(platforms$draws==1200L),
          all(platforms$mean_absolute_error <= platforms$max_absolute_error))
for (i in seq_len(nrow(platforms))) {
  p <- platforms[i,]
  ok <- function(x) x$target==p$target & x$field==p$field & x$window=="prefix" & x$through==2400000
  column <- paste0("chain",p$chain)
  close_to(old[ok(old),column],p$mean_local)
  close_to(data[ok(data),column],p$mean_crc)
}
stopifnot(nrow(data)==56L,nrow(fixed)==152L,nrow(traces)==3648L,nrow(chains)==80L,
          nrow(orient)==608L,nrow(paths)==120L,
          nrow(proposals)==320L, nrow(ranks)==256L,
          all(rowSums(ranks[,paste0("q",1:4)])==ranks$draws),
          all(proposals$through - 1200000 == proposals$attempted),
          all(proposals$attempted==rowSums(proposals[,c("accepted","rejected","sign_rejections",
                "orientation_rejections","singular_rejections","nonfinite")])),
          all(proposals$min_shape_sd > 0 & proposals$max_shape_sd >= proposals$min_shape_sd),
          all(chains$negative_sweeps>=0 & chains$negative_sweeps<=chains$post_sweeps),
          all(chains$post_switches>=chains$retained_switches),
          all(paths$conflict>=0 & paths$conflict<=paths$dates),
          all(abs(paths$correlation)<=1),
          all(paths$canonical_high<=1+1e-12 & paths$canonical_low>=0 &
              paths$canonical_low<=paths$canonical_high),
          all(abs(paths$activity_cor)<=paths$canonical_high+1e-12 &
              abs(paths$inflation_cor)<=paths$canonical_high+1e-12),
          all(chains$joint_acceptance>=0 & chains$joint_acceptance<=1),
          all(chains$all_impact_proposals>=chains$all_impact_accepts))
close_to(proposals$acceptance,proposals$accepted/proposals$attempted)
for(group in split(ranks,interaction(ranks$platform, ranks$target, ranks$field,
                                     ranks$window,ranks$through,drop=TRUE))) {
  stopifnot(identical(group$chain,1:4),
            all(colSums(group[,paste0("q",1:4)])==group$draws))
}
for(j in targets) {
  z <- traces[traces$target==j,]
  allrows <- rbind(data[data$target==j,],fixed[fixed$target==j,])
  stopifnot(all(table(z$chain)==228L),all(z$negative_share>=0 & z$negative_share<=1))
  for (k in 1:4) {
    zz <- z[z$chain==k,]
    o <- orient[orient$target==j & orient$chain==k,]
    d <- chains[chains$target==j & chains$chain==k,]
    stopifnot(identical(as.integer(zz$through),seq(1300000L,24000000L,100000L)),
              identical(as.integer(o$through),seq(1800000L,24000000L,600000L)),
              nrow(d)==5L,all(d$seed==912000+100*match(j,targets)+k-1))
    for (i in seq_len(nrow(d))) {
      ix <- o$through <= d$through[i]
      t <- zz$through <= d$through[i]
      close_to(sum(o$switches[ix]),d$post_switches[i])
      close_to(sum(o$negative[ix]),d$negative_sweeps[i])
      close_to(sum(zz$negative_share[t])*100,d$retained_negative[i])
      close_to(mean(o$gdp[ix]),d$gdp[i])
      close_to(mean(o$unemployment[ix]),d$unemployment[i])
      q <- proposals[proposals$target==j & proposals$chain==k & proposals$through==d$through[i],]
      stopifnot(nrow(q)==4L, sum(q$orientation_rejections)==d$joint_orientation_rejections[i],
                sum(q$sign_rejections)==d$joint_sign_rejections[i])
      close_to(mean(q$acceptance),d$joint_acceptance[i])
    }
    for (i in seq_len(nrow(allrows))) {
      cut <- allrows[i,]
      use <- zz$through > cut$after & zz$through <= cut$through
      stopifnot(sum(use)*100L==cut$draws_per_chain)
      close_to(mean(zz[[cut$field]][use]),cut[[paste0("chain",k)]])
    }
  }
  if (length(args)==2L) {
    task <- (match(j,targets)-1L)*4L+1:4
    source_blocks <- lapply(task,function(k) lapply(seq_len(38L),function(b)
      readRDS(file.path(args[2],as.character(k),sprintf("block-%02d.rds",b)))))
    full <- lapply(source_blocks,function(blocks) do.call(rbind,lapply(blocks,function(x) {
      # Derive the main gaps from individual branch responses a second time.
      a <- x$trace
      cbind(GDPC1=a[,"gdp_plus"]+a[,"gdp_minus"],UNRATE=a[,"u_plus"]+a[,"u_minus"])
    })))
    # Recompute pairwise comparisons from equally weighted 600-draw batches.
    for(end in unique(paths$through)) {
      rows <- paths[paths$target==j & paths$through==end,]
      nb <- (end-1200000L)/600000L
      avg <- function(x,key) Reduce("+",lapply(head(x,nb),"[[",key))/nb
      mean_u <- sapply(source_blocks,avg,key="mean_u")[-(1:8),]
      factors <- lapply(source_blocks,avg,key="mean_factor")
      positive <- round(sapply(source_blocks,avg,key="prob_positive")[-(1:8),]*600*nb)
      stopifnot(nrow(rows)==6L)
      for(pair in seq_len(nrow(rows))) {
        a <- rows[pair,]
        u <- positive[,a$left]
        v <- positive[,a$right]
        stopifnot(sum((u>570*nb & v<30*nb) | (u<30*nb & v>570*nb))==a$conflict)
        close_to(mean(abs(u-v))/(600*nb),a$mean_abs_prob_gap)
        close_to(cor(mean_u[,a$left],mean_u[,a$right]),a$correlation)
        f <- factors[[a$left]]
        g <- factors[[a$right]]
        close_to(diag(cor(f,g)),c(a$activity_cor,a$inflation_cor))
        close_to(cancor(f,g)$cor,c(a$canonical_high,a$canonical_low))
      }
    }
    for (i in seq_len(nrow(allrows))) {
      cut <- allrows[i,]
      idx <- seq.int((cut$after-1200000)/1000+1L, (cut$through-1200000)/1000)
      draws <- sapply(full, function(z) z[idx,cut$field])
      close_to(rank_split(draws),cut$rhat)
      close_to(posterior::ess_bulk(draws),cut$bulk)
      close_to(posterior::ess_tail(draws),cut$tail)
    }
  }
}
cat("Verified original estimates, all windows, chain means, support and orientation counts.\n")
if (length(args)==2L) cat("Independent rank-normalized split R-hat agrees for all 208 GDP and unemployment comparisons. ESS values verified against the underlying saved draws.\n")
