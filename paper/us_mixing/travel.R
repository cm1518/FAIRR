# Finite-horizon diagnostic for the alternating swap schedule. If each
# exchange were an independent Bernoulli draw at the observed frequency
# for its edge, how many full round trips would we expect? No model draws
# enter this calculation. This is a reference for communication only.
independent_trips <- function(rates,sweeps) {
  stopifnot(length(rates)>0,all(is.finite(rates)),all(rates>=0 & rates<=1),
            length(sweeps)==1L,is.finite(sweeps),sweeps>=0,sweeps%%1==0)
  if(any(rates==0)) return(0)
  k <- length(rates)+1L
  # State: constant, expected trips, probabilities by slot of having
  # never visited cold (u), probabilities of returning from hot (v).
  u <- 2L+seq_len(k)
  v <- k+u
  step <- function(odd) {
    p <- diag(k)
    j <- which(seq_len(k-1L)%%2L==odd)
    p[cbind(j,j)] <- p[cbind(j+1L,j+1L)] <- 1-rates[j]
    p[cbind(j,j+1L)] <- p[cbind(j+1L,j)] <- rates[j]
    mat <- matrix(0,2*k+2,2*k+2)
    mat[1,1] <- mat[2,2] <- 1
    mat[u,u] <- mat[v,v] <- p
    # A returning label completes its trip immediately at the cold end.
    mat[2,v] <- p[1,]
    mat[c(u[1],v[1]),] <- 0
    # Every label at the hot end with a prior cold visit is now returning.
    mat[v[k],] <- 0
    mat[v[k],1] <- 1
    mat[v[k],u] <- -p[k,]
    mat
  }
  odd <- step(1L)
  transition <- step(0L)%*%odd
  state <- c(1,0,0,rep(1,k-1L),rep(0,k))
  n <- sweeps%/%2L
  while(n>0) {
    if(n%%2L) state <- transition%*%state
    n <- n%/%2L
    if(n) transition <- transition%*%transition
  }
  if(sweeps%%2L) state <- odd%*%state
  as.numeric(state[2])
}

# Direct enumeration for two edges. This also checks endpoint handling
# and the convention that the first post-warmup sweep uses edge one.
check_trips <- function() {
  p <- c(.7,.4)
  n <- 8L
  prob <- rep(p,n/2L)
  trials <- as.matrix(expand.grid(rep(list(c(FALSE,TRUE)),n)))
  exact <- sum(apply(trials,1L,function(swap) {
    label <- 1:3
    phase <- c(1,0,0)
    count <- 0
    for(i in seq_len(n)) {
      pair <- 1:2 + (i-1L)%%2L
      if(swap[i]) label[pair] <- rev(label[pair])
      count <- count+(phase[label[1]]==2)
      phase[label[1]] <- 1
      if(phase[label[3]]==1) phase[label[3]] <- 2
    }
    prod(ifelse(swap,prob,1-prob))*count
  }))
  stopifnot(abs(independent_trips(p,n)-exact)<1e-12,
            independent_trips(c(1,1,1),6L)==0,independent_trips(c(1,1,1),7L)==1,
            independent_trips(c(.5,1,0,.8),1200000L)==0)
}

travel_table <- function(chains,exchanges) {
  check_trips()
  labs <- chains[!is.na(chains$trips),]
  do.call(rbind,lapply(seq_len(nrow(labs)),function(i) {
    a <- labs[i,]
    e <- exchanges[exchanges$method==a$method & exchanges$target==a$target &
                   exchanges$chain==a$chain,]
    stopifnot(identical(e$edge,1:95),all(e$attempted==600000L))
    rates <- e$accepted/e$attempted
    ref <- independent_trips(rates,1200000L)
    low <- which.min(rates)
    data.frame(method=a$method,target=a$target,chain=a$chain,swaps=sum(e$accepted),
      blocked=sum(rates==0),weakest_rate=rates[low],cold=e$cold[low],hot=e$hot[low],
      median_rate=median(rates),trips=a$trips,independent_trips=ref)
  }))
}
