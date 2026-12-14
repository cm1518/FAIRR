// Linux/macOS research runner. The serial case uses the package ladder
// unchanged. For large ladders separate R processes own contiguous even
// groups of slots. The only communication is one disjoint boundary swap per
// interface on even sweeps. No R API or generator is shared between threads.
#include "factorfair.cpp"
#include <sys/socket.h>
#include <sys/time.h>
#include <unistd.h>
#include <cerrno>
#include <cstring>

namespace {
struct Pipes {
  int left=-1,right=-1;
  Pipes(const Rcpp::IntegerVector& fds,int rank) {
    for (int i=0;i<fds.size();++i) {
      if (i==2*rank-1) left=fds[i];
      else if (i==2*rank) right=fds[i];
      else close(fds[i]);
    }
  }
  ~Pipes() { if(left>=0) close(left); if(right>=0) close(right); }
};

void transmit(int fd,VectorXd& message,bool send_data) {
  char* data=reinterpret_cast<char*>(message.data());
  size_t n=message.size()*sizeof(double);
  while (n) {
    const ssize_t done=send_data ? send(fd,data,n,
#ifdef MSG_NOSIGNAL
                                       MSG_NOSIGNAL
#else
                                       0
#endif
                                    ) : recv(fd,data,n,0);
    if (done<0 && errno==EINTR) continue;
    if (done<=0) Rcpp::stop("Temperature worker disconnected or timed out.");
    n-=done;
    data+=done;
  }
}

// Both endpoints send their complete states, untempered log likelihood,
// route marker and the same edge ID and sweep. The lower slot owns the
// acceptance uniform and counts, and both processes make the same decision.
struct Boundary {
  int fd,i,edge;
  bool colder;
  VectorXd packet;
  FactorLadder& ladder;
  FactorChain& here;
  FactorChain incoming;
  Boundary(int connection,FactorLadder& x,bool cold)
    : fd(connection),i(cold ? x.end-1 : x.start),edge(cold ? i : i-1),
      colder(cold),ladder(x),here(x[i]),incoming(here) {
    const int length=5+here.L.size()+here.U.size()+here.F.size()+here.a.size()*3+
      here.impact.size()+here.target_impact.size()+2*here.p+here.prior.deviation.size();
    if (length>4096) Rcpp::stop("This transfer is for the two-factor U.S. panel.");
    packet.resize(length);
  }
  void fields(FactorChain& x,bool pack) {
    int pos=5;
    auto transfer=[&](auto& data) {
      const size_t bytes=sizeof(double)*data.size();
      if (pack) std::memcpy(packet.data()+pos,data.data(),bytes);
      else std::memcpy(data.data(),packet.data()+pos,bytes);
      pos+=data.size();
    };
    transfer(x.L); transfer(x.U); transfer(x.F);
    transfer(x.a); transfer(x.b); transfer(x.c);
    transfer(x.impact); transfer(x.target_impact);
    transfer(x.alpha); transfer(x.variance); transfer(x.prior.deviation);
    if (pos!=packet.size()) Rcpp::stop("Transfer size mismatch.");
  }
  double likelihood, log_u;
  void exchange(int it) {
    likelihood=here.measurement_loglik();
    log_u=colder ? std::log(R::runif(0,1)) : 0;
    packet.head(5)<<it,edge,likelihood,log_u,ladder.phase[i];
    fields(here,true);
    // Half duplex even when one packet exceeds the system socket buffer.
    if (colder) {
      transmit(fd,packet,true);
      transmit(fd,packet,false);
    } else {
      VectorXd returned(packet.size());
      transmit(fd,returned,false);
      transmit(fd,packet,true);
      packet.swap(returned);
    }
    if (packet[0]!=it || packet[1]!=edge || !packet.allFinite())
      Rcpp::stop("Out of sequence replica exchange.");
    const bool accept=colder ? ladder.offer(edge,likelihood,packet[2],log_u) :
      packet[3]<FactorLadder::log_odds(ladder.beta[edge],ladder.beta[edge+1],packet[2],likelihood);
    if (!accept) return;
    fields(incoming,false);
    MatrixXd full(2,4);
    full<<incoming.target_impact.col(0),incoming.impact.col(0),
          incoming.target_impact.col(1),incoming.impact.col(1);
    if (incoming.dense.build(full,2,2)!=DenseImpact::valid || (incoming.impact.row(1).array()<=0).any())
      Rcpp::stop("Inadmissible exchanged impacts.");
    if (it<=200 && std::abs(incoming.measurement_loglik()-packet[2])>1e-8)
      Rcpp::stop("Invalid exchanged likelihood.");
    ladder.phase[i]=static_cast<int>(packet[4]);
    here.exchange_state(incoming);
  }
};

int orientation(const FactorChain& m) {
  const double d=m.target_impact(0,0)*m.impact(1,0)-m.target_impact(1,0)*m.impact(0,0);
  if (!std::isfinite(d) || d==0) Rcpp::stop("Invalid determinant in U.S. sweep.");
  return d>0 ? 1 : -1;
}
}

RcppExport SEXP mixing_pipes(SEXP size) {
BEGIN_RCPP
  int count=Rcpp::as<int>(size);
  if (count<1 || count>48) Rcpp::stop("Invalid worker count.");
  Rcpp::IntegerVector fds(2*(count-1));
  for (int i=0;i<count-1;++i) {
    int pair[2];
    if (socketpair(AF_UNIX,SOCK_STREAM,0,pair)) Rcpp::stop("Cannot open local replica pipes.");
    for (int j=0;j<2;++j) {
      fds[2*i+j]=pair[j];
      timeval timeout{300,0};
      if (setsockopt(pair[j],SOL_SOCKET,SO_RCVTIMEO,&timeout,sizeof(timeout)) ||
          setsockopt(pair[j],SOL_SOCKET,SO_SNDTIMEO,&timeout,sizeof(timeout)))
        Rcpp::stop("Cannot set replica pipe timeout.");
#ifdef SO_NOSIGPIPE
      int on=1;
      setsockopt(pair[j],SOL_SOCKET,SO_NOSIGPIPE,&on,sizeof(on));
#endif
    }
  }
  return fds;
END_RCPP
}

RcppExport SEXP mixing_run(SEXP setup,SEXP settings,SEXP pipes,SEXP slot,SEXP observer) {
BEGIN_RCPP
  Rcpp::RNGScope rng;
  const List input(setup), cfg(settings);
  const Rcpp::IntegerVector fds(pipes),times=cfg["schedule"];
  const int rank=Rcpp::as<int>(slot),count=1+fds.size()/2;
  Pipes local(fds,rank);
  const VectorXd powers=checked_powers(Rcpp::as<NumericVector>(cfg["powers"]));
  const int span=powers.size()/count;
  if (rank<0 || rank>=count || (count>1 && (span%2 || powers.size()!=span*count)))
    Rcpp::stop("Invalid partition of ladder.");
  const int iter=times[0], warmup=times[1], thin=times[2], block=times[3];
  if (warmup<1 || iter<=warmup || thin<1 || block<1 ||
      (iter-warmup)%thin || ((iter-warmup)/thin)%block) Rcpp::stop("Invalid study schedule.");
  const bool elliptical=cfg["elliptical"],coupled=cfg["coupled"],
             windows=cfg["joint_shock"],transport=cfg["transport_update"];
  Rcpp::Function publish(observer);
  FactorLadder ladder(Rcpp::as<MatrixXd>(input["Y"]), Rcpp::as<MatrixXd>(input["Zlags"]),
                      Rcpp::as<MatrixXd>(input["Linit"]), Rcpp::as<int>(input["H"]),
                      false,List::create(),List::create(),Rcpp::as<List>(input["impact_spec"]),
                      powers,rank*span,(rank+1)*span);
  FactorChain& m=ladder[ladder.start];
  if (!m.square || !m.prior.dense() || m.r!=2 || m.S!=2 || m.H!=8 || m.m!=1 ||
      m.proxy.m.cols() || m.prior.mean.size()!=8) Rcpp::stop("Expected the US structural model.");
  std::vector<std::unique_ptr<Boundary>> boundary;
  if (local.left>=0) boundary.emplace_back(new Boundary(local.left,ladder,false));
  if (local.right>=0) boundary.emplace_back(new Boundary(local.right,ladder,true));
  int changes=0,negative=0,direction=orientation(m);
  List batch(block);
  for (int it=1;it<=iter;++it) {
    if ((it-1)%8==0) Rcpp::checkUserInterrupt();
    ladder.advance(it,warmup,windows,true,false,transport,elliptical,coupled);
    if (count>1 && !(it%2)) {
      // Disjoint pairs of processes in each pass. Every temperature
      // participates in at most one swap across both passes.
      for (int pass=0;pass<2;++pass) for (auto& edge:boundary)
        if ((edge->edge/span)%2==pass) edge->exchange(it);
    }
    if (count>1) ladder.endpoints();
    if (rank) continue;
    const int next=orientation(m);
    changes+=next!=direction;
    negative+=next<0;
    direction=next;
    if (it<warmup || (it-warmup)%thin) continue;
    if (it>warmup) {
      const int k=((it-warmup)/thin-1)%block;
      List state=m.state();
      state["factor"]=m.F;
      batch[k]=state;
      if (k+1!=block) continue;
    }
    List info=List::create(
      Rcpp::_["iteration"]=it,Rcpp::_["changes"]=changes,Rcpp::_["negative"]=negative,
      Rcpp::_["end_sign"]=direction,Rcpp::_["joint_attempts"]=m.joint_proposals,
      Rcpp::_["joint_accepts"]=m.joint_accepted,Rcpp::_["parameter"]=m.parameter_stats(),
      Rcpp::_["component"]=m.accepted,Rcpp::_["proposal"]=m.proposal,
      Rcpp::_["scale"]=m.weave_scale,Rcpp::_["weave"]=m.weave_stats,
      Rcpp::_["trips"]=ladder.trips);
    if (elliptical) info["ellipse"]=m.ellipse_stats();
    if (transport) info["transport"]=m.transport_stats();
    if (windows) info["windows"]=m.shock_stats();
    publish(it==warmup ? List::create() : batch,info);
    changes=negative=0;
    batch=List(block);
  }
  List result=ladder.stats();
  result["final"]=m.state();
  result["factor"]=m.F;
  return result;
END_RCPP
}
