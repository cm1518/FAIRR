// The bridge is prior * proxy likelihood * p(Y | state)^beta. The proxy
// equations, all priors and all hard restrictions are the same at every beta.
// Alternate disjoint even and odd exchanges after complete sweeps.
VectorXd checked_powers(const NumericVector& temperatures) {
  if (!temperatures.size() || temperatures[0]!=1)
    Rcpp::stop("Inverse temperatures must start at 1.");
  for (int i=1;i<temperatures.size();++i)
    if (!(temperatures[i]>=0 && temperatures[i]<temperatures[i-1]))
      Rcpp::stop("Inverse temperatures must be strictly decreasing and nonnegative.");
  return Rcpp::as<VectorXd>(temperatures);
}

struct FactorLadder {
  std::vector<std::unique_ptr<FactorChain>> slots;
  const VectorXd beta;
  const int start, end; // half-open range in the full ladder
  VectorXd attempts, accepts, probabilities;
  // 0 hasn't visited cold, 1 visited cold, 2 visited hot after cold.
  // The marker moves with its state. Count completed cold-hot-cold trips.
  std::vector<int> phase;
  double trips=0;

  FactorLadder(const MatrixXd& Y,const MatrixXd& Z,const MatrixXd& L,int H,bool symmetric,
               const List& initial,const List& proxy,const List& spec,const VectorXd& powers,
               int first=0,int last=-1)
    : beta(powers),start(first),end(last<0 ? powers.size() : last),
      attempts(VectorXd::Zero(beta.size()-1)),accepts(attempts),probabilities(attempts),
      phase(beta.size(),0) {
    if (start<0 || start>=end || end>beta.size()) Rcpp::stop("Invalid temperature segment.");
    // Private test harnesses can initialize the whole product law exactly.
    const List hot=initial.containsElementNamed("replicas") ?
      Rcpp::as<List>(initial["replicas"]) : List::create();
    if (hot.size() && hot.size()!=beta.size()-1) Rcpp::stop("Missing replica initial states.");
    for (int i=start;i<end;++i) {
      const List state=i==0 ? initial : (hot.size() ? Rcpp::as<List>(hot[i-1]) : List::create());
      slots.emplace_back(new FactorChain(Y,Z,L,H,symmetric,state,proxy,spec,beta[i]));
    }
    phase[0]=1;
  }

  FactorChain& operator[](int index) { return *slots[index-start]; }

  static double log_odds(double cold,double hot,double ll_cold,double ll_hot) {
    return (cold-hot)*(ll_hot-ll_cold);
  }

  bool offer(int i,double left,double right,double log_u) {
    const double ratio=log_odds(beta[i],beta[i+1],left,right);
    if (!std::isfinite(ratio)) Rcpp::stop("Invalid tempering exchange.");
    ++attempts[i];
    probabilities[i]+=std::exp(std::min(0.0,ratio));
    if (log_u>=ratio) return false;
    ++accepts[i];
    return true;
  }

  void reset_counts() {
    attempts.setZero(); accepts.setZero(); probabilities.setZero(); trips=0;
    std::fill(phase.begin(),phase.end(),0);
    phase[0]=1;
  }

  void endpoints() {
    if (start==0) {
      if (phase[0]==2) ++trips;
      phase[0]=1;
    }
    if (end==beta.size() && phase.back()==1) phase.back()=2;
  }

  // Only the study runner partitions the ladder. It completes exchanges
  // across segment boundaries before calling endpoints().
  void advance(int it,int warmup,bool joint_shock,bool joint_parameter,
               bool column,bool transport,bool elliptical,bool coupled) {
    for (auto& m: slots)
      m->sweep(it,warmup,joint_shock,joint_parameter,column,transport,elliptical,coupled);
    if (beta.size()==1) return;
    if (it==warmup+1) reset_counts();
    for (int i=start+((start+it-1)%2);i+1<end;i+=2) {
      FactorChain& left=(*this)[i];
      FactorChain& right=(*this)[i+1];
      const double lhs=left.measurement_loglik(), rhs=right.measurement_loglik();
      if (offer(i,lhs,rhs,std::log(R::runif(0,1)))) {
        left.exchange_state(right);
        std::swap(phase[i],phase[i+1]);
      }
    }
    if (start==0 && end==beta.size()) endpoints();
  }

  List stats() const {
    return List::create(Rcpp::_["inverse_temperatures"]=beta,
      Rcpp::_["attempted"]=attempts,Rcpp::_["accepted"]=accepts,
      Rcpp::_["expected_accepts"]=probabilities,Rcpp::_["round_trips"]=trips);
  }
};
