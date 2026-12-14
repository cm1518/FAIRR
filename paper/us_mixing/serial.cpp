// Test oracle for the distributed exchange. Keep all slots in one process.
// Switch R streams in the calling test. Never serialize a state or use a pipe.
#include "factorfair.cpp"
using Segment=Rcpp::XPtr<FactorLadder>;

RcppExport SEXP segment_start(SEXP setup,SEXP temps,SEXP low,SEXP high) {
BEGIN_RCPP
  Rcpp::RNGScope rng;
  const List input(setup);
  return Segment(new FactorLadder(Rcpp::as<MatrixXd>(input["Y"]), Rcpp::as<MatrixXd>(input["Zlags"]),
            Rcpp::as<MatrixXd>(input["Linit"]), Rcpp::as<int>(input["H"]),false,List::create(),
            List::create(),Rcpp::as<List>(input["impact_spec"]),checked_powers(NumericVector(temps)),
            Rcpp::as<int>(low),Rcpp::as<int>(high)),true);
END_RCPP
}

RcppExport SEXP segment_step(SEXP pointer,SEXP sweep,SEXP burn,SEXP moves) {
BEGIN_RCPP
  Rcpp::RNGScope rng;
  Segment part(pointer);
  const int t=Rcpp::as<int>(sweep);
  const bool full=Rcpp::as<bool>(moves);
  part->advance(t,Rcpp::as<int>(burn),full,true,false,full,true,true);
  return Rcpp::wrap((t%2==0 && part->end<part->beta.size()) ? std::log(R::runif(0,1)) : 0.);
END_RCPP
}

RcppExport SEXP segment_combine(SEXP pointers,SEXP sweep,SEXP uniforms) {
BEGIN_RCPP
  List ptrs(pointers);
  NumericVector u(uniforms);
  int t=Rcpp::as<int>(sweep);
  if (t%2==0) for(int i=0;i<ptrs.size()-1;++i) {
    Segment l(Rcpp::as<SEXP>(ptrs[i])),r(Rcpp::as<SEXP>(ptrs[i+1]));
    const int k=l->end-1;
    FactorChain& left=(*l)[k];
    FactorChain& right=(*r)[k+1];
    if (l->offer(k,left.measurement_loglik(),right.measurement_loglik(),u[i])) {
      left.exchange_state(right);
      std::swap(l->phase[k],r->phase[k+1]);
    }
  }
  for(int i=0;i<ptrs.size();++i) {
    Segment s(Rcpp::as<SEXP>(ptrs[i]));
    s->endpoints();
  }
  Segment first(Rcpp::as<SEXP>(ptrs[0]));
  List cold=(*first)[0].state();
  cold["factor"]=(*first)[0].F;
  return cold;
END_RCPP
}

RcppExport SEXP segment_stats(SEXP pointer) {
BEGIN_RCPP
  Segment slot(pointer);
  return slot->stats();
END_RCPP
}
