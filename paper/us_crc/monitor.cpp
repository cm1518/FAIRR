// Separate observer for the U.S. length experiment. Compile with -I<repo>/src.
// Use the production class, initialization, and complete sweep unchanged.
#include "factorfair.cpp"

namespace {
int orientation_us(const FactorChain& model) {
  // The dense prior requires agreement of all four mixed determinants.
  const double det = model.target_impact(0,0)*model.impact(1,0)
                   - model.target_impact(1,0)*model.impact(0,0);
  if (!std::isfinite(det) || det==0) Rcpp::stop("Degenerate impact determinant.");
  return det < 0 ? -1 : 1;
}
}

RcppExport SEXP us_run(SEXP setup, SEXP schedule, SEXP observer) {
BEGIN_RCPP
  Rcpp::RNGScope rng;
  const List input(setup);
  const Rcpp::IntegerVector times(schedule);
  if (times.size()!=4) Rcpp::stop("Expected iterations, warmup, spacing, and block size.");
  const int iter=times[0], warmup=times[1], thin=times[2], block=times[3];
  if (warmup<1 || iter<=warmup || thin<1 || block<1 ||
      (iter-warmup)%thin || ((iter-warmup)/thin)%block)
    Rcpp::stop("Invalid U.S. schedule.");
  Rcpp::Function publish(observer);
  FactorChain model(Rcpp::as<MatrixXd>(input["Y"]), Rcpp::as<MatrixXd>(input["Zlags"]),
                    Rcpp::as<MatrixXd>(input["Linit"]), Rcpp::as<int>(input["H"]),
                    false, List::create(), List::create(), Rcpp::as<List>(input["impact_spec"]));
  if (!model.square || !model.prior.dense() || model.r!=2 || model.S!=2 ||
      model.H!=8 || model.m!=1 || model.proxy.m.cols())
    Rcpp::stop("This observer is for the U.S. observed-target specification only.");
  List batch(block);
  int direction=orientation_us(model), changes=0, negative=0;
  for (int it=1; it<=iter; ++it) {
    if ((it-1)%8==0) Rcpp::checkUserInterrupt();
    model.sweep(it,warmup,false,true,false,false);
    const int next=orientation_us(model);
    changes += next!=direction;
    negative += next<0;
    direction=next;
    if (it<warmup || (it-warmup)%thin) continue;
    if (it>warmup) {
      int k=((it-warmup)/thin-1)%block;
      List state=model.state();
      state["factor"]=model.F;
      batch[k]=state;
      if (k+1!=block) continue;
    }
    // Counters for orientation refer to the interval ending at it, including
    // the transition from the preceding endpoint. Proposal totals are cumulative.
    List info=List::create(
      Rcpp::_["iteration"]=it, Rcpp::_["changes"]=changes,
      Rcpp::_["negative"]=negative, Rcpp::_["end_sign"]=direction,
      Rcpp::_["joint_attempts"]=model.joint_proposals, Rcpp::_["joint_accepts"]=model.joint_accepted,
      Rcpp::_["reflection_attempts"]=model.reflection_proposals,
      Rcpp::_["reflection_accepts"]=model.reflection_accepted,
      Rcpp::_["parameter"]=model.parameter_stats(), Rcpp::_["component"]=model.accepted,
      Rcpp::_["proposal"]=model.proposal, Rcpp::_["scale"]=model.weave_scale,
      Rcpp::_["weave"]=model.weave_stats);
    publish(it==warmup ? List::create() : batch,info);
    changes=negative=0;
    batch=List(block);
  }
  return model.state();
END_RCPP
}
