// Included inside FactorChain. Elliptical slice sampling (Murray, Adams
// and MacKay, 2010) using the entire conditional Gaussian as the base
// measure. The residual likelihood is the indicator of admissible impacts.
private:
  double ellipse_tests=0, ellipse_sign=0, ellipse_orientation=0, ellipse_singular=0;

  void elliptical_impacts(const List* request=nullptr,List* audit=nullptr) {
    if (!prior.dense()) Rcpp::stop("Elliptical impacts require a dense impact prior.");
    const int d=prior.coordinates.size();
    if (!d) return;
    ++impact_proposals;
    ++joint_proposals;
    // Log density in free increments: g'delta - delta'P delta/2.
    // Fixed coordinates are already included in the current residual.
    MatrixXd D(n,J*S);
    for (int q=0;q<J*S;++q) D.col(q)=X[q].col(0);
    const MatrixXd cross=D.transpose()*D, linear=score.transpose()*D;
    MatrixXd P=prior.precision;
    VectorXd gradient=-P*prior.deviation;
    for (int k=0;k<d;++k) {
      const int a0=prior.coordinates[k];
      gradient[k]+=linear(a0);
      for (int l=0;l<=k;++l) {
        const int a1=prior.coordinates[l];
        P(k,l)+=cross(a0/r,a1/r)*W(a0%r,a1%r);
      }
    }
    Eigen::LLT<MatrixXd> ch(P);
    if (ch.info()!=Eigen::Success || !P.allFinite())
      Rcpp::stop("Invalid Gaussian precision in the impact ellipse.");
    VectorXd noise(d);
    if (request) noise=read_vector(*request,"normal",d);
    else for (int k=0;k<d;++k) noise[k]=normal();
    const VectorXd to_mean=ch.solve(gradient), auxiliary=ch.matrixU().solve(noise);
    if (!to_mean.allFinite() || !auxiliary.allFinite()) Rcpp::stop("Invalid impact ellipse.");
    if (audit) {
      (*audit)["precision"]=ch.reconstructedMatrix();
      (*audit)["mean"]=VectorXd(prior.mean+prior.deviation+to_mean);
      (*audit)["auxiliary"]=auxiliary;
    }

    // The initial bracket covers a full turn. Always shrink towards zero,
    // the current (feasible) state, including on a failed orientation check.
    const double turn=6.2831853071795864769;
    double angle=turn*(request ? Rcpp::as<double>((*request)["fraction"]) : R::runif(0,1));
    if (!(angle>=0 && angle<turn)) Rcpp::stop("Invalid impact ellipse angle.");
    double low=angle-turn, high=angle;
    MatrixXd next=impact, target=target_impact;
    DenseImpact branches;
    for (;;) {
      ++ellipse_tests;
      VectorXd delta=(1-std::cos(angle))*to_mean+std::sin(angle)*auxiliary;
      bool valid=true;
      for (int k=0;k<d;++k) {
        const int pos=prior.coordinates[k], i=pos%r, j=(pos/r)%J, s=pos/(r*J);
        const double x=impact_value(i,j,s)+delta[k];
        if (!prior.allowed(pos,x)) { valid=false; ++ellipse_sign; break; }
        if (j) next(i,s*m+j-1)=x;
        else target(i,s)=x;
      }
      if (valid) {
        const auto status=build_branches(branches,next,target);
        valid=status==DenseImpact::valid;
        ellipse_orientation+=(status==DenseImpact::orientation);
        ellipse_singular+=(status==DenseImpact::singular);
      }
      if (audit) {
        (*audit)["angle"]=angle;
        (*audit)["delta"]=delta;
        (*audit)["accepted"]=valid;
      }
      if (valid) {
        MatrixXd difference=MatrixXd::Zero(r,J*S);
        for (int k=0;k<d;++k) difference(prior.coordinates[k])=delta[k];
        const MatrixXd change=D*difference.transpose();
        if (!change.allFinite()) Rcpp::stop("Nonfinite impact ellipse update.");
        impact.swap(next);
        target_impact.swap(target);
        dense=std::move(branches);
        prior.deviation+=delta;
        F+=change;
        score.noalias()-=change*W;
        ++joint_accepted;
        return;
      }
      // A deterministic audit tests one candidate and its rollback.
      if (request) return;
      if (angle<0) low=angle; else high=angle;
      if (!(low<high) || angle==0) Rcpp::stop("Invalid impact ellipse bracket.");
      angle=R::runif(low,high);
    }
  }

public:
  NumericVector ellipse_stats() const {
    return NumericVector::create(Rcpp::_["attempted"]=joint_proposals,
      Rcpp::_["completed"]=joint_accepted, Rcpp::_["angles"]=ellipse_tests,
      Rcpp::_["sign_rejections"]=ellipse_sign, Rcpp::_["orientation_rejections"]=ellipse_orientation,
      Rcpp::_["singular_rejections"]=ellipse_singular);
  }

  List inspect_ellipse(const List& request) {
    List out=List::create();
    elliptical_impacts(&request,&out);
    out["final"]=state();
    out["factor"]=F;
    out["score"]=score;
    out["deviation"]=prior.deviation;
    out["counts"]=ellipse_stats();
    return out;
  }
