// Included inside FactorChain. One block contains the responses of factor i
// to shock j on both signs (one branch in a symmetric model).
private:
  enum ParameterResult { block_accept, block_mh, block_sign, block_orientation,
                         block_singular, block_nonfinite, block_outcomes };

  struct ParameterTuning {
    VectorXd mean;
    MatrixXd scatter, root;
    double scale=0.32, window_accept=0;
    double counts[block_outcomes]={};

    explicit ParameterTuning(int d) : mean(VectorXd::Zero(d)), scatter(MatrixXd::Zero(d,d)),
                                      root(MatrixXd::Identity(d,d)) {}

    // Welford covariance in units of the independent shape priors. Pool
    // with four prior observations and add a small ridge to proposal scales.
    void adapt(const VectorXd& value, int iteration, bool accept) {
      window_accept+=accept;
      VectorXd delta=value-mean;
      mean+=delta/iteration;
      scatter.noalias()+=delta*(value-mean).transpose();
      if (iteration%25) return;
      MatrixXd covariance=scatter;
      covariance.diagonal().array()+=4;
      covariance/=iteration+3.0;
      covariance.diagonal().array()+=1e-6;
      Eigen::LLT<MatrixXd> ch(covariance);
      if (!covariance.allFinite() || ch.info()!=Eigen::Success)
        Rcpp::stop("Invalid adaptive covariance in the joint response proposal.");
      root=ch.matrixL();
      double gain=std::min(1.0,2.0/std::sqrt(iteration/25.0));
      scale=std::max(1e-4,std::min(8.0,scale*std::exp(gain*(window_accept/25.0-0.25))));
      window_accept=0;
    }
  };
  std::vector<ParameterTuning> parameter_tuning;
  double independent_refreshes=0, coupled_attempts=0;

  // Interleaved centers and log widths, standardized to unit prior variance.
  VectorXd parameter_shape(int i,int j) const {
    VectorXd shape(2*S);
    for (int s=0;s<S;++s) {
      shape[2*s]=(b(i,j+s*J)-0.5*H)/center_sd;
      shape[2*s+1]=(std::log(c(i,j+s*J))-log_width_mean)/width_log_sd;
    }
    return shape;
  }

  // A symmetric random walk in shape, followed by a reversible normal
  // transition in standardized amplitude/impact coordinates. Its proposal
  // density cancels the corresponding posterior Gaussian, so the MH ratio
  // uses the unrestricted integrated mass and the support indicator only.
  // No factor-path change of variables is involved, as shocks are held fixed.
  ParameterResult parameter_move(int i, int j, const VectorXd& shape, const VectorXd& next,
                                 const List* request=nullptr, List* audit=nullptr, double rho=0) {
    if (!next.allFinite()) return block_nonfinite;
    int dim=S, col[2]={-1,-1}, free[2]={-1,-1};
    for (int s=0;s<S;++s) {
      if (!prior.legacy()) free[s]=prior.index[i+r*(j+s*J)];
      if (free[s]>=0 || (prior.legacy() && j>0 && i>=j-1)) col[s]=dim++;
    }
    MatrixXd design(n,dim), candidate(n,dim), P=MatrixXd::Identity(dim,dim);
    VectorXd beta(dim), gradient(dim);
    double center[2],width[2];
    for (int s=0;s<S;++s) {
      const int q=j+s*J, k=col[s];
      center[s]=0.5*H+center_sd*next[2*s];
      width[s]=std::exp(log_width_mean+width_log_sd*next[2*s+1]);
      if (!std::isfinite(center[s]) || !std::isfinite(width[s]) || width[s]<=0)
        return block_nonfinite;
      beta[s]=gradient[s]=a(i,q);
      design.col(s)=filtered(j,s,b(i,q),c(i,q));
      candidate.col(s)=filtered(j,s,center[s],width[s]);
      if (k<0) continue; // Fixed contributions remain in the likelihood offset.
      design.col(k)=X[q].col(0);
      candidate.col(k)=design.col(k);
      beta[k]=impact_value(i,j,s);
      gradient[k]=beta[k];
      if (free[s]>=0) {
        // Off-block correlations enter through the full prior gradient.
        gradient[k]=prior.prior_gradient(free[s]);
        for (int t=0;t<S;++t) if (free[t]>=0)
          P(k,col[t])=prior.precision(free[s],free[t]);
      }
    }

    // Increments relative to the current beta. For design X and shape-only
    // factor change d, the log kernel in delta is
    //    score'd - w*d'd/2 + h'delta - delta'A delta/2
    // with h=X'(score-w*d)-gradient and A=P+w*X'X.
    const double w=W(i,i);
    VectorXd d=(candidate.leftCols(S)-design.leftCols(S))*beta.head(S);
    Eigen::LLT<MatrixXd> ch;
    VectorXd z;
    auto mass = [&](const MatrixXd& x, const VectorXd& adjusted_score, double& logdet_root) {
      MatrixXd A=P;
      A.selfadjointView<Eigen::Lower>().rankUpdate(x.transpose(),w);
      ch.compute(A);
      if (ch.info()!=Eigen::Success || !A.allFinite())
        Rcpp::stop("Invalid Gaussian precision in the joint response proposal.");
      z=ch.matrixL().solve(x.transpose()*adjusted_score-gradient);
      logdet_root=ch.matrixLLT().diagonal().array().log().sum();
      return 0.5*z.squaredNorm()-logdet_root;
    };
    double old_logdet, new_logdet;
    const double old_mass=mass(design,score.col(i),old_logdet);
    // z=R_old*(mu_old-beta) with R'R=A. Save its negative before the
    // second factorization. The sign matters when coupling the endpoints.
    VectorXd residual;
    if (rho!=0) residual=-z;
    const double new_mass=mass(candidate,score.col(i)-w*d,new_logdet);
    const double ratio=new_mass-old_mass+d.dot(score.col(i)-0.5*w*d)
                       -0.5*(next-shape).dot(next+shape);
    if (!std::isfinite(ratio)) return block_nonfinite;
    VectorXd noise(dim);
    if (request) noise=read_vector(*request,"normal",dim);
    else for (int k=0;k<dim;++k) noise[k]=normal();
    if (rho!=0) noise=rho*residual+std::sqrt((1-rho)*(1+rho))*noise;
    VectorXd proposed=beta+ch.matrixU().solve(z+noise);
    if (audit) {
      (*audit)["ratio"]=ratio;
      (*audit)["logdet_term"]=old_logdet-new_logdet;
      (*audit)["proposed"]=proposed;
      (*audit)["mean"]=VectorXd(beta+ch.matrixU().solve(z));
      (*audit)["precision"]=ch.reconstructedMatrix();
    }
    if (!proposed.allFinite()) return block_nonfinite;
    // One rejection leaves the entire block unchanged. Redrawing until
    // admissible would require a shape-dependent truncation correction.
    for (int s=0;s<S;++s) if (col[s]>=0) {
      double value=proposed[col[s]];
      if (prior.legacy() ? (i==j-1 && value<=0) : !prior.allowed(i+r*(j+s*J),value))
        return block_sign;
    }
    double log_u=request ? Rcpp::as<double>((*request)["log_u"]) : std::log(R::runif(0,1));
    if (!(log_u<ratio)) return block_mh;
    DenseImpact branches;
    const bool rebuild=prior.dense() && (square || j>0) && dim>S;
    if (rebuild) {
      MatrixXd background=impact, target=target_impact;
      for (int s=0;s<S;++s) if (col[s]>=0) {
        if (!j) target(i,s)=proposed[col[s]];
        else background(i,s*m+j-1)=proposed[col[s]];
      }
      const auto status=build_branches(branches,background,target);
      if (status==DenseImpact::singular) return block_singular;
      if (status==DenseImpact::orientation) return block_orientation;
    }
    d.noalias()+=candidate*(proposed-beta);
    if (!d.allFinite()) return block_nonfinite;
    for (int s=0;s<S;++s) {
      const int q=j+s*J;
      a(i,q)=proposed[s];
      b(i,q)=center[s];
      c(i,q)=width[s];
      if (col[s]>=0) impact_value(i,j,s)=proposed[col[s]];
      if (free[s]>=0) prior.deviation[free[s]]=proposed[col[s]]-prior.mean[free[s]];
    }
    if (rebuild) dense=std::move(branches);
    apply_factor_change(i,d);
    return block_accept;
  }

public:
  void joint_parameters(int iteration,int warmup,bool coupled=false) {
    if (parameter_tuning.empty()) parameter_tuning.assign(r*J,ParameterTuning(2*S));
    VectorXd noise(2*S);
    for (int j=0;j<J;++j) for (int i=0;i<r;++i) {
      ParameterTuning& tuning=parameter_tuning[i+r*j];
      const VectorXd shape=parameter_shape(i,j);
      for (int k=0;k<2*S;++k) noise[k]=normal();
      VectorXd next=shape+tuning.scale*(tuning.root*noise);
      double rho=0;
      if (coupled) {
        // Select the mixture component independently of the state. Tune
        // only in warmup, so the reverse move has exactly the same rho.
        if (R::runif(0,1)>=0.10) rho=std::exp(-0.5*tuning.scale*tuning.scale);
        if (iteration>warmup) { ++coupled_attempts; independent_refreshes+=(rho==0); }
      }
      auto status=parameter_move(i,j,shape,next,nullptr,nullptr,rho);
      if (iteration<=warmup)
        tuning.adapt(status==block_accept ? next : shape,iteration,status==block_accept);
      else ++tuning.counts[status];
    }
  }

  List parameter_stats() const {
    const char* labels[]={"accepted","rejected","sign_rejections","orientation_rejections",
                          "singular_rejections","nonfinite"};
    MatrixXd attempts=MatrixXd::Zero(r,J), tuning=MatrixXd::Constant(r,J,0.32);
    MatrixXd roots(2*S,2*S*r*J);
    List out=List::create();
    for (int k=0;k<block_outcomes;++k) {
      MatrixXd counts=MatrixXd::Zero(r,J);
      for (size_t t=0;t<parameter_tuning.size();++t) counts(t)=parameter_tuning[t].counts[k];
      attempts+=counts;
      out[labels[k]]=counts;
    }
    for (int t=0;t<r*J;++t) {
      auto block=roots.middleCols(t*2*S,2*S);
      if (parameter_tuning.empty()) block.setIdentity();
      else {
        tuning(t)=parameter_tuning[t].scale;
        block=parameter_tuning[t].root;
      }
    }
    out["attempted"]=attempts;
    out["tuning"]=tuning;
    out["shape_cholesky"]=packed(roots,{2*S,2*S,r,J});
    if (coupled_attempts) out["independent_refreshes"]=independent_refreshes;
    return out;
  }

  // Deterministic access to the production kernel for independent MH checks.
  List inspect_parameters(const List& request) {
    const int i=Rcpp::as<int>(request["factor"])-1, j=Rcpp::as<int>(request["shock"]);
    if (i<0 || i>=r || j<0 || j>=J) Rcpp::stop("Invalid response block.");
    const VectorXd shape=parameter_shape(i,j), next=read_vector(request,"shape",2*S);
    List audit=List::create();
    const double rho=request.containsElementNamed("rho") ? Rcpp::as<double>(request["rho"]) : 0;
    if (!(rho>=0 && rho<1)) Rcpp::stop("Invalid coupling correlation.");
    auto status=parameter_move(i,j,shape,next,&request,&audit,rho);
    audit["status"]=static_cast<int>(status);
    audit["final"]=state();
    audit["factor"]=F;
    audit["score"]=score;
    audit["deviation"]=prior.deviation;
    return audit;
  }
private:
