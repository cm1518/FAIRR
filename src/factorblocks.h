// Included inside FactorChain after factorshocks.h and factorparameters.h.
// The two optional moves use the same ordering for a complete response column.
// Position s*r+i indexes a branch and receiving factor. Coefficients are all
// amplitudes followed by the free impacts, in that order within each group.
private:
  struct ColumnLayout {
    int j;
    std::vector<int> position, free;
    ColumnLayout(const FactorChain& model, int shock) : j(shock) {
      const int size=model.r*model.S;
      for (int k=0;k<size;++k) position.push_back(k);
      for (int k=0;k<size;++k) {
        const int i=k%model.r, s=k/model.r;
        const int id=model.prior.legacy() ? -1 : model.prior.index[i+model.r*(j+s*model.J)];
        if (id>=0 || (model.prior.legacy() && j>0 && i>=j-1)) {
          position.push_back(k);
          free.push_back(id);
        }
      }
    }
    int size() const { return static_cast<int>(position.size()); }
  };
  std::vector<ColumnLayout> layouts;
  std::vector<ParameterTuning> column_tuning, transport_tuning;
  std::vector<int> transport_visits;
  VectorXd sign_attempts, sign_successes, flip_attempts, flip_successes;

  void setup_blocks(bool transport) {
    if (layouts.empty()) for (int j=0;j<J;++j) layouts.emplace_back(*this,j);
    if (!transport && column_tuning.empty())
      column_tuning.assign(J,ParameterTuning(2*r*S));
    if (transport && transport_tuning.empty()) {
      for (const auto& d: layouts) {
        transport_tuning.emplace_back(2*r*S+d.size());
        transport_tuning.back().scale=0.30/std::sqrt(static_cast<double>(n));
      }
      transport_visits.assign(J,0);
      sign_attempts=sign_successes=flip_attempts=flip_successes=VectorXd::Zero(J);
    }
  }

  // Shape is interleaved standardized center and log width. All random walks
  // use these coordinates throughout, including the corresponding priors.
  VectorXd column_state(const ColumnLayout& d) {
    const int slots=r*S;
    VectorXd x(2*slots+d.size());
    for (int k=0;k<d.size();++k) {
      const int i=d.position[k]%r, s=d.position[k]/r, q=d.j+s*J;
      if (k<slots) {
        x[2*k]=(b(i,q)-0.5*H)/center_sd;
        x[2*k+1]=(std::log(c(i,q))-log_width_mean)/width_log_sd;
        x[2*slots+k]=a(i,q);
      } else x[2*slots+k]=impact_value(i,d.j,s);
    }
    return x;
  }
  static VectorXd column_walk(const ParameterTuning& tune, const VectorXd& old) {
    VectorXd noise(old.size());
    for (int k=0;k<noise.size();++k) noise[k]=normal();
    return old+tune.scale*(tune.root*noise);
  }
  bool column_shapes(const VectorXd& next, VectorXd& centers, VectorXd& widths) const {
    for (int k=0;k<r*S;++k) {
      centers[k]=0.5*H+center_sd*next[2*k];
      widths[k]=std::exp(log_width_mean+width_log_sd*next[2*k+1]);
      if (!std::isfinite(centers[k]) || !std::isfinite(widths[k]) || widths[k]<=0)
        return false;
    }
    return true;
  }

  // Precision on this block and gradient at the OLD coefficients. The gradient
  // uses every impact in the prior, including coefficients on other shocks.
  void column_prior(const ColumnLayout& d, const VectorXd& old,
                    MatrixXd& P, VectorXd& gradient) const {
    P=MatrixXd::Identity(d.size(),d.size());
    gradient=old.tail(d.size());
    for (int k=r*S;k<d.size();++k) {
      const int id=d.free[k-r*S];
      if (id<0) continue;
      gradient[k]=prior.prior_gradient(id);
      for (int l=r*S;l<d.size();++l) P(k,l)=prior.precision(id,d.free[l-r*S]);
    }
  }

  // The proposed column is stored separately until all support and MH checks
  // succeed. Swapping twice restores bit-identical old coordinates.
  struct ColumnProposal {
    MatrixXd amplitudes, centers, widths, background, target;
    DenseImpact branches;
    bool rebuild=false;
    explicit ColumnProposal(const FactorChain& model) :
      amplitudes(model.a), centers(model.b), widths(model.c),
      background(model.impact), target(model.target_impact) {}
    void exchange(FactorChain& model) {
      amplitudes.swap(model.a); centers.swap(model.b); widths.swap(model.c);
      background.swap(model.impact); target.swap(model.target_impact);
    }
  };

  ParameterResult column_support(const ColumnLayout& d, const VectorXd& next,
                                 const VectorXd& centers, const VectorXd& widths,
                                 ColumnProposal& trial) {
    if (!next.allFinite()) return block_nonfinite;
    for (int k=0;k<d.size();++k) {
      const int i=d.position[k]%r, s=d.position[k]/r, q=d.j+s*J;
      const double value=next[2*r*S+k];
      if (k<r*S) {
        trial.amplitudes(i,q)=value;
        trial.centers(i,q)=centers[k];
        trial.widths(i,q)=widths[k];
      } else {
        if (prior.legacy() ? (i==d.j-1 && value<=0) : !prior.allowed(i+r*q,value))
          return block_sign;
        if (d.j==0) trial.target(i,s)=value;
        else trial.background(i,s*m+d.j-1)=value;
      }
    }
    trial.rebuild=prior.dense() && (square || d.j>0) && d.size()>r*S;
    if (trial.rebuild) {
      const auto result=build_branches(trial.branches,trial.background,trial.target);
      if (result==DenseImpact::singular) return block_singular;
      if (result==DenseImpact::orientation) return block_orientation;
    }
    return block_accept;
  }

  void accept_column(const ColumnLayout& d, const VectorXd& next, ColumnProposal& trial) {
    trial.exchange(*this);
    if (trial.rebuild) dense=std::move(trial.branches);
    for (int k=r*S;k<d.size();++k) {
      const int id=d.free[k-r*S];
      if (id>=0) prior.deviation[id]=next[2*r*S+k]-prior.mean[id];
    }
  }

  ParameterResult column_move(const ColumnLayout& d, const VectorXd& old, VectorXd& next,
                              const List* request=nullptr, List* audit=nullptr) {
    const int slots=r*S, dim=d.size();
    VectorXd centers(slots), widths(slots);
    if (!column_shapes(next,centers,widths)) return block_nonfinite;
    MatrixXd design(n,dim), candidate(n,dim), P, offset=MatrixXd::Zero(n,r);
    VectorXd gradient;
    column_prior(d,old,P,gradient);
    for (int k=0;k<dim;++k) {
      const int i=d.position[k]%r, s=d.position[k]/r, q=d.j+s*J;
      if (k<slots) {
        design.col(k)=filtered(d.j,s,b(i,q),c(i,q));
        candidate.col(k)=filtered(d.j,s,centers[k],widths[k]);
        offset.col(i)+=a(i,q)*(candidate.col(k)-design.col(k));
      } else {
        design.col(k)=X[q].col(0);
        candidate.col(k)=design.col(k);
      }
    }

    // In increments around old beta, integrate the unrestricted Gaussian
    // with precision A. The receiving factors share a non-diagonal W.
    Eigen::LLT<MatrixXd> ch;
    VectorXd z(dim);
    auto mass = [&](const MatrixXd& x, const MatrixXd& residual, double& logdet) {
      MatrixXd A=P;
      for (int k=0;k<dim;++k) {
        const int i=d.position[k]%r;
        z[k]=x.col(k).dot(residual.col(i))-gradient[k];
        for (int l=0;l<=k;++l)
          A(k,l)+=W(i,d.position[l]%r)*x.col(k).dot(x.col(l));
      }
      ch.compute(A);
      if (ch.info()!=Eigen::Success || !A.allFinite())
        Rcpp::stop("Invalid Gaussian precision for a response column.");
      ch.matrixL().solveInPlace(z);
      logdet=ch.matrixLLT().diagonal().array().log().sum();
      return 0.5*z.squaredNorm()-logdet;
    };
    double ld0, ld1;
    const MatrixXd offset_metric=offset*W;
    const double old_mass=mass(design,score,ld0);
    const double new_mass=mass(candidate,score-offset_metric,ld1);
    const double ratio=new_mass-old_mass+(offset.array()*(score-0.5*offset_metric).array()).sum()
        -0.5*(next.head(2*slots)-old.head(2*slots)).dot(next.head(2*slots)+old.head(2*slots));
    if (!std::isfinite(ratio)) return block_nonfinite;
    VectorXd noise(dim);
    if (request) noise=read_vector(*request,"normal",dim);
    else for (int k=0;k<dim;++k) noise[k]=normal();
    const VectorXd change=ch.matrixU().solve(z+noise);
    next.tail(dim)=old.tail(dim)+change;
    if (audit) {
      (*audit)["ratio"]=ratio;
      (*audit)["logdet_term"]=ld0-ld1;
      (*audit)["mean"]=VectorXd(old.tail(dim)+ch.matrixU().solve(z));
      (*audit)["precision"]=ch.reconstructedMatrix();
    }
    // Draw only once. Redrawing until feasible changes the MH density.
    ColumnProposal trial(*this);
    const auto status=column_support(d,next,centers,widths,trial);
    if (status!=block_accept) return status;
    const double log_u=request ? Rcpp::as<double>((*request)["log_u"]) : std::log(R::runif(0,1));
    if (!(log_u<ratio)) return block_mh;
    for (int k=0;k<dim;++k) offset.col(d.position[k]%r)+=candidate.col(k)*change[k];
    const MatrixXd metric=offset*W;
    if (!offset.allFinite() || !metric.allFinite()) return block_nonfinite;
    accept_column(d,next,trial);
    F+=offset;
    score-=metric;
    return block_accept;
  }

  // Offset at zero raw innovations. Each centered background contribution
  // adds half_mean times its negative minus positive slope on every date.
  MatrixXd transport_offset(const ShockMaps& map) const {
    MatrixXd value=MatrixXd::Zero(r,n);
    if (!proxy.m.cols()) for (int s=0;s<S;++s) for (int i=0;i<r;++i) {
      const int q=s*J;
      value.row(i)+=a(i,q)*filtered(0,s,b(i,q),c(i,q)).transpose();
      if (!prior.legacy()) value.row(i)+=target_impact(i,s)*X[q].col(0).transpose();
    }
    if (S==2) {
      VectorXd shift=VectorXd::Zero(r);
      for (int h=0;h<=H;++h) for (int j=map.q-m;j<map.q;++j) {
        const int k=h*map.stride+j;
        shift+=half_mean*(map.response.col(k+map.q)-map.response.col(k));
      }
      value.colwise()+=shift;
    }
    return value;
  }

  static double log_aux_sign(double x, bool positive) {
    // log P(s|x) for the auxiliary sign law, evaluated in both tails.
    const double a=(positive ? x : -x)/0.03;
    return std::min(0.0,a)-std::log1p(std::exp(-std::abs(a)));
  }

  ParameterResult transport_move(const ColumnLayout& d, const VectorXd& old,
                                 const VectorXd& next, int& flips,
                                 const List* request=nullptr, List* audit=nullptr) {
    const int slots=r*S, q=shock_count(), size=(n+H)*q, width=(H+1)*q;
    VectorXd centers(slots), widths(slots);
    if (!column_shapes(next,centers,widths)) return block_nonfinite;
    ColumnProposal trial(*this);
    const auto status=column_support(d,next,centers,widths,trial);
    if (status!=block_accept) return status;
    MatrixXd P;
    VectorXd gradient;
    column_prior(d,old,P,gradient);
    const VectorXd db=next.tail(d.size())-old.tail(d.size());
    const double prior_change=-db.dot(gradient+0.5*P*db)
        -0.5*(next.head(2*slots)-old.head(2*slots)).dot(next.head(2*slots)+old.head(2*slots));

    // The auxiliary map stays fixed for both endpoints. Real shock signs can
    // cross zero and always determine the actual measurement likelihood.
    std::vector<int> branch(size);
    VectorXd x(size), aux;
    if (request && S==2) aux=read_vector(*request,"aux",size);
    for (int k=0;k<size;++k) {
      const int j=k%q+m-q, t=k/q;
      x[k]=j<0 ? proxy.target[t] : U(t,j);
      bool positive=true;
      if (S==2) {
        if (request) {
          if (std::abs(aux[k])!=1) Rcpp::stop("Auxiliary signs must be +1 or -1.");
          positive=aux[k]>0;
        } else {
          const double u=R::runif(0,1);
          positive=0.03*(std::log(u)-std::log1p(-u))<x[k];
        }
      }
      branch[k]=k%q+(positive ? 0 : q);
    }

    // Compute a common data score without subtracting a potentially large
    // contribution of the old path from rounded residuals.
    const MatrixXd weighted=variance.cwiseInverse().asDiagonal()*L;
    MatrixXd data_score=weighted.transpose()*(Y.rowwise()-alpha.transpose()).transpose();
    if (power!=1) data_score*=power;
    const ShockMaps origin(*this,true);
    const MatrixXd start_offset=transport_offset(origin);
    ShockBand from(size,width), to(size,width);
    shock_precision(from,origin,0,0,data_score-W*start_offset,branch);
    from.factorize(0,q);
    VectorXd z(size);
    for (int k=0;k<size;++k) {
      const int len=std::min(width,size-k);
      z[k]=from.band.col(k).head(len).dot(x.segment(k,len))-from.rhs[k];
    }
    trial.exchange(*this);
    const ShockMaps destination(*this,true);
    MatrixXd end_factor=transport_offset(destination);
    trial.exchange(*this);
    shock_precision(to,destination,0,0,data_score-W*end_factor,branch);
    to.factorize(0,q);
    const VectorXd y=to.draw(z);

    // Gaussian transport on the augmented state (x,s). The absolute
    // Jacobian is |C_old|/|C_new| for Q=C C'. There is no fixed-F inversion.
    double auxiliary=0, innovation=0;
    for (int k=0;k<size;++k) {
      if ((x[k]<0)!=(y[k]<0)) ++flips;
      if (S==2) {
        const bool positive=branch[k]<q;
        auxiliary+=log_aux_sign(y[k],positive)-log_aux_sign(x[k],positive);
        branch[k]=k%q+(y[k]<0 ? q : 0);
      }
      const bool target=proxy.m.cols() && k%q==0;
      const double linear=target ? proxy.linear[k/q] : 0;
      const double precision=1+(target ? proxy.precision[k/q] : 0);
      innovation+=(y[k]-x[k])*(linear-0.5*precision*(y[k]+x[k]));
    }
    end_factor+=shock_signal(destination,0,0,n,y,branch);
    const MatrixXd delta=end_factor.transpose()-F;
    const MatrixXd metric=delta*W;
    const double likelihood=(delta.array()*(score-0.5*metric).array()).sum();
    const double jacobian=from.logdet-to.logdet;
    const double ratio=prior_change+innovation+likelihood+jacobian+auxiliary;
    if (audit) {
      (*audit)["ratio"]=ratio;
      (*audit)["candidate"]=y;
      (*audit)["logdet_term"]=jacobian;
      (*audit)["auxiliary"]=auxiliary;
      (*audit)["prior_change"]=prior_change;
      (*audit)["innovation"]=innovation;
      (*audit)["likelihood"]=likelihood;
    }
    if (!std::isfinite(ratio) || !end_factor.allFinite() || !metric.allFinite()) return block_nonfinite;
    const double log_u=request ? Rcpp::as<double>((*request)["log_u"]) : std::log(R::runif(0,1));
    if (!(log_u<ratio)) return block_mh;
    accept_column(d,next,trial);
    for (int k=0;k<size;++k) {
      const int j=k%q+m-q;
      if (j<0) proxy.target[k/q]=y[k]; else U(k/q,j)=y[k];
    }
    F=end_factor.transpose();
    score-=metric;
    latent_inputs();
    if (proxy.m.cols()) target_inputs();
    return block_accept;
  }

  List response_stats(const std::vector<ParameterTuning>& tuning) const {
    const char* labels[]={"accepted","rejected","sign_rejections","orientation_rejections",
                          "singular_rejections","nonfinite"};
    VectorXd attempted=VectorXd::Zero(J), scales=VectorXd::Zero(J);
    List roots(J), out=List::create();
    for (int k=0;k<block_outcomes;++k) {
      VectorXd counts=VectorXd::Zero(J);
      for (size_t j=0;j<tuning.size();++j) counts[j]=tuning[j].counts[k];
      attempted+=counts;
      out[labels[k]]=counts;
    }
    for (size_t j=0;j<tuning.size();++j) {
      scales[j]=tuning[j].scale;
      roots[j]=tuning[j].root;
    }
    out["attempted"]=attempted;
    out["tuning"]=scales;
    out["cholesky"]=roots;
    return out;
  }

public:
  void column_updates(int iteration,int warmup) {
    setup_blocks(false);
    for (const auto& d: layouts) {
      ParameterTuning& tune=column_tuning[d.j];
      const VectorXd old=column_state(d);
      VectorXd next=old;
      next.head(2*r*S)=column_walk(tune,old.head(2*r*S));
      const auto result=column_move(d,old,next);
      if (iteration<=warmup)
        tune.adapt((result==block_accept ? next : old).head(2*r*S),iteration,result==block_accept);
      else ++tune.counts[result];
    }
  }
  void transport_updates(int iteration,int warmup) {
    if ((iteration-1)%5!=0) return;
    setup_blocks(true);
    const int j=pick(J);
    const auto& d=layouts[j];
    ParameterTuning& tune=transport_tuning[j];
    const VectorXd old=column_state(d), next=column_walk(tune,old);
    int flips=0;
    const auto result=transport_move(d,old,next,flips);
    if (iteration<=warmup) {
      tune.adapt(result==block_accept ? next : old,++transport_visits[j],result==block_accept);
    } else {
      ++tune.counts[result];
      sign_attempts[j]+=flips>0;
      flip_attempts[j]+=flips;
      if (result==block_accept) {
        sign_successes[j]+=flips>0;
        flip_successes[j]+=flips;
      }
    }
  }

  List column_stats() const { return response_stats(column_tuning); }
  List transport_stats() const {
    List out=response_stats(transport_tuning);
    out["sign_proposed"]=sign_attempts;
    out["sign_accepted"]=sign_successes;
    out["flips_proposed"]=flip_attempts;
    out["flips_accepted"]=flip_successes;
    return out;
  }

  List inspect_column(const List& request) { return inspect_response(request,false); }
  List inspect_transport(const List& request) { return inspect_response(request,true); }
private:
  List inspect_response(const List& request,bool transport) {
    const int j=Rcpp::as<int>(request["shock"]);
    if (j<0 || j>=J) Rcpp::stop("Invalid column index.");
    const ColumnLayout d(*this,j);
    const VectorXd old=column_state(d);
    VectorXd next=old;
    int flips=0;
    List audit=List::create();
    ParameterResult result;
    if (transport) {
      next=read_vector(request,"parameters",old.size());
      result=transport_move(d,old,next,flips,&request,&audit);
      audit["flips"]=flips;
    } else {
      next.head(2*r*S)=read_vector(request,"shape",2*r*S);
      result=column_move(d,old,next,&request,&audit);
    }
    audit["old"]=old;
    audit["proposed"]=next;
    audit["status"]=static_cast<int>(result);
    audit["final"]=state();
    audit["factor"]=F;
    audit["score"]=score;
    audit["deviation"]=prior.deviation;
    return audit;
  }
