// Included inside FactorChain. Within a date, a proxied target precedes the
// background innovations. Adjacent coordinates in memory are adjacent shocks,
// then adjacent dates, including all H presample dates.
private:
  struct ShockBand {
    // Lower triangle Q(i,j) at (i-j,j). On factorization, Q = C C' and
    // rhs = C^{-1} b. Sample by solving C' x = rhs + z.
    MatrixXd band;
    VectorXd rhs;
    double logdet=0; // log |C|
    ShockBand(int size,int width) : band(MatrixXd::Zero(width,size)), rhs(VectorXd::Zero(size)) {}

    void factorize(int first,int q) {
      const int size=rhs.size(), width=band.rows();
      for (int j=0;j<size;++j) {
        double* col=band.col(j).data();
        if (!(col[0]>0) || !std::isfinite(col[0]))
          Rcpp::stop("Invalid shock precision pivot at date %d, coordinate %d.",first+j/q+1,j%q+1);
        col[0]=std::sqrt(col[0]);
        logdet+=std::log(col[0]);
        const double inv=1/col[0];
        rhs[j]*=inv;
        const int last=std::min(width,size-j);
        for (int k=1;k<last;++k) {
          col[k]*=inv;
          rhs[j+k]-=col[k]*rhs[j];
        }
        // Only the first 'last' columns of the trailing triangle change.
        for (int k=1;k<last;++k) {
          double* dst=band.col(j+k).data();
          for (int i=k;i<last;++i) dst[i-k]-=col[i]*col[k];
        }
      }
      if (!rhs.allFinite() || !std::isfinite(logdet))
        Rcpp::stop("Nonfinite shock precision solve at date %d.", first+1);
    }

    VectorXd draw(const VectorXd& z) const {
      VectorXd x=rhs+z;
      for (int j=x.size()-1;j>=0;--j) {
        const int count=std::min(band.rows(),x.size()-j)-1;
        x[j]=(x[j]-band.col(j).segment(1,count).dot(x.segment(j+1,count)))/band(0,j);
      }
      if (!x.allFinite()) Rcpp::stop("Nonfinite joint shock draw.");
      return x;
    }

    // The same additive normalizing constant cancels in both directions.
    double log_density(const VectorXd& x) const {
      double lp=logdet;
      for (int j=0;j<x.size();++j) {
        const int count=std::min(band.rows(),x.size()-j);
        const double e=band.col(j).head(count).dot(x.segment(j,count))-rhs[j];
        lp-=0.5*e*e;
      }
      return lp;
    }
  };

  struct ShockMaps {
    int q, stride, dates;
    MatrixXd response, weighted, cross;
    ShockMaps(FactorChain& model, bool full=false) {
      const int H=model.H;
      q=model.shock_count();
      stride=model.S*q;
      dates=full ? model.n+H : model.shock_dates();
      response.resize(model.r,stride*(H+1));
      for (int j=0;j<q;++j) {
        model.prepare_filter(j+model.m-q);
        for (int s=0;s<model.S;++s) for (int h=0;h<=H;++h)
          response.col(h*stride+s*q+j)=model.g[s].col(h);
      }
      weighted.noalias()=model.W*response;
      // Precompute the interior precision blocks. On the panel boundaries
      // use only the terms for which both impulse responses are observed.
      if (model.n>H) {
        const int count=std::min(H+1,dates);
        cross=MatrixXd::Zero(stride,count*stride);
        for (int d=0;d<count;++d) for (int h=0;h<=H-d;++h)
          cross.middleCols(d*stride,stride).noalias()+=
            response.middleCols(h*stride,stride).transpose()*weighted.middleCols((h+d)*stride,stride);
      }
    }
  };

  int shock_count() const { return m+(proxy.m.cols()>0); }
  int shock_dates() const {
    return S==1 ? n+H : std::min(H+1,std::max(1,24/std::max(1,shock_count())));
  }
  double blocks_attempted=0, blocks_accepted=0, sign_proposed=0, sign_accepted=0;
  double flips_proposed=0, flips_accepted=0, block_numerical_failures=0;

  // For a full Gaussian replacement, build the likelihood at zero latent
  // shocks directly. Removing a large old path from a rounded residual can
  // lose all the information in Y. The new draw adds its signal to this F.
  void set_observed_offset() {
    F.setZero();
    if (proxy.m.cols()) return;
    for (int i=0;i<r;++i) {
      F.col(i)=a(i,0)*filtered(0,0,b(i,0),c(i,0));
      if (!prior.legacy()) F.col(i)+=target_impact(i,0)*Z.col(0);
    }
  }

  // Raw within-window contributions. Centering terms, observed targets and
  // innovations outside the window are common to every sign configuration.
  MatrixXd shock_signal(const ShockMaps& map, int first, int lo, int rows,
                        const VectorXd& x, const std::vector<int>& branch) const {
    MatrixXd value=MatrixXd::Zero(r,rows);
    for (int i=0;i<x.size();++i) {
      const int t=first+i/map.q;
      for (int h=std::max(0,H-t);h<=std::min(H,n+H-1-t);++h)
        value.col(t+h-H-lo)+=x[i]*map.response.col(h*map.stride+branch[i]);
    }
    return value;
  }

  void shock_precision(ShockBand& law, const ShockMaps& map, int first, int lo,
                       const MatrixXd& zero_score, const std::vector<int>& branch) const {
    const int size=law.rhs.size(), q=map.q, stride=map.stride;
    for (int j=0;j<size;++j) {
      const int t=first+j/q;
      const bool target=q>m && j%q==0;
      double* col=law.band.col(j).data();
      col[0]=1+(target ? proxy.precision[t] : 0);
      double b0=target ? proxy.linear[t] : 0;
      const int last=std::min(H,n+H-1-t);
      for (int h=std::max(0,H-t);h<=last;++h)
        b0+=map.response.col(h*stride+branch[j]).dot(zero_score.col(t+h-H-lo));
      law.rhs[j]=b0;
      // Q(i,j) sums products of the two signed impulse maps at all
      // overlapping responses, with d the distance between shock dates.
      const int end=std::min(size,j+static_cast<int>(law.band.rows())-j%q);
      for (int i=j;i<end;++i) {
        const int d=i/q-j/q;
        const int h0=std::max(d,H-t);
        if (map.cross.size() && h0==d && last==H) {
          col[i-j]+=map.cross(branch[i],d*stride+branch[j]);
        } else {
          double entry=0;
          for (int h=h0;h<=last;++h)
            entry+=map.response.col((h-d)*stride+branch[i]).dot(map.weighted.col(h*stride+branch[j]));
          col[i-j]+=entry;
        }
      }
    }
  }

  void shock_block(const ShockMaps& map, int first, int dates, bool record,
                   const List* request=nullptr, List* check=nullptr) {
    const int q=map.q, size=q*dates, width=q*std::min(H+1,dates);
    const int lo=std::max(0,first-H), rows=std::min(n,first+dates)-lo;
    VectorXd old(size), z(size);
    std::vector<int> branch(size);
    for (int i=0;i<size;++i) {
      const int j=i%q+m-q, t=first+i/q;
      old[i]=j<0 ? proxy.target[t] : U(t,j);
      branch[i]=i%q+((S==2 && old[i]<0) ? q : 0);
    }
    if (request) z=read_vector(*request,"normal",size);
    else for (int i=0;i<size;++i) z[i]=normal();

    MatrixXd old_signal, zero_score=score.middleRows(lo,rows).transpose();
    if (S==2 || check) old_signal=shock_signal(map,first,lo,rows,old,branch);
    if (S==2) zero_score.noalias()+=W*old_signal;
    ShockBand forward(size,width);
    shock_precision(forward,map,first,lo,zero_score,branch);
    if (check) {
      (*check)["band"]=forward.band;
      (*check)["linear"]=forward.rhs;
    }
    forward.factorize(first,q);
    const VectorXd x=forward.draw(z);
    int flips=0;
    for (int i=0;i<size;++i) if ((x[i]<0)!=(old[i]<0)) {
      ++flips;
      if (S==2) branch[i]=i%q+(x[i]<0 ? q : 0);
    }
    MatrixXd delta=shock_signal(map,first,lo,rows,x,branch);
    if (S==2) delta-=old_signal;
    const MatrixXd weighted=W*delta;
    double ratio=0, target_delta=0, log_forward=0, log_reverse=0;
    // If the sign pattern is unchanged, both directions have the same
    // Gaussian independence proposal, proportional to the target there.
    if ((S==2 && flips) || check) {
      log_forward=forward.logdet-0.5*z.squaredNorm();
      if (S==2 && flips) {
        ShockBand reverse(size,width);
        shock_precision(reverse,map,first,lo,zero_score,branch);
        reverse.factorize(first,q);
        log_reverse=reverse.log_density(old);
      } else log_reverse=forward.log_density(old);
      target_delta=(delta.array()*(score.middleRows(lo,rows).transpose()-0.5*weighted).array()).sum();
      // The symmetric diagnostic compares the two levels to the same
      // observed offset. Production symmetric draws need no MH evaluation.
      if (S==1) target_delta-=(old_signal.array()*(zero_score-0.5*(W*old_signal)).array()).sum();
      for (int i=0;i<size;++i) {
        const int t=first+i/q;
        const bool target=q>m && i%q==0;
        const double b0=target ? proxy.linear[t] : 0;
        const double p0=1+(target ? proxy.precision[t] : 0);
        target_delta+=(x[i]-old[i])*(b0-0.5*p0*(x[i]+old[i]));
      }
      if (S==2 && flips) ratio=target_delta+log_reverse-log_forward;
    }
    const bool valid=std::isfinite(ratio) && delta.allFinite() && weighted.allFinite();
    if (!valid && S==1) Rcpp::stop("Nonfinite factor or score in symmetric joint shock draw.");
    const bool accept=valid && (ratio>=0 ||
        (request ? Rcpp::as<double>((*request)["log_uniform"]) : std::log(R::runif(0,1))) < ratio);
    if (record) {
      ++blocks_attempted;
      blocks_accepted+=accept;
      sign_proposed+=flips>0;
      sign_accepted+=accept && flips>0;
      flips_proposed+=flips;
      if (accept) flips_accepted+=flips;
      block_numerical_failures+=!valid;
    }
    if (accept) {
      for (int i=0;i<size;++i) {
        const int j=i%q+m-q, t=first+i/q;
        if (j<0) proxy.target[t]=x[i]; else U(t,j)=x[i];
      }
      F.middleRows(lo,rows)+=delta.transpose();
      score.middleRows(lo,rows)-=weighted.transpose();
    }
    if (check) {
      (*check)["candidate"]=x;
      (*check)["log_ratio"]=ratio;
      (*check)["target_delta"]=target_delta;
      (*check)["log_forward"]=log_forward;
      (*check)["log_reverse"]=log_reverse;
      (*check)["accepted"]=accept;
      (*check)["factor"]=F;
      (*check)["score"]=score;
      (*check)["state"]=state();
    }
  }

public:
  void joint_shocks(int iteration,int warmup) {
    if (!shock_count()) return;
    const ShockMaps map(*this);
    const int offset=S==1 ? 0 : pick(map.dates);
    // A random origin reshuffles window boundaries without using the state.
    for (int start=-offset;start<n+H;start+=map.dates) {
      const int first=std::max(0,start), end=std::min(n+H,start+map.dates);
      shock_block(map,first,end-first,iteration>warmup);
    }
  }

  List shock_stats() const {
    return List::create(Rcpp::_["attempted"]=blocks_attempted, Rcpp::_["accepted"]=blocks_accepted,
      Rcpp::_["sign_proposed"]=sign_proposed, Rcpp::_["sign_accepted"]=sign_accepted,
      Rcpp::_["flips_proposed"]=flips_proposed, Rcpp::_["flips_accepted"]=flips_accepted,
      Rcpp::_["numerical_failures"]=block_numerical_failures, Rcpp::_["max_dates"]=shock_dates(),
      Rcpp::_["half_bandwidth"]=std::max(0,shock_count()*std::min(H+1,shock_dates())-1));
  }

  List inspect_shocks(const List& request) {
    if (!shock_count()) Rcpp::stop("No latent shocks to draw.");
    if (S==1) {
      set_observed_offset();
      refresh_scores();
    }
    const ShockMaps map(*this);
    const int start=Rcpp::as<int>(request["first"]), dates=Rcpp::as<int>(request["dates"]);
    if (start<1 || dates<1 || dates>map.dates || start>n+H-dates+1 ||
        (S==1 && dates!=n+H)) Rcpp::stop("Invalid joint shock test window.");
    List out=List::create();
    shock_block(map,start-1,dates,false,&request,&out);
    return out;
  }
private:
