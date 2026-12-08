// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace {
using Eigen::MatrixXd;
using Eigen::VectorXd;
using Rcpp::List;
using Rcpp::NumericVector;
constexpr double half_mean = 0.39894228040143267794;
constexpr double width_log_sd = 0.55;

double normal() { return R::rnorm(0.0, 1.0); }

// Sample N(mean,sd^2) restricted to x > 0. In the far tail the exponential
// proposal samples the distance from the boundary directly, avoiding subtraction.
double positive_normal(double mean, double sd) {
  const double cutoff = -mean / sd;
  if (cutoff <= 0) {
    double draw;
    do { draw = mean + sd * normal(); } while (draw <= 0);
    return draw;
  }
  const double rate = 0.5 * cutoff + 0.5 * std::hypot(cutoff, 2.0);
  for (;;) {
    const double distance = R::rexp(1.0 / rate);
    const double err = distance - 1.0 / rate;
    if (std::log(R::runif(0, 1)) <= -0.5 * err * err) return sd * distance;
  }
}

double log_half_mass(double precision, double linear, int sign) {
  const double z = sign * linear / std::sqrt(precision);
  double term;
  if (z < -30) {
    // Mills ratio expansion of exp(z^2/2) Phi(z).
    const double v = 1 / (z * z);
    term = -0.91893853320467274178 - std::log(-z) +
      std::log1p(v * (-1 + v * (3 + v * (-15 + v * (105 - 945 * v)))));
  } else {
    term = 0.5 * z * z + R::pnorm(z, 0, 1, true, true);
  }
  return term - 0.5 * std::log(precision);
}

struct Conditional {
  double A[2] = {1, 1};
  double B[2] = {0, 0};
  double positive_probability() const {
    return R::plogis(log_half_mass(A[0], B[0], 1) - log_half_mass(A[1], B[1], -1),
                     0, 1, true, false);
  }
  double draw(bool symmetric) const {
    if (symmetric) return B[0] / A[0] + normal() / std::sqrt(A[0]);
    int s = R::runif(0,1) < positive_probability() ? 0 : 1;
    int sign = s == 0 ? 1 : -1;
    return sign * positive_normal(sign * B[s] / A[s], 1.0 / std::sqrt(A[s]));
  }
};

NumericVector packed(const MatrixXd& x, const std::vector<int>& dims) {
  NumericVector out(x.data(), x.data() + x.size());
  out.attr("dim") = Rcpp::wrap(dims);
  return out;
}

MatrixXd read_matrix(const List& obj, const char* name, const std::vector<int>& dims) {
  if (!obj.containsElementNamed(name)) Rcpp::stop("Initial state missing '%s'.", name);
  NumericVector x = Rcpp::as<NumericVector>(obj[name]);
  if (Rcpp::as<std::vector<int>>(x.attr("dim")) != dims)
    Rcpp::stop("Wrong dimensions for '%s'.", name);
  MatrixXd out = Eigen::Map<MatrixXd>(x.begin(), dims.front(), x.size() / dims.front());
  if (!out.allFinite()) Rcpp::stop("Nonfinite initial '%s'.", name);
  return out;
}

VectorXd read_vector(const List& obj, const char* name, int n) {
  if (!obj.containsElementNamed(name)) Rcpp::stop("Initial state missing '%s'.", name);
  VectorXd out = Rcpp::as<VectorXd>(obj[name]);
  if (out.size() != n || !out.allFinite()) Rcpp::stop("Invalid initial '%s'.", name);
  return out;
}

NumericVector draw_array(std::vector<int> dims, int saves) {
  dims.push_back(saves);
  R_xlen_t size = 1;
  for (int d : dims) size *= d;
  NumericVector out(size);
  out.attr("dim") = Rcpp::wrap(dims);
  return out;
}

template<typename T>
void save_slice(NumericVector& out, int draw, const T& x) {
  std::copy(x.data(), x.data() + x.size(), out.begin() + static_cast<R_xlen_t>(draw) * x.size());
}

class FactorChain {
public:
  const MatrixXd Y, Z;
  const int n, p, r, H, S, J;
  const double center_sd, log_width_mean;
  MatrixXd L, U, F, a, b, c, impact, proposal, accepted;
  VectorXd alpha, variance;
  Eigen::Matrix<double,5,5> weave_stats = Eigen::Matrix<double,5,5>::Zero();
  Eigen::Matrix<double,5,1> weave_scale = Eigen::Matrix<double,5,1>::Ones();

  FactorChain(const MatrixXd& outcome, const MatrixXd& zlags, const MatrixXd& loadings,
              int horizon, bool symmetric, const List& state)
    : Y(outcome), Z(zlags), n(Y.rows()), p(Y.cols()), r(loadings.cols()), H(horizon),
      S(symmetric ? 1 : 2), J(r + 1), center_sd(std::max(1.0,H / 3.0)),
      log_width_mean(std::log(std::max(1.0,H / 4.0))), L(loadings) {
    if (H < 1 || n < 1 || p < 1 || r < 1 || p < r || Z.rows()!=n || Z.cols()!=H+1 ||
        L.rows()!=p || !Y.allFinite() || !Z.allFinite() || !L.allFinite())
      Rcpp::stop("Invalid factor model dimensions or nonfinite inputs.");
    if (state.size()) {
      L = read_matrix(state, "loadings", {p,r});
      alpha = read_vector(state, "alpha", p);
      variance = read_vector(state, "variance", p);
      U = read_matrix(state, "u", {n+H,r});
      a = read_matrix(state, "a", {r,J,S});
      b = read_matrix(state, "b", {r,J,S});
      c = read_matrix(state, "c", {r,J,S});
      impact = read_matrix(state, "impact", {r,r,S});
      if ((variance.array()<=0).any() || (c.array()<=0).any() ||
          !L.topRows(r).isApprox(MatrixXd::Identity(r,r),1e-12))
        Rcpp::stop("Invalid variance, width, or anchor block in initial state.");
      for(int s=0;s<S;++s) for(int j=0;j<r;++j) for(int i=0;i<=j;++i)
        if ((i==j && impact(i,s*r+j)<=0) || (i<j && impact(i,s*r+j)!=0))
          Rcpp::stop("Invalid lower triangular impact matrix in initial state.");
    } else {
      initialize();
    }
    proposal = MatrixXd::Constant(r, J*S, 0.32);
    accepted = MatrixXd::Zero(r,J*S);
    window = accepted;
    make_inputs();
    F = MatrixXd::Zero(n,r);
    for (int s=0;s<S;++s) for (int j=0;j<J;++j) for(int i=0;i<r;++i) {
      int q = j+s*J;
      F.col(i) += a(i,q) * filtered(j,s,b(i,q),c(i,q));
      if(j>0) F.col(i) += impact(i,s*r+j-1) * X[q].col(0);
    }
    refresh_scores();
  }

  void sweep(int iteration, int warmup) {
    measurement();
    refresh_scores();
    update_shocks(iteration);
    latent_inputs();
    for (int s=0;s<S;++s) for (int j=0;j<J;++j) for (int i=0;i<r;++i) {
      const int q = s*J+j;
      if (j>0 && i>=j-1)
        update_coefficient(i, X[q].col(0), impact(i,s*r+j-1), i==j-1);
      VectorXd x = filtered(j,s,b(i,q),c(i,q));
      update_coefficient(i, x, a(i,q), false);

      // Symmetric random walk in (center,log width); both priors on this scale are normal.
      double bp = b(i,q)+proposal(i,q)*center_sd*normal();
      double lc = std::log(c(i,q)), lcp = lc+proposal(i,q)*width_log_sd*normal();
      double cp = std::exp(lcp);
      if (!std::isfinite(cp) || cp <= 0) continue;
      VectorXd change = a(i,q)*(filtered(j,s,bp,cp)-x);
      const double db = (bp-b(i,q))*(bp+b(i,q)-H)/(center_sd*center_sd);
      const double dc = (lcp-lc)*(lcp+lc-2*log_width_mean)/(width_log_sd*width_log_sd);
      double ratio = score.col(i).dot(change)-0.5*(W(i,i)*change.squaredNorm()+db+dc);
      if (std::log(R::runif(0,1)) < ratio) {
        b(i,q)=bp; c(i,q)=cp;
        apply_factor_change(i, change);
        if(iteration<=warmup) window(i,q)++; else accepted(i,q)++;
      }
    }
    if (iteration<=warmup && iteration%25==0) {
      const double gain = std::min(1.0, 2.0/std::sqrt(iteration/25.0));
      proposal = (proposal.array()*(gain*(window.array()/25.0-0.32)).exp()).max(0.015).min(3.0);
      window.setZero();
    }
    interweave(iteration,warmup);
  }

  List state() const {
    return List::create(Rcpp::_["alpha"]=alpha,Rcpp::_["variance"]=variance,
        Rcpp::_["loadings"]=L,Rcpp::_["u"]=U,Rcpp::_["a"]=packed(a,{r,J,S}),
        Rcpp::_["b"]=packed(b,{r,J,S}),Rcpp::_["c"]=packed(c,{r,J,S}),
        Rcpp::_["impact"]=packed(impact,{r,r,S}));
  }

  Conditional inspect(int date, int shock) {
    if (date<1 || date>n+H || shock<1 || shock>r) Rcpp::stop("Invalid latent date or shock.");
    prepare_filter(shock-1);
    return site(date-1,shock-1);
  }

  // Transform a factor path to innovations holding the H presample shocks fixed.
  // cutoff bounds the negative log innovation density plus log impact determinant.
  // The early exit is exact because future squared innovations are nonnegative and
  // their log determinants have a known lower bound over all sign assignments.
  int invert(const MatrixXd& target, MatrixXd& recovered, double cutoff,
             double& cost, double& logdet) const {
    if(target.rows()!=n || target.cols()!=r || !target.allFinite())
      Rcpp::stop("Invalid factor path in inversion.");
    MatrixXd remainder = target;
    for(int s=0;s<S;++s) for(int i=0;i<r;++i)
      remainder.col(i) -= a(i,s*J)*filtered(0,s,b(i,s*J),c(i,s*J));
    std::vector<MatrixXd> paths(S*r);
    MatrixXd log_diag(r,S);
    for(int s=0;s<S;++s) for(int j=0;j<r;++j) {
      MatrixXd& path = paths[s*r+j];
      path.resize(r,H+1);
      path.col(0)=impact.col(s*r+j);
      log_diag(j,s)=std::log(path(j,0));
      int q=s*J+j+1;
      for(int h=1;h<=H;++h) for(int i=0;i<r;++i)
        path(i,h)=a(i,q)*gaussian(h,b(i,q),c(i,q));
      if(S==2) remainder.rowwise() += (s==0 ? half_mean : -half_mean)*path.rowwise().sum().transpose();
    }
    double min_det = log_diag.rowwise().minCoeff().sum();
    recovered.resize(n+H,r);
    recovered.topRows(H)=U.topRows(H);
    cost=0; logdet=0;
    for(int date=0;date<n+H;++date) {
      int t=date-H;
      if(t>=0) {
        for(int j=0;j<r;++j) {
          double component=remainder(t,j);
          int s=(S==2 && component<0) ? 1 : 0;
          const MatrixXd& path=paths[s*r+j];
          double value=component/path(j,0);
          recovered(date,j)=value;
          for(int i=j+1;i<r;++i) remainder(t,i)-=path(i,0)*value;
          cost+=0.5*value*value+log_diag(j,s);
          logdet+=log_diag(j,s);
        }
        if(!std::isfinite(cost)) return 2;
        if(cost+(n-t-1)*min_det>cutoff) return 1;
      }
      for(int j=0;j<r;++j) {
        double value=recovered(date,j);
        int s=(S==2 && value<0) ? 1 : 0;
        const MatrixXd& path=paths[s*r+j];
        int first=std::max(1,-t), last=std::min(H,n-1-t);
        for(int i=0;i<r;++i) for(int h=first;h<=last;++h)
          remainder(t+h,i)-=path(i,h)*value;
      }
    }
    return 0;
  }

private:
  MatrixXd W,score,window;
  std::vector<MatrixXd> X; // input-specific signed lag designs
  MatrixXd g[2], Wg[2];
  VectorXd inner[2][2];
  Eigen::Matrix<double,5,2> weave_window = Eigen::Matrix<double,5,2>::Zero();

  int pick(int count) const { return std::min(count-1, static_cast<int>(R::runif(0,1)*count)); }

  double innovation_cost() const {
    double cost=0.5*U.bottomRows(n).squaredNorm();
    for(int j=0;j<r;++j) {
      double lp=std::log(impact(j,j)), lm=std::log(impact(j,(S-1)*r+j));
      for(int t=H;t<n+H;++t) cost+=U(t,j)>=0 ? lp : lm;
    }
    return cost;
  }

  // Last coordinate in this representation changes F and alpha together to keep
  // the entire measurement fit fixed. Its additional translation has unit Jacobian.
  int fixed_path_move(int kind, double step, double& old_cost) {
    int i=pick(r), q=pick(J*S), j=pick(r), s=pick(S);
    if(kind==2) i=j+pick(r-j);
    const double old_a=a(i,q), old_b=b(i,q), old_c=c(i,q), old_impact=impact(i,s*r+j);
    double prior_diff=0;
    VectorXd alpha_new=alpha;
    MatrixXd target=F;
    if(kind==0) {
      a(i,q)+=step*normal();
      prior_diff=-0.5*(a(i,q)*a(i,q)-old_a*old_a);
    } else if(kind==1) {
      double lc=std::log(old_c), lcp=lc+step*width_log_sd*normal();
      double cp=std::exp(lcp);
      if(!std::isfinite(cp) || cp<=0) return 2;
      c(i,q)=cp; b(i,q)+=step*center_sd*normal();
      prior_diff=-0.5*((b(i,q)-old_b)*(b(i,q)+old_b-H)/(center_sd*center_sd) +
                       (lcp-lc)*(lcp+lc-2*log_width_mean)/(width_log_sd*width_log_sd));
    } else if(kind==2) {
      double log_step=step*normal();
      double value=i==j ? old_impact*std::exp(log_step) : old_impact+log_step;
      if(!std::isfinite(value) || (i==j && value<=0)) return 2;
      impact(i,s*r+j)=value;
      prior_diff=-0.5*(value*value-old_impact*old_impact)+(i==j ? log_step : 0);
    } else {
      double shift=step*normal();
      target.col(i).array()+=shift;
      alpha_new-=shift*L.col(i);
      prior_diff=-0.5*(alpha_new-alpha).dot(alpha_new+alpha)/25.0;
    }
    double cutoff=old_cost+prior_diff-std::log(R::runif(0,1));
    double cost, logdet;
    MatrixXd candidate;
    int status=invert(target,candidate,cutoff,cost,logdet);
    if(!status && cost<=cutoff) {
      U.swap(candidate); F.swap(target); alpha.swap(alpha_new);
      old_cost=cost;
      return 0;
    }
    a(i,q)=old_a; b(i,q)=old_b; c(i,q)=old_c; impact(i,s*r+j)=old_impact;
    return status ? status : 1;
  }

  // Change units of one latent half-innovation, compensating its impact and all
  // lag amplitudes. Centered half-normal regressors induce a constant shift which
  // alpha absorbs. The Jacobian counts all latent dates, including presample dates.
  int scale_move(double step) {
    int j=pick(r), s=pick(S), q=s*J+j+1, col=s*r+j;
    double log_k=step*normal(), k=std::exp(log_k), inverse=std::exp(-log_k);
    if(!std::isfinite(k) || !std::isfinite(inverse) || k==0 || inverse==0) return 2;
    double ss=0;
    int count=0;
    auto selected=[&](double u){ return S==1 || ((u>=0)==(s==0)); };
    for(int t=0;t<n+H;++t) if(selected(U(t,j))) { ++count; ss+=U(t,j)*U(t,j); }
    double response_ss=a.col(q).squaredNorm()+impact.col(col).squaredNorm();
    VectorXd shift=VectorXd::Zero(r);
    if(S==2) {
      shift=impact.col(col);
      for(int i=0;i<r;++i) for(int h=1;h<=H;++h)
        shift[i]+=a(i,q)*gaussian(h,b(i,q),c(i,q));
      shift*=(s==0 ? -half_mean : half_mean)*(inverse-1.0);
    }
    VectorXd alpha_new=alpha-L*shift;
    int coefficients=r+(r-j);
    double ratio=(count-coefficients)*log_k-0.5*(std::expm1(2*log_k)*ss+
                 std::expm1(-2*log_k)*response_ss+(alpha_new-alpha).dot(alpha_new+alpha)/25.0);
    if(std::log(R::runif(0,1))>=ratio || !std::isfinite(ratio)) return 1;
    for(int t=0;t<n+H;++t) if(selected(U(t,j))) U(t,j)*=k;
    a.col(q)*=inverse; impact.col(col)*=inverse;
    alpha.swap(alpha_new); F.rowwise()+=shift.transpose();
    return 0;
  }

  void interweave(int iteration,int warmup) {
    double cost=innovation_cost();
    for(int kind=0;kind<5;++kind) {
      // Displacement scale reflects information from n retained dates. Shape
      // coordinates multiply center_sd / width_log_sd inside fixed_path_move.
      double step=weave_scale[kind]/std::sqrt(static_cast<double>(n));
      int status=kind==4 ? scale_move(step*2) : fixed_path_move(kind,step,cost);
      if(iteration>warmup) {
        weave_stats(kind,0)++;
        weave_stats(kind,1+status)++;
      } else {
        weave_window(kind,0)++;
        weave_window(kind,1)+=(status==0);
        if(iteration%25==0) {
          double gain=std::min(1.0,2.0/std::sqrt(iteration/25.0));
          weave_scale[kind]=std::max(0.001,std::min(12.0,weave_scale[kind]*
                  std::exp(gain*(weave_window(kind,1)/weave_window(kind,0)-0.32))));
          weave_window.row(kind).setZero();
        }
      }
    }
  }

  void initialize() {
    L.topRows(r).setIdentity();
    alpha = Y.colwise().mean().transpose();
    variance.resize(p);
    for(int i=0;i<p;++i)
      variance[i]=std::max(0.05,0.4*(Y.col(i).array()-alpha[i]).square().mean());
    U.resize(n+H,r);
    for(int j=0;j<r;++j) for(int t=0;t<n+H;++t)
      U(t,j)=t<H ? normal() : 0.6*(Y(t-H,j)-alpha[j])/std::sqrt(variance[j]/0.4)+0.35*normal();
    a.resize(r,J*S); b.resize(r,J*S); c.resize(r,J*S);
    impact=MatrixXd::Zero(r,r*S);
    for(int s=0;s<S;++s) for(int j=0;j<J;++j) for(int i=0;i<r;++i) {
      int q=s*J+j;
      a(i,q)=0.15*normal();
      b(i,q)=H*0.5+0.45*center_sd*normal();
      c(i,q)=std::exp(log_width_mean+0.35*normal());
      if(j>0 && i>=j-1)
        impact(i,s*r+j-1)= i==j-1 ? std::sqrt(variance[i])*std::exp(0.15*normal()) : 0.1*normal();
    }
  }

  static double gaussian(double h,double center,double width) {
    double x=(h-center)/width;
    return std::exp(-0.5*x*x);
  }
  void make_inputs() {
    X.resize(S*J);
    for(int s=0;s<S;++s) {
      if(S==1) X[s*J]=Z;
      else if(s==0) X[s*J]=Z.cwiseMax(0.0);
      else X[s*J]=Z.cwiseMin(0.0);
      for(int j=1;j<J;++j) X[s*J+j].resize(n,H+1);
    }
    latent_inputs();
  }
  void latent_inputs() {
    for(int j=1;j<J;++j) for(int s=0;s<S;++s) {
      VectorXd innovation=U.col(j-1);
      if(S==2) {
        if(s==0) innovation=(innovation.cwiseMax(0.0).array()-half_mean).matrix();
        else innovation=(innovation.cwiseMin(0.0).array()+half_mean).matrix();
      }
      for(int h=0;h<=H;++h) X[s*J+j].col(h)=innovation.segment(H-h,n);
    }
  }
  VectorXd filtered(int j,int s,double center,double width) const {
    const int start=j==0 ? 0 : 1;
    VectorXd weights(H+1-start);
    for(int h=start;h<=H;++h) weights[h-start]=gaussian(h,center,width);
    return X[s*J+j].rightCols(H+1-start)*weights;
  }
  void refresh_scores() {
    const MatrixXd weighted=variance.cwiseInverse().asDiagonal()*L;
    W.noalias()=L.transpose()*weighted;
    score.noalias()=((Y-F*L.transpose()).rowwise()-alpha.transpose())*weighted;
  }

  void measurement() {
    MatrixXd design(n,r+1);
    design.col(0).setOnes();
    design.rightCols(r)=F;
    const MatrixXd cross=design.transpose()*design;
    for(int i=0;i<p;++i) {
      if(i<r) {
        double prec=n/variance[i]+0.04;
        alpha[i]=(Y.col(i)-F.col(i)).sum()/(variance[i]*prec)+normal()/std::sqrt(prec);
      } else {
        MatrixXd precision=cross/variance[i];
        precision.diagonal().array()+=1.0;
        precision(0,0)-=0.96;
        Eigen::LLT<MatrixXd> ch(precision);
        if(ch.info()!=Eigen::Success) Rcpp::stop("Nonpositive loading precision.");
        VectorXd z(r+1);
        for(int j=0;j<=r;++j) z[j]=normal();
        VectorXd coef=ch.solve(design.transpose()*Y.col(i)/variance[i])+ch.matrixU().solve(z);
        alpha[i]=coef[0];
        L.row(i)=coef.tail(r).transpose();
      }
      double ss=((Y.col(i)-F*L.row(i).transpose()).array()-alpha[i]).square().sum();
      variance[i]=1.0/R::rgamma(3.0+0.5*n,1.0/(2.0+0.5*ss));
    }
  }

  void apply_factor_change(int i, const VectorXd& delta) {
    F.col(i)+=delta;
    score.noalias()-=delta*W.row(i);
  }
  template<typename Derived>
  void update_coefficient(int i, const Eigen::MatrixBase<Derived>& x, double& old, bool positive) {
    double design_prec=W(i,i)*x.squaredNorm();
    double prec=1.0+design_prec;
    double mean=(score.col(i).dot(x)+design_prec*old)/prec;
    double sd=1.0/std::sqrt(prec);
    double value=positive ? positive_normal(mean,sd) : mean+sd*normal();
    apply_factor_change(i,(value-old)*x);
    old=value;
  }

  // g_s(:,h) maps a unit signed innovation into the factor coordinates at horizon h.
  // Cache the metric inner products needed for each overlapping latent-date update.
  void prepare_filter(int j) {
    for(int s=0;s<2;++s) {
      int sign=S==1 ? 0 : s;
      int q=sign*J+j+1;
      g[s].resize(r,H+1);
      g[s].col(0)=impact.col(sign*r+j);
      for(int h=1;h<=H;++h) for(int i=0;i<r;++i)
        g[s](i,h)=a(i,q)*gaussian(h,b(i,q),c(i,q));
      Wg[s].noalias()=W*g[s];
    }
    for(int s=0;s<2;++s) for(int v=0;v<2;++v)
      inner[s][v]=(g[s].array()*Wg[v].array()).colwise().sum().transpose();
  }
  Conditional site(int date,int j) const {
    Conditional cond;
    double old=U(date,j);
    int old_sign=old>=0 ? 0 : 1;
    const int h0=std::max(0,H-date), h1=std::min(H,H+n-1-date);
    for(int h=h0;h<=h1;++h) {
      int t=date-H+h;
      for(int s=0;s<S;++s) {
        cond.A[s]+=inner[s][s][h];
        cond.B[s]+=score.row(t).dot(g[s].col(h))+old*inner[s][old_sign][h];
      }
    }
    if(S==1) {cond.A[1]=cond.A[0]; cond.B[1]=cond.B[0];}
    return cond;
  }
  void update_shocks(int iteration) {
    for(int j=0;j<r;++j) {
      prepare_filter(j);
      for(int k=0;k<n+H;++k) {
        // Reverse the sweep on alternating iterations to allow information to propagate both ways.
        int date=iteration%2 ? k : n+H-1-k;
        double old=U(date,j);
        int os=old>=0 ? 0 : 1;
        double next=site(date,j).draw(S==1);
        int ns=next>=0 ? 0 : 1;
        const int h0=std::max(0,H-date), h1=std::min(H,H+n-1-date);
        for(int h=h0;h<=h1;++h) {
          int t=date-H+h;
          for(int i=0;i<r;++i) {
            F(t,i)+=g[ns](i,h)*next-g[os](i,h)*old;
            score(t,i)-=Wg[ns](i,h)*next-Wg[os](i,h)*old;
          }
        }
        U(date,j)=next;
      }
    }
  }
};

List statistics(const Conditional& cond) {
  return List::create(Rcpp::_["precision"]=NumericVector::create(cond.A[0],cond.A[1]),
                      Rcpp::_["linear"]=NumericVector::create(cond.B[0],cond.B[1]),
                      Rcpp::_["prob_positive"]=cond.positive_probability());
}
} // namespace

// [[Rcpp::export]]
Rcpp::List fair_factor_site_cpp(Rcpp::NumericVector precision, Rcpp::NumericVector linear) {
  if(precision.size()!=2 || linear.size()!=2) Rcpp::stop("Expected positive and negative branches.");
  Conditional cond;
  for(int s=0;s<2;++s) {
    if(!std::isfinite(precision[s]) || precision[s]<=0 || !std::isfinite(linear[s]))
      Rcpp::stop("Invalid site statistics.");
    cond.A[s]=precision[s]; cond.B[s]=linear[s];
  }
  return statistics(cond);
}

// [[Rcpp::export]]
Rcpp::List fair_factor_conditional_cpp(Rcpp::NumericMatrix Y, Rcpp::NumericMatrix Zlags,
                                       Rcpp::List state, bool symmetric, int date, int shock) {
  FactorChain model(Rcpp::as<MatrixXd>(Y),Rcpp::as<MatrixXd>(Zlags),
                    Rcpp::as<MatrixXd>(state["loadings"]),Zlags.ncol()-1,symmetric,state);
  return statistics(model.inspect(date,shock));
}

// [[Rcpp::export]]
Rcpp::List fair_factor_invert_cpp(Rcpp::NumericMatrix Y, Rcpp::NumericMatrix Zlags,
                                  Rcpp::List state, Rcpp::NumericMatrix factors, bool symmetric) {
  FactorChain model(Rcpp::as<MatrixXd>(Y),Rcpp::as<MatrixXd>(Zlags),
                    Rcpp::as<MatrixXd>(state["loadings"]),Zlags.ncol()-1,symmetric,state);
  MatrixXd innovations;
  double cost,logdet;
  int status=model.invert(Rcpp::as<MatrixXd>(factors),innovations,
                          std::numeric_limits<double>::infinity(),cost,logdet);
  if(status) Rcpp::stop("Nonfinite innovation encountered during factor-path inversion.");
  return List::create(Rcpp::_["u"]=innovations,Rcpp::_["log_abs_det"]=logdet,
                      Rcpp::_["log_path_kernel"]=-cost);
}

// [[Rcpp::export]]
Rcpp::List fair_factor_chain_cpp(Rcpp::NumericMatrix Y, Rcpp::NumericMatrix Zlags,
                                 Rcpp::NumericMatrix Linit, int H, int iter, int warmup,
                                 int thin, bool symmetric, Rcpp::Nullable<Rcpp::List> initial=R_NilValue,
                                 bool save_states=true) {
  if(iter<0 || warmup<0 || warmup>iter || thin<1) Rcpp::stop("Invalid Monte Carlo schedule.");
  const List supplied=initial.isNotNull() ? List(initial.get()) : List::create();
  FactorChain m(Rcpp::as<MatrixXd>(Y),Rcpp::as<MatrixXd>(Zlags),Rcpp::as<MatrixXd>(Linit),H,symmetric,supplied);
  const int saves=(iter-warmup)/thin;
  NumericVector alpha=draw_array({m.p},saves), variance=draw_array({m.p},saves);
  NumericVector loadings=draw_array({m.p,m.r},saves), impact=draw_array({m.r,m.r,m.S},saves);
  NumericVector a=draw_array({m.r,m.J,m.S},saves), b=draw_array({m.r,m.J,m.S},saves),
                c=draw_array({m.r,m.J,m.S},saves), u, factor;
  if(save_states) {
    u=draw_array({m.n+H,m.r},saves); factor=draw_array({m.n,m.r},saves);
  }
  for(int it=1;it<=iter;++it) {
    if((it-1)%8==0) Rcpp::checkUserInterrupt();
    m.sweep(it,warmup);
    if(it>warmup && (it-warmup)%thin==0) {
      int k=(it-warmup)/thin-1;
      save_slice(alpha,k,m.alpha); save_slice(variance,k,m.variance);
      save_slice(loadings,k,m.L); save_slice(impact,k,m.impact);
      save_slice(a,k,m.a); save_slice(b,k,m.b); save_slice(c,k,m.c);
      if(save_states) { save_slice(u,k,m.U); save_slice(factor,k,m.F); }
    }
  }
  List draws=List::create(Rcpp::_["alpha"]=alpha,Rcpp::_["variance"]=variance,
                          Rcpp::_["loadings"]=loadings,Rcpp::_["impact"]=impact,
                          Rcpp::_["a"]=a,Rcpp::_["b"]=b,Rcpp::_["c"]=c);
  if(save_states) { draws["u"]=u; draws["factor"]=factor; }
  MatrixXd rates = iter>warmup ? MatrixXd(m.accepted/(iter-warmup)) :
                                 MatrixXd::Constant(m.r,m.J*m.S,NA_REAL);
  m.weave_stats.col(4)=m.weave_scale;
  Rcpp::NumericMatrix weave=Rcpp::wrap(m.weave_stats);
  Rcpp::rownames(weave)=Rcpp::CharacterVector::create("amplitude","shape","impact","location","scale");
  Rcpp::colnames(weave)=Rcpp::CharacterVector::create("attempted","accepted","rejected","nonfinite","tuning");
  return List::create(Rcpp::_["draws"]=draws,Rcpp::_["final"]=m.state(),
                      Rcpp::_["final_factor"]=m.F,Rcpp::_["acceptance"]=packed(rates,{m.r,m.J,m.S}),
                      Rcpp::_["proposal_scale"]=packed(m.proposal,{m.r,m.J,m.S}),
                      Rcpp::_["interweaving"]=weave);
}
