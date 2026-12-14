// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <utility>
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
  NumericVector out(x.size());
  if (x.size()) std::copy_n(x.data(), x.size(), out.begin());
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
  if (!x.size()) return;
  std::copy(x.data(), x.data() + x.size(), out.begin() + static_cast<R_xlen_t>(draw) * x.size());
}

// Univariate slice update on an unconstrained coordinate. The random allocation
// of the finite stepping-out budget preserves the slice transition.
template<typename Density>
double slice_draw(double current, double width, Density log_density) {
  const double level = log_density(current) - R::rexp(1.0);
  if (!std::isfinite(level)) Rcpp::stop("Nonfinite current proxy log density.");
  double lo = current - width * R::runif(0,1), hi = lo + width;
  int left = static_cast<int>(R::runif(0,24));
  int right = 23 - left;
  while (left-- > 0 && log_density(lo) > level) lo -= width;
  while (right-- > 0 && log_density(hi) > level) hi += width;
  for (;;) {
    double candidate = R::runif(lo,hi);
    if (log_density(candidate) >= level) return candidate;
    if (candidate < current) lo = candidate; else hi = candidate;
  }
}

struct ProxyReadings {
  MatrixXd m, prior;
  VectorXd direction, fixed, target, mean, omega, rho, precision, linear;
  std::vector<std::vector<int>> present;

  ProxyReadings(const List& design, const List& state, int dates) {
    if (!design.size()) return;
    m = Rcpp::as<MatrixXd>(design["m"]);
    int k = m.cols();
    if (m.rows()!=dates || k<1 || k>2) Rcpp::stop("Expected one or two date-aligned proxies.");
    direction = read_vector(design,"direction",k);
    fixed = Rcpp::as<VectorXd>(design["reliability"]);
    prior = read_matrix(design,"reliability_prior",{k,2});
    if (fixed.size()!=k || (prior.array()<=0).any()) Rcpp::stop("Invalid reliability calibration.");
    present.resize(k);
    mean = VectorXd::Zero(k); omega = VectorXd::Ones(k); rho.resize(k);
    for (int j=0;j<k;++j) {
      if (std::abs(direction[j])!=1) Rcpp::stop("Expected proxy orientation of +1 or -1.");
      rho[j] = std::isnan(fixed[j]) ? prior(j,0)/(prior(j,0)+prior(j,1)) : fixed[j];
      for (int t=0;t<dates;++t) {
        if (std::isnan(m(t,j))) continue;
        if (!std::isfinite(m(t,j))) Rcpp::stop("Nonfinite proxy reading.");
        present[j].push_back(t);
      }
      if (present[j].empty()) Rcpp::stop("Each proxy requires observations.");
    }
    if (state.size()) {
      target = read_vector(state,"target",dates);
      mean = read_vector(state,"proxy_mean",k);
      omega = read_vector(state,"proxy_omega",k);
      rho = read_vector(state,"proxy_rho",k);
    }
    for (int j=0;j<k;++j)
      if (!(rho[j]>0 && rho[j]<1 && omega[j]>0) ||
          (!std::isnan(fixed[j]) && rho[j]!=fixed[j]))
        Rcpp::stop("Invalid initial proxy scale or reliability.");
    refresh();
    if (!state.size()) {
      target.resize(dates);
      for (int t=0;t<dates;++t)
        target[t] = linear[t]/(1+precision[t]) + normal()/std::sqrt(1+precision[t]);
    }
  }

  void refresh() {
    precision = VectorXd::Zero(m.rows());
    linear = VectorXd::Zero(m.rows());
    for (int j=0;j<m.cols();++j) {
      double loading = direction[j]*omega[j]*std::sqrt(rho[j]);
      double noise_var = omega[j]*omega[j]*(1-rho[j]);
      for (int t : present[j]) {
        precision[t] += loading*loading/noise_var;
        linear[t] += loading*(m(t,j)-mean[j])/noise_var;
      }
    }
  }

  void update() {
    for (int j=0;j<m.cols();++j) {
      const auto& dates = present[j];
      double count = dates.size(), ybar = 0, xbar = 0;
      for (int t : dates) { ybar += m(t,j); xbar += target[t]; }
      ybar /= count; xbar /= count;
      double slope = direction[j]*omega[j]*std::sqrt(rho[j]);
      double noise_var = omega[j]*omega[j]*(1-rho[j]);
      double location_var = noise_var/(count+0.25*noise_var);
      mean[j] = count*(ybar-slope*xbar)/(count+0.25*noise_var) + std::sqrt(location_var)*normal();

      // Orthogonal sums of squares make each slice evaluation independent of
      // series length and avoid subtraction of nearly equal sums at high reliability.
      double xx=0, xy=0, residual_ss=0;
      for (int t : dates) {
        double x = target[t]-xbar;
        xx += x*x; xy += x*(m(t,j)-ybar);
      }
      double ls = xx>0 ? xy/xx : 0;
      for (int t : dates) {
        double e = m(t,j)-ybar-ls*(target[t]-xbar);
        residual_ss += e*e;
      }
      auto log_likelihood = [&](double lw, double rel) {
        if (!(rel>0 && rel<1)) return -std::numeric_limits<double>::infinity();
        double w = std::exp(lw);
        double b = direction[j]*w*std::sqrt(rel);
        double residual = ybar-mean[j]-b*xbar, difference = ls-b;
        double ss = residual_ss + xx*difference*difference + count*residual*residual;
        double lp = -count*(lw + 0.5*std::log1p(-rel)) - 0.5*ss/(w*w*(1-rel));
        return std::isfinite(lp) ? lp : -std::numeric_limits<double>::infinity();
      };
      double lw = slice_draw(std::log(omega[j]),std::sqrt((1-rho[j])/count),[&](double x) {
        return log_likelihood(x,rho[j]) - 0.5*x*x;
      });
      omega[j] = std::exp(lw);
      if (std::isnan(fixed[j])) {
        double logit = std::log(rho[j])-std::log1p(-rho[j]);
        logit = slice_draw(logit,4.0/std::sqrt(count),[&](double x) {
          double rel = R::plogis(x,0,1,true,false);
          // The Beta density and the logit Jacobian give exponents a and b.
          return log_likelihood(lw,rel) + prior(j,0)*std::log(rel) +
                 prior(j,1)*std::log1p(-rel);
        });
        rho[j] = R::plogis(logit,0,1,true,false);
      }
    }
    refresh();
  }
};

#include "factorimpact.h"

class FactorChain {
public:
  const MatrixXd Y, Z;
  const int n, p, r, H, S;
  // m counts the background shocks. In a square model the target is
  // structural column zero and occupies one of the r columns.
  const bool square;
  const int m, J;
  const double center_sd, log_width_mean;
  // Only the measurement likelihood is raised to this power. In particular,
  // the innovation density and any proxy equations remain untempered.
  const double power;
  MatrixXd L, U, F, a, b, c, impact, proposal, accepted;
  MatrixXd target_impact;
  VectorXd alpha, variance;
  ProxyReadings proxy;
  ImpactPrior prior;
  DenseImpact dense;
  double impact_proposals=0, support_rejections=0, singular_rejections=0;
  double joint_proposals=0, joint_accepted=0, reflection_proposals=0, reflection_accepted=0;
  mutable double solve_failures=0;
  Eigen::Matrix<double,5,5> weave_stats = Eigen::Matrix<double,5,5>::Zero();
  Eigen::Matrix<double,5,1> weave_scale = Eigen::Matrix<double,5,1>::Ones();

  FactorChain(const MatrixXd& outcome, const MatrixXd& zlags, const MatrixXd& loadings,
              int horizon, bool symmetric, const List& state, const List& proxy_design = List::create(),
              const List& impact_spec = List::create(), double inverse_temperature=1.0)
    : Y(outcome), Z(zlags), n(Y.rows()), p(Y.cols()), r(loadings.cols()), H(horizon),
      S(symmetric ? 1 : 2),
      square(impact_spec.containsElementNamed("square") && Rcpp::as<bool>(impact_spec["square"])),
      m(r-square), J(m+1), center_sd(std::max(1.0,H / 3.0)),
      log_width_mean(std::log(std::max(1.0,H / 4.0))), power(inverse_temperature),
      L(loadings), proxy(proxy_design,state,n+H),
      prior(impact_spec,r,S,square) {
    if (!(power>=0 && power<=1)) Rcpp::stop("Invalid inverse temperature.");
    if (H < 1 || n < 1 || p < 1 || r < 1 || p < r || Z.rows()!=n || Z.cols()!=H+1 ||
        L.rows()!=p || !Y.allFinite() || !Z.allFinite() || !L.allFinite())
      Rcpp::stop("Invalid factor model dimensions or nonfinite inputs.");
    if (state.size()) {
      L = read_matrix(state, "loadings", {p,r});
      alpha = read_vector(state, "alpha", p);
      variance = read_vector(state, "variance", p);
      U = read_matrix(state, "u", {n+H,m});
      a = read_matrix(state, "a", {r,J,S});
      b = read_matrix(state, "b", {r,J,S});
      c = read_matrix(state, "c", {r,J,S});
      impact = read_matrix(state, "impact", {r,m,S});
      if (!prior.legacy()) target_impact=read_matrix(state,"target_impact",{r,S});
      if ((variance.array()<=0).any() || (c.array()<=0).any() ||
          !L.topRows(r).isApprox(MatrixXd::Identity(r,r),1e-12))
        Rcpp::stop("Invalid variance, width, or anchor block in initial state.");
      if (prior.legacy()) for(int s=0;s<S;++s) for(int j=0;j<r;++j) for(int i=0;i<=j;++i)
        if ((i==j && impact(i,s*r+j)<=0) || (i<j && impact(i,s*r+j)!=0))
          Rcpp::stop("Invalid lower triangular impact matrix in initial state.");
    } else {
      initialize();
    }
    if (!prior.legacy()) initialize_impacts(state.size()>0);
    proposal = MatrixXd::Constant(r, J*S, 0.32);
    accepted = MatrixXd::Zero(r,J*S);
    window = accepted;
    make_inputs();
    F = MatrixXd::Zero(n,r);
    for (int s=0;s<S;++s) for (int j=0;j<J;++j) for(int i=0;i<r;++i) {
      int q = j+s*J;
      F.col(i) += a(i,q) * filtered(j,s,b(i,q),c(i,q));
      if(j>0) F.col(i) += impact(i,s*m+j-1) * X[q].col(0);
      else if (!prior.legacy()) F.col(i) += target_impact(i,s)*X[q].col(0);
    }
    refresh_scores();
  }

  void sweep(int iteration, int warmup, bool joint_shock, bool joint_parameter,
             bool column_update, bool transport_update, bool elliptical=false, bool coupled=false) {
    measurement();
    if (joint_shock && S==1) set_observed_offset();
    refresh_scores();
    if (proxy.m.cols()) proxy.update();
    // Asymmetric windows supplement the exact one-site sign/magnitude draws.
    // In the symmetric model the complete conditional is Gaussian.
    if (!joint_shock || S==2) update_shocks(iteration);
    if (joint_shock) joint_shocks(iteration,warmup);
    latent_inputs();
    if (proxy.m.cols()) target_inputs();
    for (int s=0;s<S;++s) for (int j=0;j<J;++j) for (int i=0;i<r;++i) {
      const int q = s*J+j;
      if (!prior.legacy())
        draw_impact(i,j,s);
      else if (j>0 && i>=j-1)
        update_coefficient(i, X[q].col(0), impact(i,s*m+j-1), i==j-1);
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
    // Both signed designs and the residual scores are current here. Reflection
    // and interweaving below can change the innovations without rebuilding X.
    if (joint_parameter) joint_parameters(iteration,warmup,coupled);
    if (column_update) column_updates(iteration,warmup);
    if (transport_update) transport_updates(iteration,warmup);
    if (prior.dense()) {
      // Entrywise moves cannot change the common orientation if at least
      // one mixed determinant is unchanged. Both kernels preserve the target.
      const double move=R::runif(0,1);
      if (move<0.25) {
        if (elliptical) elliptical_impacts();
        else joint_background_move();
      }
      else if (move<0.5) reflect_background();
    }
    interweave(iteration,warmup);
  }

  List state() const {
    List out=List::create(Rcpp::_["alpha"]=alpha,Rcpp::_["variance"]=variance,
        Rcpp::_["loadings"]=L,Rcpp::_["u"]=U,Rcpp::_["a"]=packed(a,{r,J,S}),
        Rcpp::_["b"]=packed(b,{r,J,S}),Rcpp::_["c"]=packed(c,{r,J,S}),
        Rcpp::_["impact"]=packed(impact,{r,m,S}));
    if (!prior.legacy()) out["target_impact"]=packed(target_impact,{r,S});
    if (proxy.m.cols()) {
      out["target"]=proxy.target; out["proxy_mean"]=proxy.mean;
      out["proxy_omega"]=proxy.omega; out["proxy_rho"]=proxy.rho;
    }
    return out;
  }

  Conditional inspect(int date, int shock) {
    if (date<1 || date>n+H || shock<(proxy.m.cols() ? 0 : 1) || shock>m)
      Rcpp::stop("Invalid latent date or shock.");
    prepare_filter(shock-1);
    return site(date-1,shock-1);
  }

  // Transform a factor path to innovations holding the H presample shocks fixed.
  // cutoff bounds the negative log innovation density plus log impact determinant.
  // The early exit is exact because future squared innovations are nonnegative and
  // their log determinants have a known lower bound over all sign assignments.
  // In a fixed-path proposal the new shocks can be solved as increments
  // around U. The input then gives the change in factors still needed after
  // the proposed coefficients have already been evaluated at the current U.
  int invert(MatrixXd remainder, MatrixXd& recovered, double cutoff,
             double& cost, double& logdet, bool increments=false) const {
    if(remainder.rows()!=n || remainder.cols()!=r || !remainder.allFinite())
      Rcpp::stop("Invalid factor path in inversion.");
    if (square && increments) Rcpp::stop("Cannot conditionally invert a rectangular background block.");
    if (!square && !increments) for(int s=0;s<S;++s) for(int i=0;i<r;++i) {
      remainder.col(i) -= a(i,s*J)*filtered(0,s,b(i,s*J),c(i,s*J));
      if (!prior.legacy()) remainder.col(i) -= target_impact(i,s)*X[s*J].col(0);
    }
    std::vector<MatrixXd> paths(S*r);
    MatrixXd log_diag(r,S);
    for(int s=0;s<S;++s) for(int j=0;j<r;++j) {
      MatrixXd& path = paths[s*r+j];
      path.resize(r,H+1);
      const int shock=j+1-square;
      if (!shock) path.col(0)=target_impact.col(s);
      else path.col(0)=impact.col(s*m+shock-1);
      if (!prior.dense()) log_diag(j,s)=std::log(path(j,0));
      int q=s*J+shock;
      for(int h=1;h<=H;++h) for(int i=0;i<r;++i)
        path(i,h)=a(i,q)*gaussian(h,b(i,q),c(i,q));
      if(!increments && S==2 && shock) remainder.rowwise() += (s==0 ? half_mean : -half_mean)*path.rowwise().sum().transpose();
    }
    double min_det = prior.dense() ? dense.min_logdet : log_diag.rowwise().minCoeff().sum();
    recovered.resize(n+H,r);
    if (m) recovered.topRightCorner(H,m)=U.topRows(H);
    if (square) for (int t=0;t<H;++t)
      recovered(t,0)=proxy.m.cols() ? proxy.target[t] : Z(0,H-t);
    cost=0; logdet=0;
    VectorXd draw(r), change(r);
    auto branch = [&](double value) { return S==2 && value<0 ? 1 : 0; };
    for(int date=increments ? H : 0;date<n+H;++date) {
      int t=date-H;
      if(t>=0) {
        if (prior.dense()) {
          size_t mask=0;
          if (increments) {
            mask=dense.mask_for(U.row(date));
            change.noalias()=dense.branches[mask].inverse*remainder.row(t).transpose();
            draw=U.row(date).transpose()+change;
          }
          if (!increments || dense.mask_for(draw)!=mask) {
            // At a sign change, recover the levels from the new branch.
            if (increments) for (int j=0;j<r;++j)
              remainder.row(t)+=U(date,j)*impact.col(branch(U(date,j))*r+j).transpose();
            if (!dense.solve(remainder.row(t),draw,mask)) { ++solve_failures; return 2; }
            if (increments) change=draw-U.row(date).transpose();
          }
          recovered.row(date)=draw.transpose();
          logdet+=dense.branches[mask].logdet;
          cost+=0.5*draw.squaredNorm()+dense.branches[mask].logdet;
        } else if (!increments) for(int j=0;j<r;++j) {
          int s=branch(remainder(t,j));
          const MatrixXd& path=paths[s*r+j];
          double value=remainder(t,j)/path(j,0);
          recovered(date,j)=value;
          for(int i=j+1;i<r;++i) remainder(t,i)-=path(i,0)*value;
          cost+=0.5*value*value+log_diag(j,s);
          logdet+=log_diag(j,s);
        } else for(int j=0;j<r;++j) {
          const double old=U(date,j);
          const int origin=branch(old);
          const MatrixXd& from=paths[origin*r+j];
          change[j]=remainder(t,j)/from(j,0);
          double value=old+change[j];
          const int s=branch(value);
          const MatrixXd& path=paths[s*r+j];
          if (origin!=s) {
            value=(remainder(t,j)+from(j,0)*old)/path(j,0);
            change[j]=value-old;
          }
          recovered(date,j)=value;
          for(int i=j+1;i<r;++i)
            remainder(t,i)-=(origin==s ? path(i,0)*change[j] : path(i,0)*value-from(i,0)*old);
          cost+=0.5*value*value+log_diag(j,s);
          logdet+=log_diag(j,s);
        }
        if(!std::isfinite(cost)) return 2;
        if(cost+(n-t-1)*min_det>cutoff) return 1;
      }
      for(int j=0;j<r;++j) {
        const double value=recovered(date,j);
        const int s=branch(value), origin=increments ? branch(U(date,j)) : s;
        const MatrixXd& path=paths[s*r+j];
        const double delta=increments ? change[j] : value;
        int first=std::max(1,-t), last=std::min(H,n-1-t);
        for(int i=0;i<r;++i) for(int h=first;h<=last;++h) {
          if (origin==s) remainder(t+h,i)-=path(i,h)*delta;
          else remainder(t+h,i)-=path(i,h)*value-paths[origin*r+j](i,h)*U(date,j);
        }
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

  double& impact_value(int i,int j,int s) {
    return j==0 ? target_impact(i,s) : impact(i,s*m+j-1);
  }

  void initialize_impacts(bool restored) {
    if (!restored && !square) target_impact=MatrixXd::Zero(r,S);
    const bool specified=prior.initial.size()>0 && !restored;
    DenseImpact::Status status=DenseImpact::valid;
    const int attempts=(restored || specified || prior.coordinates.empty()) ? 1 : 256;
    for (int attempt=0;attempt<attempts;++attempt) {
      for (int s=0;s<S;++s) for (int j=0;j<J;++j) for (int i=0;i<r;++i) {
        const int k=i+r*(j+J*s), free=prior.index[k];
        double& value=impact_value(i,j,s);
        if (specified) value=prior.initial(k);
        if (!restored && !specified) {
          if (free<0) value=prior.fixed(k);
          else {
            // Start close to a diagonal matrix where possible. A constrained
            // dense design may require a different feasible starting point.
            if (attempt) value=prior.mean[free]+normal()/std::sqrt(prior.precision(free,free));
            else if (square ? i<j : (j==0 || i<j-1)) value=prior.mean[free]+0.05*normal();
            if (prior.sign(k)!=0) value=prior.sign(k)*std::max(1e-6,std::abs(value));
          }
        }
        if (!prior.allowed(k,value)) Rcpp::stop("Initial impact violates a fixed entry or sign.");
        if (free>=0) prior.deviation[free]=value-prior.mean[free];
      }
      if (!prior.dense()) return;
      status=build_branches(dense,impact,target_impact);
      if (status==DenseImpact::valid) return;
    }
    Rcpp::stop(status==DenseImpact::singular ?
      "Singular or numerically unresolved initial background impact branch. Supply admissible initial impacts." :
      "Mixed-column determinants have different signs in initial background impacts. Supply admissible initial impacts.");
  }

  // Include the target in every square-system determinant, even for a
  // directly observed history. Background columns follow it within each sign.
  DenseImpact::Status build_branches(DenseImpact& table, const MatrixXd& background,
                                     const MatrixXd& target) const {
    if (!square) return table.build(background,r,S);
    MatrixXd full(r,r*S);
    for (int s=0;s<S;++s) {
      full.col(s*r)=target.col(s);
      if (m) full.middleCols(s*r+1,m)=background.middleCols(s*m,m);
    }
    return table.build(full,r,S);
  }

  // Build before changing the live branch table. A rejected proposal leaves
  // all other cached factorizations and the chain state intact.
  bool candidate_branches(const MatrixXd& background, DenseImpact& candidate,
                          const MatrixXd* target=nullptr) {
    const auto result=build_branches(candidate,background,target ? *target : target_impact);
    if (result==DenseImpact::valid) return true;
    if (result==DenseImpact::singular) ++singular_rejections;
    else ++support_rejections;
    return false;
  }

  // Give every open admissible set of background matrices positive proposal
  // probability, including components separated by fixed or signed entries.
  void joint_background_move() {
    MatrixXd next=impact, next_target=target_impact, change=MatrixXd::Zero(n,r);
    VectorXd delta=VectorXd::Zero(prior.mean.size());
    bool free_column=false;
    for (int s=0;s<S;++s) for (int j=square ? 0 : 1;j<J;++j) {
      const int q=s*J+j, col=s*m+j-1;
      for (int i=0;i<r;++i) {
        const int k=i+r*q, free=prior.index[k];
        if (free<0) continue;
        free_column=true;
        delta[free]=normal()/std::sqrt(prior.precision(free,free));
        if (j) next(i,col)+=delta[free]; else next_target(i,s)+=delta[free];
      }
      if (j) change.noalias()+=X[q].col(0)*(next.col(col)-impact.col(col)).transpose();
      else change.noalias()+=X[q].col(0)*(next_target.col(s)-target_impact.col(s)).transpose();
    }
    if (!free_column) return;
    ++impact_proposals;
    ++joint_proposals;
    for (int s=0;s<S;++s) for (int j=square ? 0 : 1;j<J;++j) for (int i=0;i<r;++i)
      if (!prior.allowed(i+r*(s*J+j),j ? next(i,s*m+j-1) : next_target(i,s))) {
        ++support_rejections; return;
      }
    DenseImpact candidate;
    if (!candidate_branches(next,candidate,&next_target)) return;
    const MatrixXd metric=change*W;
    const double likelihood=(change.array()*(score-0.5*metric).array()).sum();
    const double ratio=likelihood-delta.dot(prior.precision*(prior.deviation+0.5*delta));
    if (!(std::log(R::runif(0,1))<ratio)) return;
    impact.swap(next);
    if (square) target_impact.swap(next_target);
    dense=std::move(candidate);
    prior.deviation+=delta;
    F+=change;
    score-=metric;
    ++joint_accepted;
  }

  // u_j -> -u_j exchanges its two half-shock kernels. The factor path and
  // the centered measurement fit are invariant. Fixed coordinates must map
  // to fixed coordinates for this involution to preserve the prior measure.
  void reflect_background() {
    if (!m) return;
    const int j=pick(m);
    MatrixXd next=impact;
    VectorXd delta=VectorXd::Zero(prior.mean.size());
    for (int s=0;s<S;++s) for (int i=0;i<r;++i) {
      const int k=i+r*(s*J+j+1), other=i+r*((S-1-s)*J+j+1);
      const int free=prior.index[k];
      if ((free<0)!=(prior.index[other]<0)) return;
      const double value=-impact(i,(S-1-s)*m+j);
      if (!prior.allowed(k,value)) return;
      next(i,s*m+j)=value;
      if (free>=0) delta[free]=value-impact(i,s*m+j);
    }
    ++impact_proposals;
    ++reflection_proposals;
    const double ratio=-delta.dot(prior.precision*(prior.deviation+0.5*delta));
    if (!(std::log(R::runif(0,1))<ratio)) return;
    DenseImpact candidate;
    if (!candidate_branches(next,candidate)) return;
    impact.swap(next);
    dense=std::move(candidate);
    prior.deviation+=delta;
    U.col(j)*=-1;
    const int q=j+1;
    if (S==2) {
      a.col(q).swap(a.col(J+q));
      b.col(q).swap(b.col(J+q));
      c.col(q).swap(c.col(J+q));
      a.col(J+q)*=-1;
    }
    a.col(q)*=-1;
    ++reflection_accepted;
  }

  void draw_impact(int i,int j,int s) {
    const int q=j+s*J, k=i+r*q, free=prior.index[k];
    if (free<0) return;
    ++impact_proposals;
    double& current=impact_value(i,j,s);
    const double old=current;
    const auto x=X[q].col(0);
    const double likelihood_prec=W(i,i)*x.squaredNorm();
    const double prec=likelihood_prec+prior.precision(free,free);
    const double center=old+(score.col(i).dot(x)-prior.prior_gradient(free))/prec;
    const double sd=1/std::sqrt(prec), direction=prior.sign(k);
    const double next=direction ? direction*positive_normal(direction*center,sd) : center+sd*normal();
    if (!prior.allowed(k,next)) { ++support_rejections; return; }
    current=next;
    if (prior.dense() && (square || j>0)) {
      DenseImpact candidate;
      // Draw once from the entrywise conditional. Keeping the old point on a
      // support rejection is a reversible restricted-conditional transition.
      if (!candidate_branches(impact,candidate)) { current=old; return; }
      dense=std::move(candidate);
    }
    prior.deviation[free]=next-prior.mean[free];
    apply_factor_change(i,(next-old)*x);
  }

  // At current innovations, a change to one impulse slope shifts only
  // the receiving factor. X can be stale for background shocks following
  // reflection or interweaving, so evaluate their histories from U.
  MatrixXd path_remainder(int i,int q,const VectorXd& delta) const {
    MatrixXd out=MatrixXd::Zero(n,r);
    if (q%J==0) out.col(i).noalias()=-X[q]*delta;
    else {
      const VectorXd history=latent_history(q%J-1,q/J);
      for (int h=0;h<=H;++h) if (delta[h]!=0)
        out.col(i)-=delta[h]*history.segment(H-h,n);
    }
    return out;
  }

  // Change a free impact while keeping the factor path fixed. The resulting
  // innovation density and inverse-map Jacobian enter the acceptance ratio.
  int fixed_impact_move(double step,double& old_cost) {
    if (prior.coordinates.empty()) return 1;
    ++impact_proposals;
    const int free=pick(prior.coordinates.size());
    const int k=prior.coordinates[free], i=k%r, j=(k/r)%J, s=k/(r*J);
    double& current=impact_value(i,j,s);
    const double old=current, change=step*normal();
    const bool signed_entry=prior.sign(k)!=0;
    const double next=signed_entry ? old*std::exp(change) : old+change;
    if (!prior.allowed(k,next)) { ++support_rejections; return 2; }
    const double ratio=prior.log_change(free,next-old)+(signed_entry ? change : 0);
    const bool refresh=prior.dense() && j>0;
    DenseImpact previous;
    current=next;
    if (refresh) {
      if (!candidate_branches(impact,previous)) { current=old; return 1; }
      std::swap(dense,previous);
    }
    const double cutoff=old_cost+ratio-std::log(R::runif(0,1));
    MatrixXd candidate;
    double cost,logdet;
    VectorXd delta=VectorXd::Zero(H+1);
    delta[0]=next-old;
    int status=invert(path_remainder(i,j+s*J,delta),candidate,cutoff,cost,logdet,true);
    if (!status && cost<=cutoff) {
      U.swap(candidate);
      prior.deviation[free]=next-prior.mean[free];
      old_cost=cost;
      return 0;
    }
    if (refresh) dense=std::move(previous);
    current=old;
    return status ? status : 1;
  }

  double innovation_cost() const {
    double cost=0.5*U.bottomRows(n).squaredNorm();
    if (prior.dense()) {
      for (int t=H;t<n+H;++t) cost+=dense.branches[dense.mask_for(U.row(t))].logdet;
      return cost;
    }
    for(int j=0;j<r;++j) {
      double lp=std::log(impact(j,j)), lm=std::log(impact(j,(S-1)*r+j));
      for(int t=H;t<n+H;++t) cost+=U(t,j)>=0 ? lp : lm;
    }
    return cost;
  }

  // Last coordinate in this representation changes F and alpha together to keep
  // the entire measurement fit fixed. Its additional translation has unit Jacobian.
  int fixed_path_move(int kind, double step, double& old_cost) {
    if (kind==2 && !prior.legacy()) return fixed_impact_move(step,old_cost);
    int i=pick(r), q=pick(J*S), j=pick(r), s=pick(S);
    if(kind==2) i=j+pick(r-j);
    const double old_a=a(i,q), old_b=b(i,q), old_c=c(i,q), old_impact=impact(i,s*r+j);
    double prior_diff=0;
    VectorXd alpha_new=alpha;
    MatrixXd target;
    double shift=0;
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
      shift=step*normal();
      alpha_new-=shift*L.col(i);
      prior_diff=-0.5*(alpha_new-alpha).dot(alpha_new+alpha)/25.0;
    }
    double cutoff=old_cost+prior_diff-std::log(R::runif(0,1));
    double cost, logdet;
    MatrixXd candidate;
    // Keep the historical path arithmetic for exact legacy replication.
    if (prior.legacy()) {
      target=F;
      if (kind==3) target.col(i).array()+=shift;
    } else if (kind==3) {
      target=MatrixXd::Zero(n,r);
      target.col(i).setConstant(shift);
    } else {
      VectorXd delta=VectorXd::Zero(H+1);
      for (int h=1;h<=H;++h) {
        const double g0=gaussian(h,old_b,old_c);
        delta[h]=kind==0 ? (a(i,q)-old_a)*g0 :
                          old_a*(gaussian(h,b(i,q),c(i,q))-g0);
      }
      target=path_remainder(i,q,delta);
    }
    int status=invert(std::move(target),candidate,cutoff,cost,logdet,!prior.legacy());
    if(!status && cost<=cutoff) {
      U.swap(candidate);
      if (kind==3) {
        F.col(i).array()+=shift;
        alpha.swap(alpha_new);
      }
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
    int j=pick(m), s=pick(S), q=s*J+j+1, col=s*m+j;
    double log_k=step*normal(), k=std::exp(log_k), inverse=std::exp(-log_k);
    if(!std::isfinite(k) || !std::isfinite(inverse) || k==0 || inverse==0) return 2;
    double ss=0;
    int count=0;
    auto selected=[&](double u){ return S==1 || ((u>=0)==(s==0)); };
    for(int t=0;t<n+H;++t) if(selected(U(t,j))) { ++count; ss+=U(t,j)*U(t,j); }
    double response_ss=a.col(q).squaredNorm()+impact.col(col).squaredNorm();
    int coefficients=r+(r-j);
    double impact_ratio=0;
    if (!prior.legacy()) {
      // A nonzero fixed entry fixes the units of this whole column. Exact
      // zero entries are invariant and contribute no Jacobian coordinate.
      int free_count=0;
      VectorXd delta=VectorXd::Zero(prior.mean.size());
      for (int i=0;i<r;++i) {
        const int free=prior.index[i+r*q];
        if (free<0) {
          if (impact(i,col)!=0) return 1;
        } else {
          ++free_count;
          delta[free]=(inverse-1)*impact(i,col);
        }
      }
      impact_ratio=-delta.dot(prior.precision*(prior.deviation+0.5*delta));
      coefficients=r+free_count;
      response_ss=a.col(q).squaredNorm();
    }
    VectorXd shift=VectorXd::Zero(r);
    if(S==2) {
      shift=impact.col(col);
      for(int i=0;i<r;++i) for(int h=1;h<=H;++h)
        shift[i]+=a(i,q)*gaussian(h,b(i,q),c(i,q));
      shift*=(s==0 ? -half_mean : half_mean)*(inverse-1.0);
    }
    VectorXd alpha_new=alpha-L*shift;
    double ratio=(count-coefficients)*log_k-0.5*(std::expm1(2*log_k)*ss+
                 std::expm1(-2*log_k)*response_ss+(alpha_new-alpha).dot(alpha_new+alpha)/25.0);
    ratio+=impact_ratio;
    if(std::log(R::runif(0,1))>=ratio || !std::isfinite(ratio)) return 1;
    if (prior.dense()) {
      DenseImpact candidate;
      const VectorXd old=impact.col(col);
      impact.col(col)*=inverse;
      ++impact_proposals;
      if (!candidate_branches(impact,candidate)) { impact.col(col)=old; return 1; }
      dense=std::move(candidate);
    } else impact.col(col)*=inverse;
    for(int t=0;t<n+H;++t) if(selected(U(t,j))) U(t,j)*=k;
    a.col(q)*=inverse;
    if (!prior.legacy()) for (int i=0;i<r;++i) {
      int free=prior.index[i+r*q];
      if (free>=0) prior.deviation[free]=impact(i,col)-prior.mean[free];
    }
    alpha.swap(alpha_new); F.rowwise()+=shift.transpose();
    return 0;
  }

  void interweave(int iteration,int warmup) {
    // With r-1 background columns there is no inverse conditional on
    // the target. Scaling a background shock still works without inversion.
    if (square && !m) return;
    double cost=square ? 0 : innovation_cost();
    for(int kind=square ? 4 : 0;kind<5;++kind) {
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
    U.resize(n+H,m);
    for(int j=0;j<m;++j) for(int t=0;t<n+H;++t)
      U(t,j)=t<H ? normal() : 0.6*(Y(t-H,j+square)-alpha[j+square])/std::sqrt(variance[j+square]/0.4)+0.35*normal();
    a.resize(r,J*S); b.resize(r,J*S); c.resize(r,J*S);
    impact=MatrixXd::Zero(r,m*S);
    if (square) target_impact=MatrixXd::Zero(r,S);
    for(int s=0;s<S;++s) for(int j=0;j<J;++j) for(int i=0;i<r;++i) {
      int q=s*J+j;
      a(i,q)=0.15*normal();
      b(i,q)=H*0.5+0.45*center_sd*normal();
      c(i,q)=std::exp(log_width_mean+0.35*normal());
      const int diagonal=j-1+square;
      if(diagonal>=0 && i>=diagonal)
        impact_value(i,j,s)= i==diagonal ? std::sqrt(variance[i])*std::exp(0.15*normal()) : 0.1*normal();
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
    if (proxy.m.cols()) target_inputs();
    latent_inputs();
  }
  // Preserve the original raw signed target channel and its intercept convention.
  void target_inputs() {
    for(int s=0;s<S;++s) {
      VectorXd path = proxy.target;
      if(S==2) {
        if(s==0) path=path.cwiseMax(0.0); else path=path.cwiseMin(0.0);
      }
      for(int h=0;h<=H;++h) X[s*J].col(h)=path.segment(H-h,n);
    }
  }
  VectorXd latent_history(int j,int s) const {
    VectorXd innovation=U.col(j);
    if(S==2) {
      if(s==0) innovation=(innovation.cwiseMax(0.0).array()-half_mean).matrix();
      else innovation=(innovation.cwiseMin(0.0).array()+half_mean).matrix();
    }
    return innovation;
  }
  void latent_inputs() {
    for(int j=1;j<J;++j) for(int s=0;s<S;++s) {
      const VectorXd innovation=latent_history(j-1,s);
      for(int h=0;h<=H;++h) X[s*J+j].col(h)=innovation.segment(H-h,n);
    }
  }
  VectorXd filtered(int j,int s,double center,double width) const {
    const int start=(j==0 && prior.legacy()) ? 0 : 1;
    VectorXd weights(H+1-start);
    for(int h=start;h<=H;++h) weights[h-start]=gaussian(h,center,width);
    return X[s*J+j].rightCols(H+1-start)*weights;
  }
  void refresh_scores() {
    const MatrixXd weighted=variance.cwiseInverse().asDiagonal()*L;
    W.noalias()=L.transpose()*weighted;
    score.noalias()=((Y-F*L.transpose()).rowwise()-alpha.transpose())*weighted;
    if (power!=1) { W*=power; score*=power; }
  }

  void measurement() {
    MatrixXd design(n,r+1);
    design.col(0).setOnes();
    design.rightCols(r)=F;
    const MatrixXd cross=design.transpose()*design;
    for(int i=0;i<p;++i) {
      if(i<r) {
        double prec=power*n/variance[i]+0.04;
        alpha[i]=power*(Y.col(i)-F.col(i)).sum()/(variance[i]*prec)+normal()/std::sqrt(prec);
      } else {
        MatrixXd precision=cross/variance[i];
        if (power!=1) precision*=power;
        precision.diagonal().array()+=1.0;
        precision(0,0)-=0.96;
        Eigen::LLT<MatrixXd> ch(precision);
        if(ch.info()!=Eigen::Success) Rcpp::stop("Nonpositive loading precision.");
        VectorXd z(r+1);
        for(int j=0;j<=r;++j) z[j]=normal();
        VectorXd rhs=design.transpose()*Y.col(i)/variance[i];
        if (power!=1) rhs*=power;
        VectorXd coef=ch.solve(rhs)+ch.matrixU().solve(z);
        alpha[i]=coef[0];
        L.row(i)=coef.tail(r).transpose();
      }
      double ss=((Y.col(i)-F*L.row(i).transpose()).array()-alpha[i]).square().sum();
      variance[i]=1.0/R::rgamma(3.0+0.5*power*n,1.0/(2.0+0.5*power*ss));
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
      if(j>=0) g[s].col(0)=impact.col(sign*m+j);
      else if (!prior.legacy()) g[s].col(0)=target_impact.col(sign);
      for(int h=(j<0 && prior.legacy()) ? 0 : 1;h<=H;++h) for(int i=0;i<r;++i)
        g[s](i,h)=a(i,q)*gaussian(h,b(i,q),c(i,q));
      Wg[s].noalias()=W*g[s];
    }
    for(int s=0;s<2;++s) for(int v=0;v<2;++v)
      inner[s][v]=(g[s].array()*Wg[v].array()).colwise().sum().transpose();
  }
  Conditional site(int date,int j) const {
    Conditional cond;
    double old=j<0 ? proxy.target[date] : U(date,j);
    int old_sign=old>=0 ? 0 : 1;
    const int h0=std::max(0,H-date), h1=std::min(H,H+n-1-date);
    for(int h=h0;h<=h1;++h) {
      int t=date-H+h;
      for(int s=0;s<S;++s) {
        cond.A[s]+=inner[s][s][h];
        cond.B[s]+=score.row(t).dot(g[s].col(h))+old*inner[s][old_sign][h];
      }
    }
    if(j<0) for(int s=0;s<S;++s) {
      cond.A[s]+=proxy.precision[date];
      cond.B[s]+=proxy.linear[date];
    }
    if(S==1) {cond.A[1]=cond.A[0]; cond.B[1]=cond.B[0];}
    return cond;
  }
  void update_shocks(int iteration) {
    for(int j=proxy.m.cols() ? -1 : 0;j<m;++j) {
      prepare_filter(j);
      for(int k=0;k<n+H;++k) {
        // Reverse the sweep on alternating iterations to allow information to propagate both ways.
        int date=iteration%2 ? k : n+H-1-k;
        double old=j<0 ? proxy.target[date] : U(date,j);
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
        if(j<0) proxy.target[date]=next; else U(date,j)=next;
      }
    }
  }
  // These methods share the chain's state and sufficient statistics.
  #include "factorshocks.h"
  #include "factorparameters.h"
  #include "factorblocks.h"
  #include "factorellipse.h"

  // Complete unpowered data log likelihood, including variance terms. Omit
  // only the state-independent Gaussian constant in swap differences.
  double measurement_loglik() const {
    double value=0;
    for (int i=0;i<p;++i) {
      const double ss=((Y.col(i)-F*L.row(i).transpose()).array()-alpha[i]).square().sum();
      value+=n*std::log(variance[i])+ss/variance[i];
    }
    if (!std::isfinite(value)) Rcpp::stop("Nonfinite tempering log likelihood.");
    return -0.5*value;
  }

  // Exchange complete states between sweeps. Tuning, counters and powers
  // stay with their slots. Rebuild the score in the destination metric.
  void exchange_state(FactorChain& other) {
    L.swap(other.L); U.swap(other.U); F.swap(other.F);
    alpha.swap(other.alpha); variance.swap(other.variance);
    a.swap(other.a); b.swap(other.b); c.swap(other.c);
    impact.swap(other.impact); target_impact.swap(other.target_impact);
    prior.deviation.swap(other.prior.deviation);
    std::swap(proxy,other.proxy);
    std::swap(dense,other.dense);
    // As after interweaving, latent X is rebuilt after the innovation sweep.
    // The observed target's design is constant.
    if (proxy.m.cols()) { target_inputs(); other.target_inputs(); }
    refresh_scores();
    other.refresh_scores();
  }

  List inspect_measurement() {
    const double ll=measurement_loglik();
    measurement();
    refresh_scores();
    return List::create(Rcpp::_["loglik"]=ll,Rcpp::_["final"]=state(),
                        Rcpp::_["factor"]=F,Rcpp::_["score"]=score,Rcpp::_["metric"]=W);
  }
};

#include "factortempering.h"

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
                                       Rcpp::List state, bool symmetric, int date, int shock,
                                       Rcpp::Nullable<Rcpp::List> proxy=R_NilValue,
                                       Rcpp::Nullable<Rcpp::List> impact_spec=R_NilValue) {
  FactorChain model(Rcpp::as<MatrixXd>(Y),Rcpp::as<MatrixXd>(Zlags),
                    Rcpp::as<MatrixXd>(state["loadings"]),Zlags.ncol()-1,symmetric,state,
                    proxy.isNotNull() ? List(proxy.get()) : List::create(),
                    impact_spec.isNotNull() ? List(impact_spec.get()) : List::create());
  return statistics(model.inspect(date,shock));
}

// [[Rcpp::export]]
Rcpp::List fair_factor_invert_cpp(Rcpp::NumericMatrix Y, Rcpp::NumericMatrix Zlags,
                                  Rcpp::List state, Rcpp::NumericMatrix factors, bool symmetric,
                                  Rcpp::Nullable<Rcpp::List> proxy=R_NilValue,
                                  Rcpp::Nullable<Rcpp::List> impact_spec=R_NilValue) {
  FactorChain model(Rcpp::as<MatrixXd>(Y),Rcpp::as<MatrixXd>(Zlags),
                    Rcpp::as<MatrixXd>(state["loadings"]),Zlags.ncol()-1,symmetric,state,
                    proxy.isNotNull() ? List(proxy.get()) : List::create(),
                    impact_spec.isNotNull() ? List(impact_spec.get()) : List::create());
  MatrixXd innovations;
  double cost,logdet;
  int status=model.invert(Rcpp::as<MatrixXd>(factors),innovations,
                          std::numeric_limits<double>::infinity(),cost,logdet);
  if(status) Rcpp::stop("Nonfinite innovation encountered during factor-path inversion.");
  return List::create(Rcpp::_["u"]=innovations,Rcpp::_["log_abs_det"]=logdet,
                      Rcpp::_["log_path_kernel"]=-cost);
}

// Deterministic fixed-state checks for the joint updates. Like the existing
// single-site and inverse checks, this is private to the R namespace.
// [[Rcpp::export]]
Rcpp::List fair_factor_joint_check_cpp(Rcpp::NumericMatrix Y, Rcpp::NumericMatrix Zlags,
                                       Rcpp::List state, bool symmetric, Rcpp::List request,
                                       Rcpp::Nullable<Rcpp::List> proxy=R_NilValue,
                                       Rcpp::Nullable<Rcpp::List> impact_spec=R_NilValue) {
  const double beta=request.containsElementNamed("power") ? Rcpp::as<double>(request["power"]) : 1;
  FactorChain model(Rcpp::as<MatrixXd>(Y),Rcpp::as<MatrixXd>(Zlags),
                    Rcpp::as<MatrixXd>(state["loadings"]),Zlags.ncol()-1,symmetric,state,
                    proxy.isNotNull() ? List(proxy.get()) : List::create(),
                    impact_spec.isNotNull() ? List(impact_spec.get()) : List::create(),beta);
  const std::string block=Rcpp::as<std::string>(request["block"]);
  if (block=="ellipse") return model.inspect_ellipse(request);
  if (block=="measurement") return model.inspect_measurement();
  if (block=="exchange") {
    const List hot=request["other"];
    const double beta2=Rcpp::as<double>(request["other_power"]);
    FactorChain other(model.Y,model.Z,model.L,model.H,symmetric,hot,
                      proxy.isNotNull() ? List(proxy.get()) : List::create(),
                      impact_spec.isNotNull() ? List(impact_spec.get()) : List::create(),beta2);
    const double ratio=FactorLadder::log_odds(beta,beta2,model.measurement_loglik(),other.measurement_loglik());
    if (Rcpp::as<double>(request["log_u"])<ratio) model.exchange_state(other);
    return List::create(Rcpp::_["ratio"]=ratio,Rcpp::_["first"]=model.state(),
                        Rcpp::_["second"]=other.state(),Rcpp::_["factor"]=model.F);
  }
  if (block=="shock") return model.inspect_shocks(request);
  if (block=="parameter") return model.inspect_parameters(request);
  if (block=="column") return model.inspect_column(request);
  if (block=="transport") return model.inspect_transport(request);
  Rcpp::stop("Unknown factor update block.");
}

// [[Rcpp::export]]
Rcpp::List fair_factor_chain_cpp(Rcpp::NumericMatrix Y, Rcpp::NumericMatrix Zlags,
                                 Rcpp::NumericMatrix Linit, int H, int iter, int warmup,
                                 int thin, bool symmetric, Rcpp::Nullable<Rcpp::List> initial=R_NilValue,
                                 bool save_states=true, Rcpp::Nullable<Rcpp::List> proxy=R_NilValue,
                                 Rcpp::Nullable<Rcpp::List> impact_spec=R_NilValue,
                                 bool joint_shock=false, bool joint_parameter=false,
                                 bool square=false, bool column_update=false, bool transport_update=false,
                                 bool elliptical=false, bool coupled=false,
                                 Rcpp::Nullable<Rcpp::NumericVector> inverse_temperatures=R_NilValue) {
  if(iter<0 || warmup<0 || warmup>iter || thin<1) Rcpp::stop("Invalid Monte Carlo schedule.");
  const List supplied=initial.isNotNull() ? List(initial.get()) : List::create();
  const VectorXd powers=checked_powers(inverse_temperatures.isNotNull() ?
    NumericVector(inverse_temperatures.get()) : NumericVector::create(1.0));
  FactorLadder ladder(Rcpp::as<MatrixXd>(Y),Rcpp::as<MatrixXd>(Zlags),Rcpp::as<MatrixXd>(Linit),H,symmetric,
                      supplied,proxy.isNotNull() ? List(proxy.get()) : List::create(),
                      impact_spec.isNotNull() ? List(impact_spec.get()) : List::create(),powers);
  FactorChain& m=ladder[0];
  if (m.square!=square) Rcpp::stop("Shock structure and impact specification disagree.");
  if (elliptical && !m.prior.dense()) Rcpp::stop("Elliptical impacts require a dense impact prior.");
  if (coupled && !joint_parameter) Rcpp::stop("Coupled proposals require joint parameter moves.");
  const int saves=(iter-warmup)/thin;
  int proxies=m.proxy.m.cols();
  NumericVector target,proxy_mean,proxy_omega,proxy_rho;
  if(proxies) {
    if(save_states) target=draw_array({m.n+H},saves);
    proxy_mean=draw_array({proxies},saves); proxy_omega=draw_array({proxies},saves);
    proxy_rho=draw_array({proxies},saves);
  }
  NumericVector alpha=draw_array({m.p},saves), variance=draw_array({m.p},saves);
  NumericVector loadings=draw_array({m.p,m.r},saves), impact=draw_array({m.r,m.m,m.S},saves);
  NumericVector target_impact;
  if (!m.prior.legacy()) target_impact=draw_array({m.r,m.S},saves);
  NumericVector a=draw_array({m.r,m.J,m.S},saves), b=draw_array({m.r,m.J,m.S},saves),
                c=draw_array({m.r,m.J,m.S},saves), u, factor;
  if(save_states) {
    u=draw_array({m.n+H,m.m},saves); factor=draw_array({m.n,m.r},saves);
  }
  for(int it=1;it<=iter;++it) {
    if((it-1)%8==0) Rcpp::checkUserInterrupt();
    ladder.advance(it,warmup,joint_shock,joint_parameter,column_update,transport_update,elliptical,coupled);
    if(it>warmup && (it-warmup)%thin==0) {
      int k=(it-warmup)/thin-1;
      save_slice(alpha,k,m.alpha); save_slice(variance,k,m.variance);
      save_slice(loadings,k,m.L); save_slice(impact,k,m.impact);
      if (!m.prior.legacy()) save_slice(target_impact,k,m.target_impact);
      save_slice(a,k,m.a); save_slice(b,k,m.b); save_slice(c,k,m.c);
      if(save_states) { save_slice(u,k,m.U); save_slice(factor,k,m.F); }
      if(proxies) {
        if(save_states) save_slice(target,k,m.proxy.target);
        save_slice(proxy_mean,k,m.proxy.mean); save_slice(proxy_omega,k,m.proxy.omega);
        save_slice(proxy_rho,k,m.proxy.rho);
      }
    }
  }
  List draws=List::create(Rcpp::_["alpha"]=alpha,Rcpp::_["variance"]=variance,
                          Rcpp::_["loadings"]=loadings,Rcpp::_["impact"]=impact,
                          Rcpp::_["a"]=a,Rcpp::_["b"]=b,Rcpp::_["c"]=c);
  if(save_states) { draws["u"]=u; draws["factor"]=factor; }
  if (!m.prior.legacy()) draws["target_impact"]=target_impact;
  if(proxies) {
    if(save_states) draws["target"]=target;
    draws["proxy_mean"]=proxy_mean; draws["proxy_omega"]=proxy_omega; draws["proxy_rho"]=proxy_rho;
  }
  MatrixXd rates = iter>warmup ? MatrixXd(m.accepted/(iter-warmup)) :
                                 MatrixXd::Constant(m.r,m.J*m.S,NA_REAL);
  m.weave_stats.col(4)=m.weave_scale;
  Rcpp::NumericMatrix weave=Rcpp::wrap(m.weave_stats);
  Rcpp::rownames(weave)=Rcpp::CharacterVector::create("amplitude","shape","impact","location","scale");
  Rcpp::colnames(weave)=Rcpp::CharacterVector::create("attempted","accepted","rejected","nonfinite","tuning");
  List result=List::create(Rcpp::_["draws"]=draws,Rcpp::_["final"]=m.state(),
                      Rcpp::_["final_factor"]=m.F,Rcpp::_["acceptance"]=packed(rates,{m.r,m.J,m.S}),
                      Rcpp::_["proposal_scale"]=packed(m.proposal,{m.r,m.J,m.S}),
                      Rcpp::_["interweaving"]=weave);
  if (joint_shock) result["shock_blocks"]=m.shock_stats();
  if (joint_parameter) result["parameter_blocks"]=m.parameter_stats();
  if (column_update) result["column_blocks"]=m.column_stats();
  if (transport_update) result["transport_blocks"]=m.transport_stats();
  if (elliptical) result["ellipse"]=m.ellipse_stats();
  if (powers.size()>1) result["tempering"]=ladder.stats();
  if (!m.prior.legacy()) result["impact_diagnostics"]=NumericVector::create(
    Rcpp::_["impact_proposals"]=m.impact_proposals, Rcpp::_["support_rejections"]=m.support_rejections,
    Rcpp::_["singular_rejections"]=m.singular_rejections, Rcpp::_["solve_failures"]=m.solve_failures,
    Rcpp::_["dense_branches"]=static_cast<double>(m.dense.branches.size()),
    Rcpp::_["joint_proposals"]=m.joint_proposals, Rcpp::_["joint_accepted"]=m.joint_accepted,
    Rcpp::_["reflection_proposals"]=m.reflection_proposals, Rcpp::_["reflection_accepted"]=m.reflection_accepted);
  return result;
}
