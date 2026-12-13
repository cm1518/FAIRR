// Internal impact prior and square background-shock inversion for factorfair.
// Included in factorfair.cpp's anonymous namespace after the Eigen/Rcpp aliases.
struct ImpactPrior {
  std::string mode;
  MatrixXd fixed, sign, initial, precision;
  VectorXd mean, deviation;
  std::vector<int> index, coordinates;

  ImpactPrior(const List& spec, int r, int S, bool square) :
    mode(spec.size() ? Rcpp::as<std::string>(spec["mode"]) : "legacy") {
    if (mode == "legacy") {
      if (square) Rcpp::stop("Square systems require separate impact coefficients.");
      return;
    }
    const int J=r+1-square;
    if (mode != "recursive" && mode != "dense") Rcpp::stop("Unknown impact mode.");
    fixed = Rcpp::as<MatrixXd>(spec["fixed"]);
    sign = Rcpp::as<MatrixXd>(spec["sign"]);
    if (fixed.rows()!=r || fixed.cols()!=J*S ||
        sign.rows()!=r || sign.cols()!=fixed.cols()) Rcpp::stop("Wrong impact specification dimensions.");
    index.resize(fixed.size(), -1);
    for (int k=0;k<fixed.size();++k) {
      double f=fixed(k), d=sign(k);
      if (!(d==-1 || d==0 || d==1) || std::isinf(f) ||
          (std::isfinite(f) && d && f*d<=0)) Rcpp::stop("Invalid fixed impact or sign.");
      int i=k%r, j=(k/r)%J-(square ? 0 : 1);
      if (mode=="recursive" && j>=0 &&
          ((i<j && f!=0) || (i==j && !(d==1 || f>0)))) {
        Rcpp::stop("Recursive impacts need upper zeros and positive diagonals.");
      }
      if (std::isnan(f)) {
        index[k]=coordinates.size();
        coordinates.push_back(k);
      }
    }
    int n=coordinates.size();
    mean=read_vector(spec,"mean",n);
    precision=Rcpp::as<MatrixXd>(spec["precision"]);
    if (precision.rows()!=n || precision.cols()!=n || !precision.allFinite() ||
        !precision.isApprox(precision.transpose()) ||
        (n && precision.llt().info()!=Eigen::Success)) Rcpp::stop("Invalid joint impact prior precision.");
    deviation=VectorXd::Zero(n);
    if (spec.containsElementNamed("initial") && !Rf_isNull(spec["initial"]))
      initial=read_matrix(spec,"initial",{r,J*S});
  }

  bool legacy() const { return mode=="legacy"; }
  bool dense() const { return mode=="dense"; }
  bool allowed(int k, double x) const {
    return std::isfinite(x) && (std::isnan(fixed(k)) || x==fixed(k)) &&
      (sign(k)==0 || sign(k)*x>0);
  }
  double prior_gradient(int free) const {
    return precision.col(free).dot(deviation);
  }
  double log_change(int free, double delta) const {
    return -delta*(prior_gradient(free)+0.5*precision(free,free)*delta);
  }
};

// Each distinct choice of sign-dependent columns defines a linear map on an
// orthant. Global uniqueness is equivalent to common, nonzero determinant
// orientation across all mixed-column matrices (the P-matrix condition).
struct DenseImpact {
  enum Status { valid, orientation, singular };
  struct Branch {
    MatrixXd inverse;
    double logdet;
  };
  std::vector<int> switching;
  std::vector<Branch> branches;
  double min_logdet=0;

  Status build(const MatrixXd& impacts, int r, int S) {
    switching.clear();
    branches.clear();
    for (int j=0;j<r && S==2;++j)
      if ((impacts.col(j).array()!=impacts.col(r+j).array()).any()) switching.push_back(j);
    if (switching.size()>=std::numeric_limits<size_t>::digits)
      Rcpp::stop("Too many dense sign branches to enumerate on this platform.");
    const size_t count=size_t(1)<<switching.size();
    int reference=0;
    min_logdet=std::numeric_limits<double>::infinity();
    for (size_t mask=0;mask<count;++mask) {
      if (mask && mask%1024==0) Rcpp::checkUserInterrupt();
      MatrixXd mat=impacts.leftCols(r);
      for (size_t b=0;b<switching.size();++b)
        if (mask & (size_t(1)<<b)) mat.col(switching[b])=impacts.col(r+switching[b]);
      Eigen::PartialPivLU<MatrixXd> lu(mat);
      const VectorXd pivots=lu.matrixLU().diagonal();
      if (!pivots.allFinite() || (pivots.array()==0).any()) return singular;
      int dir=lu.permutationP().determinant();
      if ((pivots.array()<0).count()%2) dir=-dir;
      if (mask && dir!=reference) return orientation;
      reference=dir;
      Branch branch{lu.inverse(),pivots.array().abs().log().sum()};
      // Relative reciprocal condition number. A plausible determinant alone
      // cannot certify that a numerical inverse recovers the branch reliably.
      double cond=mat.cwiseAbs().colwise().sum().maxCoeff()*
                  branch.inverse.cwiseAbs().colwise().sum().maxCoeff();
      if (!branch.inverse.allFinite() || !std::isfinite(cond) ||
          cond*std::numeric_limits<double>::epsilon()*r>=1.0) return singular;
      min_logdet=std::min(min_logdet,branch.logdet);
      branches.push_back(std::move(branch));
    }
    return valid;
  }

  template<typename Row>
  size_t mask_for(const Row& u) const {
    size_t mask=0;
    for (size_t b=0;b<switching.size();++b)
      if (u[switching[b]]<0) mask|=size_t(1)<<b;
    return mask;
  }

  // Accept a genuine sign-consistent branch first. Only if roundoff places
  // a shock infinitesimally across a shared face do we snap it to zero.
  template<typename Row>
  bool solve(const Row& residual, VectorXd& draw, size_t& mask) const {
    for (int pass=0;pass<2;++pass) {
      for (mask=0;mask<branches.size();++mask) {
        draw.noalias()=branches[mask].inverse*residual.transpose();
        if (!draw.allFinite()) continue;
        if (pass) {
          const double magnitude=residual.cwiseAbs().maxCoeff();
          for (int j:switching) {
            const double error=8*draw.size()*std::numeric_limits<double>::epsilon()*
              branches[mask].inverse.row(j).cwiseAbs().sum()*magnitude;
            if (std::abs(draw[j])<=error) draw[j]=0;
          }
        }
        if (mask_for(draw)==mask) return true;
      }
    }
    return false;
  }
};
