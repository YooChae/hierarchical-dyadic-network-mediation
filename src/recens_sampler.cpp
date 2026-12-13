// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace arma;
using namespace Rcpp;

inline double runif_closed(double a, double b){ if(a>=b) return a; return R::runif(a,b); }
inline double safe_pnorm(double x){ return R::pnorm(x, 0.0, 1.0, 1, 0); }
inline double safe_qnorm(double u){
  u = std::min(1.0-1e-16,std::max(1e-16,u));
  return R::qnorm(u, 0.0, 1.0, 1, 0);
}
inline double rtruncnorm(double mu,double sigma,double a,double b){
  double alpha=(a-mu)/sigma, beta=(b-mu)/sigma;
  double Fa=(std::isinf(a)&&a<0)?0.0:safe_pnorm(alpha);
  double Fb=(std::isinf(b)&&b>0)?1.0:safe_pnorm(beta);
  double u=runif_closed(std::min(Fa,Fb), std::max(Fa,Fb));
  return mu + sigma*safe_qnorm(u);
}
inline int y_to_idx4(int y_raw){ if(y_raw==-1) return 1; if(y_raw==0) return 2; if(y_raw==1) return 3; return 4; }
inline double inv_logit(double x){ return 1.0 / (1.0 + std::exp(-x)); }
inline double softplus(double x){
  if (x > 0.0) return x + std::log1p(std::exp(-x));
  return std::log1p(std::exp(x));
}

// Devroye alternating-series sampler for PG(1, z) (Polson, Scott and Windle, 2013).
// Follows the BayesLogit reference implementation in src/PolyaGamma.cpp.
// BayesLogit copyright Nicholas Polson, James Scott and Jesse Windle (2012–2019).
// Upstream GPL-3.0-or-later. https://github.com/jwindle/BayesLogit
const double PI2 = M_PI * M_PI;
const double PG_TRUNC = 0.64;
const double PG_TRUNC_RECIP = 1.0 / PG_TRUNC;

inline double pg_a_coef(const int n, const double x) {
  if (x <= 0.0) return 0.0;
  const double k = (static_cast<double>(n) + 0.5) * M_PI;
  if (x > PG_TRUNC) return k * std::exp(-0.5 * k * k * x);
  const double log_a = -1.5 * (std::log(0.5 * M_PI) + std::log(x)) +
    std::log(k) - 2.0 * std::pow(static_cast<double>(n) + 0.5, 2.0) / x;
  return std::exp(log_a);
}

inline double pg_logspace_add(const double x, const double y) {
  const double m = std::max(x, y);
  return m + std::log(std::exp(x - m) + std::exp(y - m));
}

inline double pg_mass_texpon(const double z) {
  const double fz = PI2 / 8.0 + 0.5 * z * z;
  const double b = std::sqrt(PG_TRUNC_RECIP) * (PG_TRUNC * z - 1.0);
  const double a = -std::sqrt(PG_TRUNC_RECIP) * (PG_TRUNC * z + 1.0);
  const double x0 = std::log(fz) + fz * PG_TRUNC;
  const double xb = x0 - z + R::pnorm(b, 0.0, 1.0, 1, 1);
  const double xa = x0 + z + R::pnorm(a, 0.0, 1.0, 1, 1);
  const double log_q_over_p = std::log(4.0 / M_PI) + pg_logspace_add(xb, xa);
  if (log_q_over_p > 0.0) {
    const double e = std::exp(-log_q_over_p);
    return e / (1.0 + e);
  }
  return 1.0 / (1.0 + std::exp(log_q_over_p));
}

inline double pg_rtigauss(const double z_in) {
  const double z = std::fabs(z_in);
  double x = PG_TRUNC + 1.0;
  if (PG_TRUNC_RECIP > z) {
    double alpha = 0.0;
    do {
      double e1 = R::rexp(1.0);
      double e2 = R::rexp(1.0);
      while (e1 * e1 > 2.0 * e2 / PG_TRUNC) {
        e1 = R::rexp(1.0);
        e2 = R::rexp(1.0);
      }
      x = PG_TRUNC / std::pow(1.0 + PG_TRUNC * e1, 2.0);
      alpha = std::exp(-0.5 * z * z * x);
    } while (R::runif(0.0, 1.0) > alpha);
  } else {
    const double mu = 1.0 / z;
    while (x > PG_TRUNC) {
      double y = R::rnorm(0.0, 1.0);
      y *= y;
      const double half_mu = 0.5 * mu;
      const double mu_y = mu * y;
      x = mu + half_mu * mu_y - half_mu * std::sqrt(4.0 * mu_y + mu_y * mu_y);
      if (R::runif(0.0, 1.0) > mu / (mu + x)) x = mu * mu / x;
    }
  }
  return x;
}

inline double rpg1_devroye(const double z_in) {
  const double z = std::fabs(z_in) * 0.5;
  const double fz = PI2 / 8.0 + 0.5 * z * z;
  while (true) {
    const double x = (R::runif(0.0, 1.0) < pg_mass_texpon(z)) ?
      PG_TRUNC + R::rexp(1.0) / fz : pg_rtigauss(z);
    double s = pg_a_coef(0, x);
    const double y = R::runif(0.0, 1.0) * s;
    int n = 0;
    while (true) {
      ++n;
      if (n % 2 == 1) {
        s -= pg_a_coef(n, x);
        if (y <= s) return 0.25 * x;
      } else {
        s += pg_a_coef(n, x);
        if (y > s) break;
      }
    }
  }
}

// Rotation-only Procrustes alignment.
// [[Rcpp::export]]
arma::mat proc_crr(const arma::mat& positions, const arma::mat& reference){
  if (arma::accu(reference % reference) < 1e-12) return positions;
  arma::mat cross_product = positions.t() * reference, left, right; arma::vec s;
  arma::svd(left, s, right, cross_product);
  return positions * (left * right.t());
}

// Log normal density via the Cholesky factor of Sigma.
inline double ldmvnorm(arma::vec x, arma::vec mu, arma::mat cov){
  arma::mat S = 0.5 * (cov+ cov.t());
  S.diag() += 1e-8;  // Ridge for the Cholesky factorization.
  arma::mat C = arma::chol(S);

  arma::vec d = x - mu;
  arma::vec z = arma::solve(arma::trimatl(C.t()), d);
  double logdet = 2.0 * arma::sum(arma::log(arma::diagvec(C)));

  return -0.5 * (x.n_elem * std::log(2.0 * M_PI) + logdet + arma::dot(z, z));
}

inline double mvgammafn(double a, int p){ double v=0.0; for(int i=1;i<=p;i++) v+=std::log(R::gammafn(a+(1.0-i)/2.0)); v+= (p*(p-1))/4.0*std::log(M_PI); return v; }
inline double ldinvwish(arma::mat x, arma::mat S0, double nu0){
  int p = x.n_rows; x.diag()+=1e-8;
  arma::mat Cx=arma::chol(x), Cs=arma::chol(S0);
  double logdetx = 2.0*arma::sum(arma::log(arma::diagvec(Cx)));
  double logdets0= 2.0*arma::sum(arma::log(arma::diagvec(Cs)));
  double t1=(nu0/2.0)*logdets0 - (nu0*p/2.0)*std::log(2.0) - mvgammafn(nu0/2.0,p);
  double t2=-(nu0+p+1.0)/2.0*logdetx;
  double t3=-0.5*arma::trace(S0*arma::inv_sympd(x));
  return t1+t2+t3;
}

// ============================================================
// Joint MCMC sampler
// ============================================================
// Undirected dyads use i < j and symmetric matrix storage.
// M_ij = alpha_k + delta_k A_ij + u_i' u_j + C_ij' beta + epsilon_ij.
// epsilon_ij ~ N(0, 1 / phi) and phi ~ Gamma(a_phi, b_phi).
// logit(pi_ij) = W_ij' gamma + b_pi,k.

// [[Rcpp::export]]
Rcpp::List HNetMedIntegrated(arma::field<mat> D,
                   arma::field<cube> C,
                   arma::field<mat> A_delta,
                   arma::field<mat> U, const int nrank,
                   arma::mat S0, const double nu0,
                   arma::vec mk_pr_mean, const double kappa0,
                   double phi,
                   const double a_phi,
                   const double b_phi,
                   const double tau_pr_a, const double tau_pr_b,
                   const double tau0,
                   const int niter, const int nburn, const int nthin, const int nprint,
                   arma::vec beta_pr_mean, arma::mat beta_pr_cov,
                   double delta_tau0,
                   double delta_pr_a, double delta_pr_b,
                   arma::field<cube> W,
                   arma::vec gamma_pr_mean, arma::mat gamma_pr_cov,
                   const double gamma_mh_sd,
                   arma::field<mat> outcome_Y,
                   arma::field<mat> outcome_A,
                   arma::field<cube> outcome_C,
                   arma::vec theta_pr_mean,
                   const double theta_kappa0,
                   arma::mat theta_S0,
                   const double theta_nu0,
                   Rcpp::Nullable<Rcpp::NumericVector> cutpoints_input = R_NilValue,
                   const bool save_raw_u = false,
                   const double sigma_pi_prior_scale = 0.0)
{
  if (!std::isfinite(sigma_pi_prior_scale) || sigma_pi_prior_scale < 0.0)
    Rcpp::stop("The classroom zero-inflation SD prior scale must be finite and nonnegative.");
  const bool zi_class = sigma_pi_prior_scale > 0.0;
  const int ngroup = D.size();
  const int Kcat   = 4;
  const int d_zero = 0;

  const int p = beta_pr_mean.n_elem;
  const int q = gamma_pr_mean.n_elem;
  const int pstar = theta_pr_mean.n_elem;
  const int cy = pstar - 3;
  if (pstar < 3) Rcpp::stop("theta_pr_mean must contain intercept, A, and M coefficients.");
  if ((int)outcome_Y.size() != ngroup || (int)outcome_A.size() != ngroup ||
      (int)outcome_C.size() != ngroup) {
    Rcpp::stop("Outcome fields must have the same number of classrooms as D.");
  }

  arma::field<umat> is_zero_obs(ngroup);
  arma::field<mat>  D_index(ngroup);
  for (int k=0;k<ngroup;k++){
    int n = D(k).n_rows;
    umat zero_mask(n,n,fill::zeros); mat ordinal_index(n,n,fill::zeros);
    for (int i=0;i<n;i++) for(int j=i+1;j<n;j++){
      int d_obs = (int)std::round(D(k)(i,j));
      zero_mask(i,j) = (d_obs==d_zero)?1u:0u; zero_mask(j,i)=zero_mask(i,j);
      ordinal_index(i,j)  = (double) y_to_idx4(d_obs);  ordinal_index(j,i)=ordinal_index(i,j);
    }
    is_zero_obs(k)=zero_mask; D_index(k)=ordinal_index;
  }

  arma::uvec group_perm(ngroup, fill::zeros);
  arma::field<mat> u = U, uu(ngroup);
  arma::field<mat> u_no_i(ngroup); arma::field<vec> M_partial_no_i(ngroup);
  arma::field<vec> m_k(ngroup); arma::field<mat> Sigma_k(ngroup);
  arma::field<mat> positions_reference(ngroup), positions_for_alignment(ngroup);
  arma::field<mat> u_raw_before_proc(ngroup);
  arma::field<mat> M(ngroup), M_partial(ngroup);
  arma::field<umat> outcome_mask(ngroup);
  arma::field<mat> outcome_omega(ngroup);

  // 1 / tau_alpha2 ~ Gamma(tau_pr_a, tau_pr_b), in shape-rate form.
  double tau_alpha2 = 1.0 / R::rgamma(tau_pr_a, 1.0 / tau_pr_b);
  double mu_alpha  = 0.0;
  arma::vec alpha(ngroup, fill::zeros);

  // delta_k ~ N(mu_delta, tau_delta2).
  // 1 / tau_delta2 ~ Gamma(delta_pr_a, delta_pr_b), in shape-rate form.
  double tau_delta2 = 1.0 / R::rgamma(delta_pr_a, 1.0 / delta_pr_b);
  double mu_delta = 0.0;
  arma::vec delta(ngroup, fill::zeros);

  // S_ij can be 1 only when D_ij = 0.
  arma::field<umat> S(ngroup);

  // Fixed standard-normal quartile thresholds for D.
  arma::vec cutpoints(Kcat+1, fill::zeros);
  cutpoints(0)   = -std::numeric_limits<double>::infinity();
  if (cutpoints_input.isNotNull()) {
    Rcpp::NumericVector finite_cutpoints(cutpoints_input);
    if (finite_cutpoints.size() != 3) Rcpp::stop("cutpoints_input must have length 3.");
    cutpoints(1) = finite_cutpoints[0];
    cutpoints(2) = finite_cutpoints[1];
    cutpoints(3) = finite_cutpoints[2];
    if (!(cutpoints(1) < cutpoints(2) && cutpoints(2) < cutpoints(3))) {
      Rcpp::stop("cutpoints_input must be strictly increasing.");
    }
  } else {
    cutpoints(1) = safe_qnorm(0.25);
    cutpoints(2) = safe_qnorm(0.50);
    cutpoints(3) = safe_qnorm(0.75);
  }
  cutpoints(4)   =  std::numeric_limits<double>::infinity();

  // beta ~ N(beta_pr_mean, beta_pr_cov).
  arma::vec beta = beta_pr_mean;
  arma::mat V0inv;
  if (p > 0) {
    V0inv = arma::inv_sympd(beta_pr_cov + 1e-8*arma::eye(p,p));
  } else {
    V0inv = arma::mat(0, 0);
  }

  // gamma ~ N(gamma_pr_mean, gamma_pr_cov).
  arma::vec gamma = gamma_pr_mean;
  arma::mat G0inv = arma::inv_sympd(gamma_pr_cov + 1e-8*arma::eye(q,q));

  // b_pi,k = sigma_pi * z_k, with z_k ~ N(0, 1).
  double sigma_pi = 0.5 * sigma_pi_prior_scale;
  arma::vec z_k(ngroup, fill::zeros);
  arma::vec b_pi(ngroup, fill::zeros);
  arma::ivec z_k_accept(ngroup, fill::zeros);
  int log_sigma_pi_accept = 0;
  arma::field<arma::vec> zi_base_eta(ngroup);
  arma::field<arma::uvec> zi_indicator(ngroup);

  arma::mat theta_k(ngroup, pstar, fill::zeros);
  arma::vec theta = theta_pr_mean;
  arma::mat Sigma_theta(pstar, pstar, fill::eye);

  const int nkeep = (niter - nburn) / nthin;
  arma::field<cube> samp_u(ngroup);
  arma::field<cube> samp_u_raw(ngroup);
  arma::field<cube> samp_Sigma_k(ngroup);
  arma::field<mat>  samp_m_k(ngroup);
  arma::mat samp_alpha(nkeep, ngroup, fill::zeros);
  arma::vec samp_tau_alpha2(nkeep, fill::zeros);
  arma::vec samp_mu_alpha(nkeep, fill::zeros);
  arma::mat samp_delta(nkeep, ngroup, fill::zeros);
  arma::vec samp_tau_delta2(nkeep, fill::zeros);
  arma::vec samp_mu_delta(nkeep, fill::zeros);
  arma::mat samp_cutpoints(nkeep, Kcat-1, fill::zeros);
  arma::vec samp_llh2(nburn, fill::zeros), samp_llh(nkeep, fill::zeros);
  arma::vec samp_llik(nkeep, fill::zeros);
  arma::mat samp_beta(nkeep, std::max(p, 1), fill::zeros);
  arma::mat samp_gamma(nkeep, q, fill::zeros);
  arma::mat samp_b_pi;
  arma::vec samp_sigma_pi;
  if (zi_class) {
    samp_b_pi.set_size(nkeep, ngroup);
    samp_sigma_pi.set_size(nkeep);
  }
  arma::mat samp_pi_k(nkeep, ngroup, arma::fill::zeros);
  arma::mat samp_pi_k_sd(nkeep, ngroup, arma::fill::zeros);
  arma::vec samp_phi(nkeep, fill::zeros);
  arma::mat samp_theta(nkeep, pstar, fill::zeros);
  arma::cube samp_Sigma_theta(nkeep, pstar, pstar, fill::zeros);
  arma::cube samp_theta_k(nkeep, ngroup, pstar, fill::zeros);

  arma::field<arma::mat>  mean_mu(ngroup);
  arma::field<arma::cube> mean_prob(ngroup);

  for (int k=0;k<ngroup;k++){
    int n = D(k).n_rows;
    uu(k) = u(k) * u(k).t();
    if (zi_class) {
      if (q < 1 || !arma::all(arma::vectorise(W(k).slice(0)) == 1.0))
        Rcpp::stop("The first zero-inflation design column must be the intercept.");
      const int pairs = n * (n - 1) / 2;
      zi_base_eta(k).set_size(pairs);
      zi_indicator(k).set_size(pairs);
    }

    u_no_i(k)        = arma::mat(n-1, nrank, fill::zeros);
    M_partial_no_i(k)  = arma::vec(n-1,  fill::zeros);
    positions_reference(k)            = arma::mat(n+1, nrank, fill::zeros);
    positions_for_alignment(k)         = positions_reference(k);
    u_raw_before_proc(k) = arma::mat(n, nrank, fill::zeros);

    umat S_k(n,n,fill::zeros);
    arma::mat M_class(n,n,fill::zeros);
    umat outcome_mask_k(n,n,fill::zeros);
    arma::mat outcome_omega_k(n,n,fill::zeros);
    if ((int)outcome_Y(k).n_rows != n || (int)outcome_Y(k).n_cols != n ||
        (int)outcome_A(k).n_rows != n || (int)outcome_A(k).n_cols != n ||
        (int)outcome_C(k).n_rows != n || (int)outcome_C(k).n_cols != n ||
        (int)outcome_C(k).n_slices != cy) {
      Rcpp::stop("Outcome dimensions do not match mediator D in group %d.", k + 1);
    }
    for (int i=0;i<n;i++) for(int j=i+1;j<n;j++){
      double xbij = delta(k) * A_delta(k)(i,j); for(int c=0;c<p;c++) xbij += beta(c) * C(k)(i,j,c);
      double mu_ij = alpha(k) + uu(k)(i,j) + xbij;

      double sigma = 1.0/std::sqrt(phi);
      int d_obs = (int)std::round(D(k)(i,j));
      double m_ij;
      int d_index = (int)std::round(D_index(k)(i,j));
      m_ij = rtruncnorm(mu_ij, sigma, cutpoints(d_index-1), cutpoints(d_index));

      M_class(i,j)=m_ij; M_class(j,i)=m_ij;
      if (std::isfinite(outcome_Y(k)(i,j)) && std::isfinite(outcome_A(k)(i,j))) {
        const double yy = outcome_Y(k)(i,j);
        if (!(yy == 0.0 || yy == 1.0)) {
          Rcpp::stop("Eligible outcomes must be binary.");
        }
        outcome_mask_k(i,j)=1u; outcome_mask_k(j,i)=1u;
      }
    }
    S(k)=S_k; M(k)=M_class; M_partial(k)=arma::mat(n,n,fill::zeros);
    outcome_mask(k)=outcome_mask_k;
    outcome_omega(k)=outcome_omega_k;

    samp_u(k)        = arma::cube(nkeep,n,nrank,fill::zeros);
    if (save_raw_u) samp_u_raw(k) = arma::cube(nkeep,n,nrank,fill::zeros);
    samp_Sigma_k(k) = arma::cube(nkeep,nrank,nrank,fill::zeros);
    samp_m_k(k)  = arma::mat(nkeep,nrank,fill::zeros);
    m_k(k)       = arma::vec(nrank,fill::zeros);
    Sigma_k(k)      = arma::eye(nrank,nrank);

    mean_mu(k)   = arma::mat(n, n, arma::fill::zeros);
    mean_prob(k) = arma::cube(n, n, Kcat, arma::fill::zeros);
  }

  int max_id=0, kept=0;
  int gamma_accept=0;
  Rprintf("Start sampling (logit-ZI, p=%d, q=%d, cutpoints fixed)\n", p, q);

  auto loglik_zi_class = [&](int k, double offset) {
    double log_likelihood = 0.0;
    for (arma::uword row = 0; row < zi_base_eta(k).n_elem; ++row) {
      const double eta = zi_base_eta(k)(row) + offset;
      log_likelihood -= softplus(zi_indicator(k)(row) ? -eta : eta);
    }
    return log_likelihood;
  };

  auto logpost_gamma = [&](const arma::vec& g)->double{
    double lp = ldmvnorm(g, gamma_pr_mean, gamma_pr_cov);
    for (int k=0;k<ngroup;k++){
      int n = D(k).n_rows;
      for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
        double eta = 0.0; for(int c=0;c<q;c++) eta += g(c) * W(k)(i,j,c);
        if (zi_class) {
          eta += b_pi(k);
          lp -= softplus(S(k)(i,j) ? -eta : eta);
        } else {
          const double pik = std::min(1.0-1e-12, std::max(1e-12, inv_logit(eta)));
          const double s = (double) S(k)(i,j);
          lp += s * std::log(pik) + (1.0 - s) * std::log(1.0 - pik);
        }
      }
    }
    return lp;
  };

  for (int t=0;t<niter;t++){
    // omega_ij | rest ~ PG(1, eta_ij) for outcome dyads.
    for (int k=0;k<ngroup;k++){
      int n = D(k).n_rows;
      for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
        if (!outcome_mask(k)(i,j)) continue;
        double eta_y = theta_k(k,0) + theta_k(k,1) * outcome_A(k)(i,j) +
          theta_k(k,2) * M(k)(i,j);
        for (int c=0;c<cy;c++) eta_y += theta_k(k,3+c) * outcome_C(k)(i,j,c);
        double omega = rpg1_devroye(eta_y);
        outcome_omega(k)(i,j)=omega;
        outcome_omega(k)(j,i)=omega;
      }
    }

    for (int k=0;k<ngroup;k++){
      int n = D(k).n_rows;
      for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
        double xbij = delta(k) * A_delta(k)(i,j); for(int c=0;c<p;c++) xbij += beta(c) * C(k)(i,j,c);
        double v = M(k)(i,j) - alpha(k) - xbij;
        M_partial(k)(i,j)=v; M_partial(k)(j,i)=v;
      }
    }

    group_perm = arma::randperm(ngroup);

    // Update latent network model -------------------------------
    for (int idx=0; idx<ngroup; idx++){
      int k = group_perm(idx);
      int n = D(k).n_rows;

      // Sigma_k | rest ~ IW(S0 + Sk, nu0 + n + 1).
      arma::vec current_m_k = m_k(k);
      arma::mat Sk(nrank,nrank,fill::zeros);
      for (int i=0;i<n;i++){
        arma::rowvec ui = u(k).row(i);
        Sk += (ui.t()-current_m_k)*(ui.t()-current_m_k).t();
      }
      Sk += kappa0 * (current_m_k - mk_pr_mean) * (current_m_k - mk_pr_mean).t();
      // The prior on m_k contributes one degree of freedom to this conditional.
      arma::mat class_cov = arma::iwishrnd(S0 + Sk, nu0 + n + 1);
      Sigma_k(k) = class_cov;

      // m_k | rest ~ N(mean_mu_k, cov_mu).
      arma::vec mean_mu_k = (sum(u(k),0).as_col() + kappa0*mk_pr_mean) / (n + kappa0);
      arma::mat cov_mu  = class_cov / (n + kappa0);
      arma::vec class_mean = arma::mvnrnd(mean_mu_k, cov_mu);
      m_k(k) = class_mean;

      // u_i | rest ~ N(mean_u, cov_u).
      arma::mat invSig = arma::inv_sympd(class_cov + 1e-8*arma::eye(nrank,nrank));
      for(int i=0;i<n;i++){
        int row=0;
        for(int q2=0;q2<n;q2++){
          if(q2==i) continue;
          M_partial_no_i(k)(row) = M_partial(k)(std::min(q2,i), std::max(q2,i));
          u_no_i(k).row(row)   = u(k).row(q2);
          row++;
        }
        arma::mat Kmat = phi * (u_no_i(k).t() * u_no_i(k)) + invSig; Kmat.diag()+=1e-8;
        arma::mat cov_u = arma::inv_sympd(Kmat);
        arma::vec rhs   = phi * (u_no_i(k).t() * M_partial_no_i(k)) + invSig * class_mean;
        arma::vec mean_u= cov_u * rhs;
        arma::vec draw  = arma::mvnrnd(mean_u, cov_u);
        u(k).row(i) = draw.t();
      }
      // Align positions after burn-in for posterior summaries.
      if (t < nburn){
        uu(k) = u(k)*u(k).t();
      } else {
        if (arma::accu(positions_reference(k) % positions_reference(k)) < 1e-12) positions_reference(k)=join_cols(u(k), m_k(k).t());
        if (save_raw_u) u_raw_before_proc(k) = u(k);
        positions_for_alignment(k)=join_cols(u(k), m_k(k).t());
        arma::mat cross_product_proc = positions_for_alignment(k).t() * positions_reference(k), U_proc, V_proc;
        arma::vec s_proc;
        arma::svd(U_proc, s_proc, V_proc, cross_product_proc);
        arma::mat R_proc = U_proc * V_proc.t();
        positions_for_alignment(k) = positions_for_alignment(k) * R_proc;
        u(k) = positions_for_alignment(k).rows(0, n-1);
        m_k(k) = positions_for_alignment(k).row(n).t();
        Sigma_k(k) = R_proc.t() * Sigma_k(k) * R_proc;
        Sigma_k(k) = 0.5 * (Sigma_k(k) + Sigma_k(k).t());
        uu(k) = u(k)*u(k).t();
      }
    }

    for (int k=0;k<ngroup;k++){
      int n = D(k).n_rows;
      for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
        double xbij = delta(k) * A_delta(k)(i,j); for(int c=0;c<p;c++) xbij += beta(c) * C(k)(i,j,c);
        double v = M(k)(i,j) - uu(k)(i,j) - alpha(k) - xbij;
        M_partial(k)(i,j)=v; M_partial(k)(j,i)=v;
      }
    }

    {
      double a_post = ngroup*0.5 + tau_pr_a;
      double b_post = 0.0;
      for(int k=0;k<ngroup;k++) b_post += std::pow(alpha(k)-mu_alpha,2.0);
      b_post = 0.5*b_post + tau_pr_b;
      tau_alpha2 = 1.0 / R::rgamma(a_post, 1.0 / b_post);
      double var_mu = 1.0 / ( (ngroup/tau_alpha2) + (1.0/(tau0*tau0)) );
      double mean_mu_a= var_mu * (arma::sum(alpha)/tau_alpha2);
      mu_alpha = R::rnorm(mean_mu_a, std::sqrt(var_mu));
    }

    // alpha_k | rest ~ N(mean_a, var_a).
    for (int k=0;k<ngroup;k++){
      int n = D(k).n_rows;
      double Npairs = n*(n-1.0)/2.0;
      double sum_res = 0.0;
      for (int i=0;i<n;i++) for (int j=i+1;j<n;j++){
        double xbij = delta(k) * A_delta(k)(i,j); for (int c=0;c<p;c++) xbij += beta(c) * C(k)(i,j,c);
        sum_res += (M(k)(i,j) - uu(k)(i,j) - xbij);
      }
      double var_a  = 1.0 / (phi*Npairs + 1.0/tau_alpha2);
      double mean_a = var_a * (phi*sum_res + mu_alpha/tau_alpha2);
      alpha(k) = R::rnorm(mean_a, std::sqrt(var_a));
    }

    {
      double a_post = ngroup*0.5 + delta_pr_a;
      double b_post = 0.0;
      for(int k=0;k<ngroup;k++) b_post += std::pow(delta(k)-mu_delta,2.0);
      b_post = 0.5*b_post + delta_pr_b;
      tau_delta2 = 1.0 / R::rgamma(a_post, 1.0 / b_post);
      double var_mu = 1.0 / ( (ngroup/tau_delta2) + (1.0/(delta_tau0*delta_tau0)) );
      double mean_mu_d = var_mu * (arma::sum(delta)/tau_delta2);
      mu_delta = R::rnorm(mean_mu_d, std::sqrt(var_mu));
    }

    // delta_k | rest ~ N(mean_d, var_d).
    for (int k=0;k<ngroup;k++){
      int n = D(k).n_rows;
      double AtA = 0.0;
      double Atr = 0.0;
      for (int i=0;i<n;i++) for (int j=i+1;j<n;j++){
        double xbij = 0.0; for (int c=0;c<p;c++) xbij += beta(c) * C(k)(i,j,c);
        double aij = A_delta(k)(i,j);
        double resid_no_delta = M(k)(i,j) - uu(k)(i,j) - alpha(k) - xbij;
        AtA += aij * aij;
        Atr += aij * resid_no_delta;
      }
      double var_d = 1.0 / (phi*AtA + 1.0/tau_delta2);
      double mean_d = var_d * (phi*Atr + mu_delta/tau_delta2);
      delta(k) = R::rnorm(mean_d, std::sqrt(var_d));
    }

    // beta | rest ~ N(mn, Vn).
    if (p > 0) {
      arma::mat XtX(p,p,fill::zeros);
      arma::vec Xtz(p,fill::zeros);
      for (int k=0;k<ngroup;k++){
        int n = D(k).n_rows;
        for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
          double m_without_covariates = M(k)(i,j) - alpha(k) - uu(k)(i,j) - delta(k) * A_delta(k)(i,j);
          arma::rowvec xij(p); for(int c=0;c<p;c++) xij(c) = C(k)(i,j,c);
          XtX += xij.t()*xij;
          Xtz += xij.t()*m_without_covariates;
        }
      }
      arma::mat Vn = arma::inv_sympd(phi*XtX + V0inv);
      arma::vec mn = Vn * (phi*Xtz + V0inv*beta_pr_mean);
      beta = arma::mvnrnd(mn, Vn);
    }

    // Update ordinal measurement and latent responses -----------
    for (int k=0;k<ngroup;k++){
      int n = D(k).n_rows;
      for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
        int d_obs = (int)std::round(D(k)(i,j));
        if (d_obs != 0){ S(k)(i,j)=0u; S(k)(j,i)=0u; continue; }

        double eta = 0.0; for(int c=0;c<q;c++) eta += gamma(c) * W(k)(i,j,c);
        if (zi_class) eta += b_pi(k);
        const double pik = zi_class ? inv_logit(eta) :
          std::min(1.0-1e-12, std::max(1e-12, inv_logit(eta)));

        // For D_ij = 0, S_ij = 1 outside the None interval and is Bernoulli(pi_ij) inside.
        unsigned int sdraw;
        if (M(k)(i,j) <= cutpoints(1) || M(k)(i,j) > cutpoints(2)) {
          sdraw = 1u;
        } else {
          sdraw = R::rbinom(1, pik) ? 1u : 0u;
        }
        S(k)(i,j)=sdraw; S(k)(j,i)=sdraw;
      }
    }

    // Outcome feedback adds omega_ij * theta_M,k^2 to the precision of M_ij.
    for (int k=0;k<ngroup;k++){
      int n = D(k).n_rows;
      for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
        double xbij = delta(k) * A_delta(k)(i,j); for(int c=0;c<p;c++) xbij += beta(c) * C(k)(i,j,c);
        double mu_ij = alpha(k) + uu(k)(i,j) + xbij;
        double cond_mean = mu_ij;
        double cond_var = 1.0 / phi;
        if (outcome_mask(k)(i,j)) {
          const double b_y = theta_k(k,2);
          double r_y = theta_k(k,0) + theta_k(k,1) * outcome_A(k)(i,j);
          for (int c=0;c<cy;c++) r_y += theta_k(k,3+c) * outcome_C(k)(i,j,c);
          const double omega = outcome_omega(k)(i,j);
          const double zeta = outcome_Y(k)(i,j) - 0.5;
          const double cond_precision = phi + omega * b_y * b_y;
          cond_var = 1.0 / cond_precision;
          cond_mean = cond_var * (phi * mu_ij + b_y * (zeta - omega * r_y));
        }
        // M_ij is truncated to the observed interval when S_ij = 0.
        double sigma = std::sqrt(cond_var);
        double m_ij;
        if (S(k)(i,j)) {
          m_ij = R::rnorm(cond_mean, sigma);
        } else {
          int d_index = (int)std::round(D_index(k)(i,j));
          m_ij = rtruncnorm(cond_mean, sigma, cutpoints(d_index-1), cutpoints(d_index));
        }
        M(k)(i,j)=m_ij; M(k)(j,i)=m_ij;
      }
    }

    // Update hierarchical outcome model ------------------------
    {
      arma::vec mean_theta_k = arma::mean(theta_k, 0).t();
      arma::mat cov_theta = Sigma_theta / (ngroup + theta_kappa0);
      arma::vec mean_theta =
        (ngroup * mean_theta_k + theta_kappa0 * theta_pr_mean) /
        (ngroup + theta_kappa0);
      theta = arma::mvnrnd(mean_theta, cov_theta);

      arma::mat S_theta = theta_S0;
      for (int k=0;k<ngroup;k++) {
        arma::vec diff = theta_k.row(k).t() - theta;
        S_theta += diff * diff.t();
      }
      arma::vec diff_center = theta - theta_pr_mean;
      S_theta += theta_kappa0 * diff_center * diff_center.t();
      Sigma_theta = arma::iwishrnd(S_theta, theta_nu0 + ngroup + 1);
      arma::mat theta_invSigma = arma::inv_sympd(
        Sigma_theta + 1e-8 * arma::eye(pstar, pstar)
      );

      for (int k=0;k<ngroup;k++) {
        int n = D(k).n_rows;
        arma::mat precision = theta_invSigma;
        arma::vec rhs = theta_invSigma * theta;
        for (int i=0;i<n;i++) for (int j=i+1;j<n;j++) {
          if (!outcome_mask(k)(i,j)) continue;
          arma::vec xstar(pstar, fill::zeros);
          xstar(0)=1.0;
          xstar(1)=outcome_A(k)(i,j);
          xstar(2)=M(k)(i,j);
          for (int c=0;c<cy;c++) xstar(3+c)=outcome_C(k)(i,j,c);
          precision += outcome_omega(k)(i,j) * (xstar * xstar.t());
          rhs += xstar * (outcome_Y(k)(i,j) - 0.5);
        }
        // theta_k | rest ~ N(post_mean, post_cov).
        arma::mat post_cov = arma::inv_sympd(
          precision + 1e-8 * arma::eye(pstar, pstar)
        );
        arma::vec post_mean = post_cov * rhs;
        theta_k.row(k)=arma::mvnrnd(post_mean, post_cov).t();
      }
    }

    // phi | rest is Gamma with a posterior rate from squared residuals.
    {
        double a_post = a_phi;
        double b_post = b_phi;

        for (int k = 0; k < ngroup; k++){
            int n = D(k).n_rows;
            for (int i = 0; i < n; i++) for (int j = i+1; j < n; j++){
                double xbij = delta(k) * A_delta(k)(i,j);
                for (int c = 0; c < p; c++) xbij += beta(c)*C(k)(i,j,c);
                double mu_ij = alpha(k) + uu(k)(i,j) + xbij;
                double resid = M(k)(i,j) - mu_ij;
                a_post += 0.5;
                b_post += 0.5 * resid * resid;
            }
        }
        phi = R::rgamma(a_post, 1.0 / b_post);
    }

    // gamma: random-walk MH.
    {
      arma::vec prop = gamma + gamma_mh_sd * arma::randn<arma::vec>(q);
      double lp_old = logpost_gamma(gamma);
      double lp_new = logpost_gamma(prop);
      double acc = std::exp(std::min(0.0, lp_new - lp_old));
      if (R::runif(0.0,1.0) < acc) {
        gamma = prop;
        gamma_accept++;
      }
    }

    if (zi_class) {
      // Update non-centered deviations and log(sigma_pi) at fixed gamma.
      for (int k = 0; k < ngroup; ++k) {
        const int n = D(k).n_rows;
        int row = 0;
        for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) {
          double eta = 0.0;
          for (int c = 0; c < q; ++c) eta += gamma(c) * W(k)(i,j,c);
          zi_base_eta(k)(row) = eta;
          zi_indicator(k)(row) = S(k)(i,j);
          ++row;
        }
      }

      double old_loglik = 0.0;
      for (int k = 0; k < ngroup; ++k) {
        // Use the logistic curvature bound to set the proposal scale.
        const double proposal_sd = 2.0 /
          std::sqrt(1.0 + 0.25 * zi_base_eta(k).n_elem * sigma_pi * sigma_pi);
        const double old_standard = z_k(k);
        const double proposed_standard = R::rnorm(old_standard, proposal_sd);
        const double loglik = loglik_zi_class(k, b_pi(k));
        const double proposed_loglik = loglik_zi_class(k, sigma_pi * proposed_standard);
        const double log_ratio = proposed_loglik - loglik -
          0.5 * (proposed_standard * proposed_standard - old_standard * old_standard);
        if (std::log(R::runif(0.0, 1.0)) < log_ratio) {
          z_k(k) = proposed_standard;
          ++z_k_accept(k);
          old_loglik += proposed_loglik;
        } else {
          old_loglik += loglik;
        }
      }

      const double log_sd = std::log(sigma_pi);
      const double proposed_log_sd = R::rnorm(log_sd, 0.25);
      const double proposed_sd = std::exp(proposed_log_sd);
      double proposed_loglik = 0.0;
      for (int k = 0; k < ngroup; ++k)
        proposed_loglik += loglik_zi_class(k, proposed_sd * z_k(k));
      // Include the log-scale Jacobian for the half-normal prior on sigma_pi.
      const double sd_log_ratio = proposed_loglik - old_loglik +
        R::dnorm(proposed_sd, 0.0, sigma_pi_prior_scale, 1) -
        R::dnorm(sigma_pi, 0.0, sigma_pi_prior_scale, 1) + proposed_log_sd - log_sd;
      if (std::log(R::runif(0.0, 1.0)) < sd_log_ratio) {
        sigma_pi = proposed_sd;
        ++log_sigma_pi_accept;
      }

      // Joint Gibbs shift preserves gamma[0] + b_pi,k for each classroom.
      const double shift_precision = ngroup + sigma_pi * sigma_pi * G0inv(0,0);
      const double shift_linear = arma::sum(z_k) -
        sigma_pi * arma::dot(G0inv.row(0), (gamma - gamma_pr_mean).t());
      const double shift = R::rnorm(shift_linear / shift_precision, 1.0 / std::sqrt(shift_precision));
      gamma(0) += sigma_pi * shift;
      z_k -= shift;
      b_pi = sigma_pi * z_k;
    }

    // Evaluate the log posterior and observed-data likelihood.
    double loglik   = 0.0;
    double logprior = 0.0;

    logprior += R::dnorm(mu_alpha, 0.0, tau0, 1);
    logprior += R::dgamma(1/tau_alpha2, tau_pr_a, 1.0/tau_pr_b, 1)
      - 2.0 * std::log(tau_alpha2);
    logprior += R::dnorm(mu_delta, 0.0, delta_tau0, 1);
    logprior += R::dgamma(1/tau_delta2, delta_pr_a, 1.0/delta_pr_b, 1)
      - 2.0 * std::log(tau_delta2);
    logprior += R::dgamma(phi, a_phi, 1.0/b_phi, 1);
    if (p > 0) {
      logprior += ldmvnorm(beta,  beta_pr_mean,  beta_pr_cov);
    }
    logprior += ldmvnorm(gamma, gamma_pr_mean, gamma_pr_cov);
    if (zi_class) {
      for (int k = 0; k < ngroup; ++k)
        logprior += R::dnorm(z_k(k), 0.0, 1.0, 1);
      logprior += std::log(2.0) + R::dnorm(sigma_pi, 0.0, sigma_pi_prior_scale, 1);
    }
    logprior += ldinvwish(Sigma_theta, theta_S0, theta_nu0);
    logprior += ldmvnorm(
      theta, theta_pr_mean, Sigma_theta / theta_kappa0
    );

    for(int k=0;k<ngroup;k++)
      logprior += R::dnorm(alpha(k), mu_alpha, std::sqrt(tau_alpha2), 1);
    for(int k=0;k<ngroup;k++)
      logprior += R::dnorm(delta(k), mu_delta, std::sqrt(tau_delta2), 1);
    for(int k=0;k<ngroup;k++)
      logprior += ldmvnorm(theta_k.row(k).t(), theta, Sigma_theta);

    for(int k=0;k<ngroup;k++){
      int n=D(k).n_rows;
      logprior += ldinvwish(Sigma_k(k), S0, nu0);
      logprior += ldmvnorm(m_k(k), mk_pr_mean, Sigma_k(k)/kappa0);
      for(int i=0;i<n;i++)
        logprior += ldmvnorm(u(k).row(i).t(), m_k(k), Sigma_k(k));

      for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
        double xbij = delta(k) * A_delta(k)(i,j); for(int c=0;c<p;c++) xbij += beta(c) * C(k)(i,j,c);
        double mu_ij = alpha(k) + uu(k)(i,j) + xbij;
        double sigma = 1.0/std::sqrt(phi);
        double eta = 0.0; for(int c=0;c<q;c++) eta += gamma(c) * W(k)(i,j,c);
        if (zi_class) eta += b_pi(k);
        double pik = std::min(1.0-1e-12, std::max(1e-12, inv_logit(eta)));

        // Integrate the likelihood of D_ij over S_ij and M_ij.
        int d_obs_llik = (int)std::round(D(k)(i,j));
        int d_index_llik = y_to_idx4(d_obs_llik);
        double Fa_dic = R::pnorm(cutpoints(d_index_llik-1), mu_ij, sigma, 1, 0);
        double Fb_dic = R::pnorm(cutpoints(d_index_llik),   mu_ij, sigma, 1, 0);
        double p_ord  = std::max(1e-300, Fb_dic - Fa_dic);

        double p_obs;
        if (d_obs_llik == 0) {
          p_obs = pik + (1.0 - pik) * p_ord;
        } else {
          p_obs = (1.0 - pik) * p_ord;
        }
        loglik += std::log(std::max(1e-300, p_obs));

        if (outcome_mask(k)(i,j)) {
          double eta_y = theta_k(k,0) + theta_k(k,1) * outcome_A(k)(i,j) +
            theta_k(k,2) * M(k)(i,j);
          for (int c=0;c<cy;c++) eta_y += theta_k(k,3+c) * outcome_C(k)(i,j,c);
          loglik += outcome_Y(k)(i,j) * eta_y - softplus(eta_y);
        }
      }
    }

    double llh = logprior + loglik;

    if (t < nburn){
      samp_llh2(t)=llh;
      if (t>0 && samp_llh2(max_id) <= llh){
        max_id=t;
        for(int k=0;k<ngroup;k++) positions_reference(k)=join_cols(u(k), m_k(k).t());
      }
    }

    if (t>=nburn && ((t-nburn)%nthin==0)){
      int row = kept++;
      samp_mu_alpha(row)=mu_alpha;
      samp_tau_alpha2(row)=tau_alpha2;
      samp_mu_delta(row)=mu_delta;
      samp_tau_delta2(row)=tau_delta2;
      if (p > 0) {
        samp_beta.row(row)  = beta.t();
      }
      samp_gamma.row(row) = gamma.t();
      if (zi_class) {
        samp_b_pi.row(row) = b_pi.t();
        samp_sigma_pi(row) = sigma_pi;
      }

      for(int k=0;k<ngroup;k++){
        int n=D(k).n_rows;
        samp_alpha(row,k)=alpha(k);
        samp_delta(row,k)=delta(k);
        for(int i=0;i<n;i++) for(int r=0;r<nrank;r++) samp_u(k)(row,i,r)=u(k)(i,r);
        if (save_raw_u) {
          for(int i=0;i<n;i++) for(int r=0;r<nrank;r++) samp_u_raw(k)(row,i,r)=u_raw_before_proc(k)(i,r);
        }
        for(int r=0;r<nrank;r++){
          samp_m_k(k)(row,r)=m_k(k)(r);
          for(int c=0;c<nrank;c++) samp_Sigma_k(k)(row,r,c)=Sigma_k(k)(r,c);
        }
      }
      samp_cutpoints(row,0) = cutpoints(1);
      samp_cutpoints(row,1) = cutpoints(2);
      samp_cutpoints(row,2) = cutpoints(3);
      samp_llh(row)=llh;
      samp_llik(row)=loglik;
      samp_phi(row)  = phi;
      samp_theta.row(row) = theta.t();
      for (int a=0;a<pstar;a++) {
        for (int b=0;b<pstar;b++) samp_Sigma_theta(row,a,b)=Sigma_theta(a,b);
        for (int k=0;k<ngroup;k++) samp_theta_k(row,k,a)=theta_k(k,a);
      }

      for (int k = 0; k < ngroup; k++) {
        int n = D(k).n_rows;
        double sigma = 1.0 / std::sqrt(phi);
        for (int i = 0; i < n; i++) for (int j = i+1; j < n; j++) {
          double xbij = delta(k) * A_delta(k)(i,j); for(int c=0;c<p;c++) xbij += beta(c) * C(k)(i,j,c);
          double muij = alpha(k) + uu(k)(i,j) + xbij;

          double &m = mean_mu(k)(i,j);
          m += (muij - m) / (double)kept;
          mean_mu(k)(j,i) = mean_mu(k)(i,j);

          auto Phi = [&](double z){ return R::pnorm(z, muij, sigma, 1, 0); };
          double p_m1 = std::max(1e-12, Phi(cutpoints(1)) - Phi(cutpoints(0)));
          double p_0  = std::max(1e-12, Phi(cutpoints(2)) - Phi(cutpoints(1)));
          double p_1  = std::max(1e-12, Phi(cutpoints(3)) - Phi(cutpoints(2)));
          double p_2  = std::max(1e-12, Phi(cutpoints(4)) - Phi(cutpoints(3)));

          double eta = 0.0; for(int c=0;c<q;c++) eta += gamma(c) * W(k)(i,j,c);
          if (zi_class) eta += b_pi(k);
          double pik = std::min(1.0-1e-12, std::max(1e-12, inv_logit(eta)));

          double q_m1 = (1.0 - pik) * p_m1;
          double q_0  = pik + (1.0 - pik) * p_0;
          double q_1  = (1.0 - pik) * p_1;
          double q_2  = (1.0 - pik) * p_2;

          double vals[4] = { q_m1, q_0, q_1, q_2 };
          for (int c = 0; c < Kcat; c++) {
            double &mp = mean_prob(k)(i,j,c);
            mp += (vals[c] - mp) / (double)kept;
            mean_prob(k)(j,i,c) = mean_prob(k)(i,j,c);
          }
        }
      }

      for (int k=0;k<ngroup;k++){
        int n = D(k).n_rows;
        double sum = 0.0, sumsq = 0.0; 
        int cnt = 0;

        for (int i=0;i<n;i++){
          for (int j=i+1;j<n;j++){
            double eta = 0.0;
            for (int c=0;c<q; ++c) eta += gamma(c) * W(k)(i,j,c);
            if (zi_class) eta += b_pi(k);
            double pik = 1.0 / (1.0 + std::exp(-eta));
            sum   += pik;
            sumsq += pik*pik;
            cnt++;
          }
        }
        
        double mean = (cnt>0)? sum / (double)cnt : 0.0;
        double var  = (cnt>0)? std::max(0.0, sumsq/(double)cnt - mean*mean) : 0.0;
        samp_pi_k(row, k)    = mean;
        samp_pi_k_sd(row, k) = std::sqrt(var);
      }
    }

    if (nprint>0 && t % nprint == 0){
      Rprintf("iter %d\n", t);
    }
  }

  Rcpp::List out = Rcpp::List::create(
    _["U"]        = samp_u,
    _["m_k"]     = samp_m_k,
    _["Sigma_k"]    = samp_Sigma_k,
    _["alpha"]    = samp_alpha,
    _["mu_alpha"] = samp_mu_alpha,
    _["tau_alpha2"]= samp_tau_alpha2,
    _["delta"]    = samp_delta,
    _["mu_delta"] = samp_mu_delta,
    _["tau_delta2"]= samp_tau_delta2,
    _["cutpoints"]       = samp_cutpoints,
    _["llik"]     = samp_llik,
    _["llh"]      = samp_llh,
    _["llh2"]     = samp_llh2,
    _["beta"]     = samp_beta,
    _["gamma"]    = samp_gamma,
    _["mu_bar"]   = mean_mu,
    _["p_bar"]    = mean_prob,
    _["pi_k"]     = samp_pi_k,
    _["pi_k_sd"]  = samp_pi_k_sd,
    _["phi"] = samp_phi,
    _["theta"] = samp_theta,
    _["Sigma_theta"] = samp_Sigma_theta,
    _["theta_k"] = samp_theta_k,
    _["outcome_sampler"] = "Joint latent mediator with Polya-Gamma outcome feedback",
    _["gamma_accept_rate"] = (double)gamma_accept / (double)niter
  );
  if (zi_class) {
    out["b_pi"] = samp_b_pi;
    out["sigma_pi"] = samp_sigma_pi;
    out["z_k_accept_rate"] = arma::conv_to<arma::vec>::from(z_k_accept) / niter;
    out["log_sigma_pi_accept_rate"] = static_cast<double>(log_sigma_pi_accept) / niter;
  }
  if (save_raw_u) out["U_raw"] = samp_u_raw;
  return out;
}
