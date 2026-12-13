#include <Rcpp.h>
#include <cmath>
#include <vector>

namespace {

double logistic(double x) {
  if (x >= 0.0) return 1.0 / (1.0 + std::exp(-x));
  const double e = std::exp(x);
  return e / (1.0 + e);
}

double interval_mass(double a, double b) {
  if (a > 0.0) return R::pnorm(a, 0.0, 1.0, false, false) -
    R::pnorm(b, 0.0, 1.0, false, false);
  return R::pnorm(b, 0.0, 1.0, true, false) -
    R::pnorm(a, 0.0, 1.0, true, false);
}

}

// [[Rcpp::export]]
Rcpp::NumericVector integrated_risks(Rcpp::NumericVector eta, Rcpp::NumericVector shifts,
                                     double scale, Rcpp::NumericVector nodes,
                                     Rcpp::NumericVector weights) {
  Rcpp::NumericVector risks(shifts.size());
  std::vector<double> negative_odds(eta.size());
  bool safe_eta = true;
  for (R_xlen_t i = 0; i < eta.size(); ++i) {
    if (std::abs(eta[i]) >= 300.0) safe_eta = false;
    negative_odds[i] = std::exp(-eta[i]);
  }
  for (R_xlen_t j = 0; j < nodes.size(); ++j) {
    const double weight = weights[j] / eta.size();
    for (R_xlen_t r = 0; r < shifts.size(); ++r) {
      const double offset = scale * nodes[j] + shifts[r];
      double sum = 0.0;
      if (safe_eta && std::abs(offset) < 300.0) {
        const double factor = std::exp(-offset);
        for (double value : negative_odds) sum += 1.0 / (1.0 + factor * value);
      } else {
        for (double value : eta) sum += logistic(value + offset);
      }
      risks[r] += weight * sum;
    }
  }
  return risks;
}

// Integrate out M_ij to compute Pr(S_ij = 1 | D_ij = 0, Y_ij, parameters).
// The Bernoulli likelihood enters only for outcome dyads.
// [[Rcpp::export]]
Rcpp::NumericVector structural_probabilities(Rcpp::NumericVector pi,
    Rcpp::NumericVector mean_m, Rcpp::NumericVector outcome_logit,
    Rcpp::NumericVector observed_y, double sd_m, double theta_m,
    double lower_cut, double upper_cut, Rcpp::NumericVector normal_nodes,
    Rcpp::NumericVector normal_weights, Rcpp::NumericVector interval_nodes,
    Rcpp::NumericVector interval_weights) {
  Rcpp::NumericVector result(pi.size());
  for (R_xlen_t i = 0; i < pi.size(); ++i) {
    const double a = (lower_cut - mean_m[i]) / sd_m;
    const double b = (upper_cut - mean_m[i]) / sd_m;
    double unrestricted = 1.0;
    double restricted = interval_mass(a, b);
    if (!Rcpp::NumericVector::is_na(observed_y[i])) {
      const double sign = observed_y[i] == 1.0 ? 1.0 : -1.0;
      const double location = sign * outcome_logit[i];
      const double scale = sign * theta_m * sd_m;
      unrestricted = 0.0;
      for (R_xlen_t j = 0; j < normal_nodes.size(); ++j) {
        unrestricted += normal_weights[j] * logistic(location + scale * normal_nodes[j]);
      }
      const double center = (a + b) / 2.0;
      const double half_width = (b - a) / 2.0;
      restricted = 0.0;
      for (R_xlen_t j = 0; j < interval_nodes.size(); ++j) {
        const double z = center + half_width * interval_nodes[j];
        restricted += interval_weights[j] * R::dnorm(z, 0.0, 1.0, false) *
          logistic(location + scale * z);
      }
      restricted *= half_width;
    }
    const double structural = pi[i] * unrestricted;
    result[i] = structural / (structural + (1.0 - pi[i]) * restricted);
  }
  return result;
}
