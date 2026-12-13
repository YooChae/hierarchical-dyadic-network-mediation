#include <Rcpp.h>
#include <cmath>

using namespace Rcpp;

// Integrate the logistic outcome risk over the normal mediator residual.
// [[Rcpp::export]]
NumericVector integrate_probabilities(NumericVector eta, NumericVector shifts,
                                      double scale, NumericVector nodes,
                                      NumericVector weights) {
  NumericVector risks(shifts.size());
  for (R_xlen_t node = 0; node < nodes.size(); ++node) {
    const double residual_shift = scale * nodes[node];
    const double weight = weights[node] / eta.size();
    for (R_xlen_t risk = 0; risk < shifts.size(); ++risk) {
      const double shift = residual_shift + shifts[risk];
      double sum = 0.0;
      for (double logit : eta) {
        sum += 1.0 / (1.0 + std::exp(-(logit + shift)));
      }
      risks[risk] += weight * sum;
    }
  }
  return risks;
}
