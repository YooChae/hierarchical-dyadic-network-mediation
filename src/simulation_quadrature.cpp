#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace {
constexpr int x_end = 48;
constexpr int x_steps = 32;
constexpr int scale_end = 8;
constexpr int scale_steps = 32;
constexpr int x_count = 2 * x_end * x_steps + 1;
constexpr int scale_count = scale_end * scale_steps + 1;

struct Rule {
  std::vector<double> offsets;
  std::vector<double> weights;
};

Rule normal_rule(double scale, const Rcpp::NumericVector& nodes,
                 const Rcpp::NumericVector& weights) {
  Rule rule;
  if (scale <= 1.25) {
    for (R_xlen_t j = 0; j < nodes.size(); ++j) {
      rule.offsets.push_back(scale * nodes[j]);
      rule.weights.push_back(weights[j]);
    }
  } else {
    const int half_count = std::ceil(9.0 / std::min(0.45, 0.75 / scale));
    const double step = 9.0 / half_count;
    for (int j = -half_count; j <= half_count; ++j) {
      const double z = j * step;
      rule.offsets.push_back(scale * z);
      double weight = R::dnorm(z, 0., 1., false) * step;
      if (std::abs(j) == half_count) weight *= 0.5;
      rule.weights.push_back(weight);
    }
  }
  return rule;
}

double sigmoid(double x) {
  return 1.0 / (1.0 + std::exp(-x));
}

double normal_probability(double t, const Rule& rule) {
  double sum = 0;
  for (std::size_t j = 0; j < rule.weights.size(); ++j) {
    sum += rule.weights[j] * sigmoid(t + rule.offsets[j]);
  }
  return sum;
}

double coordinate(double x) {
  return (x + x_end) * x_steps;
}

std::array<double, 6> lagrange(double fraction) {
  std::array<double, 6> weights;
  for (int j = 0; j < 6; ++j) {
    double value = 1;
    for (int k = 0; k < 6; ++k) {
      if (j != k) value *= (fraction - k) / (j - k);
    }
    weights[j] = value;
  }
  return weights;
}

struct SplineInterval {
  double intercept, linear, quadratic, cubic;

  double evaluate(double fraction) const {
    return intercept + fraction * (linear + fraction * (quadratic + fraction * cubic));
  }
};
}

// Tabulate the same deterministic quadrature used for RECENS. Its first
// derivative in the logit location supplies a cubic Hermite interpolant.
// [[Rcpp::export]]
Rcpp::NumericMatrix quadrature_probability_table(Rcpp::NumericVector nodes,
                                                 Rcpp::NumericVector weights) {
  Rcpp::NumericMatrix table(2 * x_count, scale_count);
  for (int s = 0; s < scale_count; ++s) {
    Rule rule = normal_rule(static_cast<double>(s) / scale_steps, nodes, weights);
    for (int x = 0; x < x_count; ++x) {
      const double location = static_cast<double>(x) / x_steps - x_end;
      double value = 0, slope = 0;
      for (std::size_t j = 0; j < rule.weights.size(); ++j) {
        const double p = sigmoid(location + rule.offsets[j]);
        value += rule.weights[j] * p;
        slope += rule.weights[j] * p * (1 - p);
      }
      table(x, s) = value;
      table(x + x_count, s) = slope / x_steps;
    }
  }
  return table;
}

// eta is outcome dyad by posterior draw; shifts are rho-specific logit offsets.
// [[Rcpp::export]]
Rcpp::List quadrature_class_risks(Rcpp::NumericMatrix eta, Rcpp::NumericMatrix shifts,
                                 Rcpp::NumericVector scales, Rcpp::NumericMatrix table,
                                 Rcpp::NumericVector nodes, Rcpp::NumericVector weights) {
  const int dyads = eta.nrow(), draws = eta.ncol(), regimes = shifts.nrow();
  if (dyads < 1 || draws != shifts.ncol() || draws != scales.size()) {
    Rcpp::stop("Invalid dimensions for effect calculation");
  }
  Rcpp::NumericMatrix risks(draws, regimes);
  std::vector<SplineInterval> spline(x_count);
  double max_error = 0;
  int direct_draws = 0;
  for (int b = 0; b < draws; ++b) {
    const double* base = &eta(0, b);
    const double* shift = &shifts(0, b);
    const auto base_extrema = std::minmax_element(base, base + dyads);
    const auto shift_extrema = std::minmax_element(shift, shift + regimes);
    const double base_min = *base_extrema.first, base_max = *base_extrema.second;
    const double scale = std::abs(scales[b]);
    const double low = coordinate(base_min + *shift_extrema.first);
    const double high = coordinate(base_max + *shift_extrema.second);
    if (!std::isfinite(low) || !std::isfinite(high) || !std::isfinite(scale)) {
      Rcpp::stop("Nonfinite posterior quantities");
    }
    if (low < 0 || high >= x_count - 1 || scale > scale_end) {
      ++direct_draws;
      Rule rule = normal_rule(scale, nodes, weights);
      for (int r = 0; r < regimes; ++r) {
        double sum = 0;
        for (int j = 0; j < dyads; ++j) sum += normal_probability(base[j] + shift[r], rule);
        risks(b, r) = sum / dyads;
      }
      continue;
    }

    const double scale_index = scale * scale_steps;
    const int first = std::max(0, std::min(scale_count - 6, static_cast<int>(scale_index) - 2));
    const auto w = lagrange(scale_index - first);
    const int low_index = static_cast<int>(low);
    const int high_index = static_cast<int>(high);
    auto value_and_slope = [&](int x) {
      std::array<double, 2> pair{0, 0};
      for (int j = 0; j < 6; ++j) {
        pair[0] += w[j] * table(x, first + j);
        pair[1] += w[j] * table(x + x_count, first + j);
      }
      return pair;
    };
    auto left = value_and_slope(low_index);
    for (int x = low_index; x <= high_index; ++x) {
      const auto right = value_and_slope(x + 1);
      const double change = right[0] - left[0];
      spline[x] = {left[0], left[1], 3 * change - 2 * left[1] - right[1],
                   -2 * change + left[1] + right[1]};
      left = right;
    }
    auto interpolate = [&](double x) {
      const int index = static_cast<int>(x);
      return spline[index].evaluate(x - index);
    };

    for (int r = 0; r < regimes; ++r) {
      double sum = 0;
      for (int j = 0; j < dyads; ++j) {
        sum += interpolate(coordinate(base[j] + shift[r]));
      }
      risks(b, r) = sum / dyads;
    }
    if (b % 101 == 0) {
      const Rule rule = normal_rule(scale, nodes, weights);
      for (double location : {base_min, base[dyads / 2], base_max}) {
        for (int r : {0, regimes / 2, regimes - 1}) {
          const double x = location + shift[r];
          max_error = std::max(max_error, std::abs(normal_probability(x, rule) -
                                                  interpolate(coordinate(x))));
        }
      }
    }
  }

  return Rcpp::List::create(Rcpp::Named("risks") = risks,
                            Rcpp::Named("max_interpolation_error") = max_error,
                            Rcpp::Named("direct_draws") = direct_draws);
}
