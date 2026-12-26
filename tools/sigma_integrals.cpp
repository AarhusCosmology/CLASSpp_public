#include "sigma_integrals.h"

#include <algorithm>
#include <cmath>

#include "arrays.h"
#include "common.h"

namespace {

/* the Fourier transform of a sphere of radius R, at x = kR; its series for small x */
inline double top_hat_window(double x) {
  return (x < 0.01) ? 1. - x * x / 10. : 3. / x / x / x * (sin(x) - x * cos(x));
}

inline double top_hat_window_prime(double x) {
  return (x < 0.01) ? -0.2 * x : 3. / x / x * sin(x) - 9. / x / x / x / x * (sin(x) - x * cos(x));
}

double weighted_sum(const std::vector<double>& integrand, const double* squared_window) {
  const int n         = static_cast<int>(integrand.size());
  const double* value = integrand.data();
  double sum          = 0.;
  for (int i = 0; i < n; i++) {
    sum += value[i] * squared_window[i];
  }
  return sum;
}

}  // namespace

SigmaIntegrals::SigmaIntegrals(const double* ln_k, int k_size, double k_per_decade) {
  const double ln_k_step = log(10.) / k_per_decade;
  const int n            = static_cast<int>((ln_k[k_size - 1] - ln_k[0]) / ln_k_step) + 1;
  class_test(n < 3, "only %d wavenumbers for the integrals over the linear spectrum", n);

  k_.resize(n);
  interpolation_.resize(n);
  int cell = 0;
  for (int i = 0; i < n; i++) {
    const double ln_k_i = std::min(ln_k[0] + i * ln_k_step, ln_k[k_size - 1]);
    k_[i]               = exp(ln_k_i);
    while ((cell < k_size - 2) && (ln_k[cell + 1] < ln_k_i)) {
      cell++;
    }
    const double h    = ln_k[cell + 1] - ln_k[cell];
    const double b    = (ln_k_i - ln_k[cell]) / h;
    const double a    = 1. - b;
    interpolation_[i] = {cell, a, b, (a * a * a - a) * h * h / 6., (b * b * b - b) * h * h / 6.};
  }

  /* t increases as k decreases: the weights of the reversed grid */
  std::vector<double> t(n);
  for (int i = 0; i < n; i++) {
    t[i] = 1. / (1. + k_[n - 1 - i]);
  }
  std::vector<double> weight(n);
  array_spline_integration_weights(t.data(), n, 0, _SPLINE_EST_DERIV_, weight.data());
  variance_weight_.resize(n);
  for (int i = 0; i < n; i++) {
    /* dk/k = dt / (t (1 - t)), and 1 - t = k t */
    const double t_i    = t[n - 1 - i];
    variance_weight_[i] = weight[n - 1 - i] * k_[i] * k_[i] / (t_i * t_i) / (2. * _PI_ * _PI_);
  }

  displacement_weight_.resize(n);
  array_spline_integration_weights(k_.data(),
                                   n,
                                   0,
                                   _SPLINE_EST_DERIV_,
                                   displacement_weight_.data());
  for (double& w : displacement_weight_) {
    w /= 6. * _PI_ * _PI_;
  }
}

void SigmaIntegrals::Sample(const double* lnpk, const double* ddlnpk, Spectrum* spectrum) const {
  const int n = size();
  spectrum->variance.resize(n);
  spectrum->displacement.resize(n);
  for (int i = 0; i < n; i++) {
    const Interpolation& at   = interpolation_[i];
    const double pk           = exp(at.a * lnpk[at.cell] + at.b * lnpk[at.cell + 1] +
                                    at.dda * ddlnpk[at.cell] + at.ddb * ddlnpk[at.cell + 1]);
    spectrum->variance[i]     = variance_weight_[i] * pk;
    spectrum->displacement[i] = displacement_weight_[i] * pk;
  }
}

std::vector<double> SigmaIntegrals::SquaredWindow(double R) const {
  std::vector<double> squared_window(size());
  for (int i = 0; i < size(); i++) {
    const double W    = top_hat_window(k_[i] * R);
    squared_window[i] = W * W;
  }
  return squared_window;
}

double SigmaIntegrals::Sigma(const Spectrum& spectrum, const double* squared_window) const {
  return sqrt(weighted_sum(spectrum.variance, squared_window));
}

double SigmaIntegrals::SigmaDisp(const Spectrum& spectrum, const double* squared_window) const {
  return sqrt(weighted_sum(spectrum.displacement, squared_window));
}

double SigmaIntegrals::Sigma(const Spectrum& spectrum, double R) const {
  return Sigma(spectrum, SquaredWindow(R).data());
}

double SigmaIntegrals::SigmaDisp(const Spectrum& spectrum, double R) const {
  return SigmaDisp(spectrum, SquaredWindow(R).data());
}

double SigmaIntegrals::SigmaPrime(const Spectrum& spectrum, double R) const {
  double sum = 0.;
  for (int i = 0; i < size(); i++) {
    const double x = k_[i] * R;
    sum += spectrum.variance[i] * 2. * k_[i] * top_hat_window(x) * top_hat_window_prime(x);
  }
  return sum;
}
