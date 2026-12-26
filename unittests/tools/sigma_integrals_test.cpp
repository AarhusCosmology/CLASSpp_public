// sigma(R), d sigma^2/dR and sigma_disp(R) as weighted sums over a grid in k (SigmaIntegrals),
// against a fine quadrature of the same spectrum, P(k) = k / (1 + (k/k0)^4), over the same range of
// k (which matters for R = 0 only, where the integral grows as ln k_max).
#include "sigma_integrals.h"

#include <cassert>
#include <cmath>
#include <cstdio>
#include <vector>

#include "arrays.h"
#include "common.h"

namespace {

double Pk(double k) {
  return k / (1. + pow(k / 0.02, 4));
}

double Window(double x) {
  return (x < 1.e-2) ? 1. - x * x / 10. : 3. * (sin(x) - x * cos(x)) / (x * x * x);
}

/* trapezoidal rule in ln k, with 20000 steps per decade */
double Reference(double R, bool displacement) {
  const double step = log(10.) / 20000.;
  double sum        = 0.;
  for (double ln_k = log(1.e-6); ln_k < log(1.e2); ln_k += step) {
    const double k  = exp(ln_k);
    const double W  = Window(k * R);
    sum            += step * Pk(k) * W * W * (displacement ? k / 3. : k * k * k);
  }
  return sqrt(sum / (2. * _PI_ * _PI_));
}

void Check(const char* what, double R, double value, double reference, double tolerance) {
  std::printf("%-10s R = %7.2f: %.8e, reference %.8e, ratio - 1 = %.1e\n",
              what,
              R,
              value,
              reference,
              value / reference - 1.);
  assert(fabs(value / reference - 1.) < tolerance);
}

}  // namespace

int main() {
  const int k_size = 400;
  std::vector<double> ln_k(k_size);
  std::vector<double> lnpk(k_size);
  std::vector<double> ddlnpk(k_size);
  for (int i = 0; i < k_size; i++) {
    ln_k[i] = log(1.e-6) + i * log(1.e8) / (k_size - 1);
    lnpk[i] = log(Pk(exp(ln_k[i])));
  }
  array_spline_table_columns(ln_k.data(), k_size, lnpk.data(), 1, ddlnpk.data(), _SPLINE_NATURAL_);

  const SigmaIntegrals integrals(ln_k.data(), k_size, 80.);
  SigmaIntegrals::Spectrum spectrum;
  integrals.Sample(lnpk.data(), ddlnpk.data(), &spectrum);

  for (double R : {0., 0.1, 8., 100.}) {
    Check("sigma", R, integrals.Sigma(spectrum, R), Reference(R, false), 1.e-4);
    Check("sigma_disp", R, integrals.SigmaDisp(spectrum, R), Reference(R, true), 1.e-4);
    const std::vector<double> squared_window = integrals.SquaredWindow(R);
    assert(integrals.Sigma(spectrum, squared_window.data()) == integrals.Sigma(spectrum, R));
  }
  for (double R : {8., 100.}) {
    const double plus  = integrals.Sigma(spectrum, R * (1. + 1.e-4));
    const double minus = integrals.Sigma(spectrum, R * (1. - 1.e-4));
    Check("sigma'",
          R,
          integrals.SigmaPrime(spectrum, R),
          (plus * plus - minus * minus) / (2.e-4 * R),
          1.e-5);
  }
  /* small radius: k R < 0.01 at every k, where the window is a series, 1 - (kR)^2/10. The change
     of sigma^2 from R = 0 is then -(R^2/5) int k^4 P / (2 pi^2), and its slope 2/R times that */
  const double small_R = 9.e-5;
  double fourth_moment = 0.;
  const double step    = log(10.) / 20000.;
  for (double ln_k_i = log(1.e-6); ln_k_i < log(1.e2); ln_k_i += step) {
    const double k  = exp(ln_k_i);
    fourth_moment  += step * pow(k, 5) * Pk(k) / (2. * _PI_ * _PI_);
  }
  const double change = pow(integrals.Sigma(spectrum, small_R), 2) -
                        pow(integrals.Sigma(spectrum, 0.), 2);
  Check("small R", small_R, change, -small_R * small_R / 5. * fourth_moment, 1.e-2);
  Check("sigma'",
        small_R,
        integrals.SigmaPrime(spectrum, small_R),
        -2. * small_R / 5. * fourth_moment,
        1.e-2);
  std::printf("sigma integrals test passed\n");
  return 0;
}
