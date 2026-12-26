#pragma once

#include <vector>

/**
 * sigma(R), its derivative and the displacement sigma_disp(R) of a linear spectrum, with a top-hat
 * window of radius R, for many radii and many spectra on the same wavenumbers:
 *
 *   sigma^2(R)      = 1/(2 pi^2) int dk k^2 P(k) W^2(kR),
 *   sigma_disp^2(R) = 1/(6 pi^2) int dk P(k) W^2(kR).
 *
 * The integrals are those of a cubic spline through the integrand on a grid logarithmic in k, in
 * the variable t = 1/(1 + k) for sigma and k for sigma_disp. Such an integral is a weighted sum
 * over the grid (array_spline_integration_weights), so the spectrum is interpolated on the grid
 * once (Sample), whatever the number of radii, and the squared window of a radius that comes back
 * for every spectrum can be kept (SquaredWindow).
 * docs/superpowers/specs/2026-12-26-hmcode-speed-design.md
 */
class SigmaIntegrals {
 public:
  /** The integrands of one spectrum on the grid, without the window and with the weights */
  struct Spectrum {
    std::vector<double> variance;
    std::vector<double> displacement;
  };

  /** ln_k[0..k_size-1]: wavenumbers of the spectra, k_per_decade: steps of the integrals */
  SigmaIntegrals(const double* ln_k, int k_size, double k_per_decade);

  /** lnpk, ddlnpk: ln P on ln_k and its spline */
  void Sample(const double* lnpk, const double* ddlnpk, Spectrum* spectrum) const;

  std::vector<double> SquaredWindow(double R) const;

  double Sigma(const Spectrum& spectrum, const double* squared_window) const;
  double SigmaDisp(const Spectrum& spectrum, const double* squared_window) const;

  double Sigma(const Spectrum& spectrum, double R) const;
  double SigmaDisp(const Spectrum& spectrum, double R) const;
  /** d sigma^2 / dR */
  double SigmaPrime(const Spectrum& spectrum, double R) const;

  int size() const {
    return static_cast<int>(k_.size());
  }

 private:
  std::vector<double> k_;
  std::vector<double> variance_weight_;
  std::vector<double> displacement_weight_;

  /* the spline interpolation at grid point i: cell of ln_k and the coefficients of ln P at its
     two ends and of the second derivatives there */
  struct Interpolation {
    int cell;
    double a;
    double b;
    double dda;
    double ddb;
  };
  std::vector<Interpolation> interpolation_;
};
