#include "scalar_field_potential.h"

#include <algorithm>
#include <cmath>
#include <utility>

#include "constants.h"
#include "nonfinite.h"

ScalarFieldPotential DefaultScalarFieldPotential() {
  ScalarFieldPotential p;
  p.V = [](double phi, const std::vector<double>& params) {
    const double lambda = params[0];
    const double alpha  = params[1];
    const double A      = params[2];
    const double B      = params[3];
    return std::exp(-lambda * phi) * (std::pow(phi - B, alpha) + A);
  };
  p.dV = [](double phi, const std::vector<double>& params) {
    const double lambda = params[0];
    const double alpha  = params[1];
    const double A      = params[2];
    const double B      = params[3];
    const double Ve     = std::exp(-lambda * phi);
    const double Vp     = std::pow(phi - B, alpha) + A;
    const double dVp    = alpha * std::pow(phi - B, alpha - 1);
    return -lambda * Ve * Vp + Ve * dVp;
  };
  p.ddV = [](double phi, const std::vector<double>& params) {
    const double lambda = params[0];
    const double alpha  = params[1];
    const double A      = params[2];
    const double B      = params[3];
    const double Ve     = std::exp(-lambda * phi);
    const double Vp     = std::pow(phi - B, alpha) + A;
    const double dVe    = -lambda * Ve;
    const double dVp    = alpha * std::pow(phi - B, alpha - 1);
    const double ddVe   = lambda * lambda * Ve;
    const double ddVp   = alpha * (alpha - 1.) * std::pow(phi - B, alpha - 2);
    return ddVe * Vp + 2 * dVe * dVp + Ve * ddVp;
  };
  // Reproduces the historical ComputeShootingGuess logic exactly (H0 unused):
  //   tuning_index == 0 -> {sqrt(3/Omega), -0.5*sqrt(3)*Omega^-1.5}
  //   otherwise         -> {params[tuning_index], 1}
  // except for the initial phi, whose density falls as phi grows: there the slope is that of a field
  // still frozen today, dOmega/dphi = Omega V'/V.
  p.shooting_guess = [V = p.V, dV = p.dV](double omega0_scf,
                                          double /*H0*/,
                                          const std::vector<double>& params,
                                          int tuning_index) -> std::pair<double, double> {
    if (tuning_index == 0) {
      return {std::sqrt(3.0 / omega0_scf), -0.5 * std::sqrt(3.0) * std::pow(omega0_scf, -1.5)};
    }
    constexpr int kIndexPhiIni = 4;  // [lambda, alpha, A, B, phi, phi_prime]
    if (tuning_index == kIndexPhiIni && params.size() == 6) {
      const double phi  = params[kIndexPhiIni];
      const double rise = omega0_scf * dV(phi, params);
      const double V0   = V(phi, params);
      /* At a minimum or a zero of V, or where V underflows, there is no such slope. */
      if (!IsNonFinite(rise) && !IsNonFinite(V0) && rise != 0. && V0 != 0.) {
        return {phi, V0 / rise};
      }
    }
    return {params[tuning_index], 1.0};
  };
  p.parameter_names = "lambda, alpha, A, B";
  return p;
}

ScalarFieldPotential AxionScalarFieldPotential() {
  ScalarFieldPotential p;
  p.V = [](double phi, const std::vector<double>& q) {
    const double m = q[0];
    const double f = q[1];
    const double n = q[2];
    const double u = 1. - std::cos(phi / f);
    return m * m * f * f * std::pow(u, n);
  };
  p.dV = [](double phi, const std::vector<double>& q) {
    const double m = q[0];
    const double f = q[1];
    const double n = q[2];
    const double u = 1. - std::cos(phi / f);
    return m * m * f * n * std::pow(u, n - 1.) * std::sin(phi / f);
  };
  p.ddV = [](double phi, const std::vector<double>& q) {
    const double m = q[0];
    const double f = q[1];
    const double n = q[2];
    const double u = 1. - std::cos(phi / f);
    // ddV = m^2 n u^(n-1) [ (n-1)(2-u) + (1-u) ]: sin^2 = u(2-u) removes the
    // u^(n-2) singularity, so this is regular at u -> 0 for all n >= 1.
    return m * m * n * std::pow(u, n - 1.) * ((n - 1.) * (2. - u) + (1. - u));
  };
  p.shooting_guess = [](double omega,
                        double H0,
                        const std::vector<double>& q,
                        int /*tuning_index*/) -> std::pair<double, double> {
    const double f     = q[1];
    const double n     = q[2];
    const double theta = q[3];
    const double u0    = 1. - std::cos(theta);
    const double m     = std::sqrt(3. * H0 * H0 * omega / (f * f * std::pow(u0, n)));
    return {m, m / (2. * omega)};  // dm/dOmega for m = sqrt(c*Omega)
  };
  // In the well V ~ |phi|^(2n) the time from the minimum to the turning point A is
  // A/sqrt(2E) int_0^1 dx/sqrt(1 - x^(2n)), a quarter of the period. Exact as the amplitude goes to
  // 0, and exact for n = 1 there (omega = m); for a field still high on the cosine it is an
  // estimate, which then is of order H at most.
  p.oscillation_frequency = [](double energy, const std::vector<double>& q) {
    const double m = q[0];
    const double f = q[1];
    const double n = q[2];
    if (energy <= 0.) {
      return 0.;
    }
    const double u         = std::min(std::pow(energy / (m * m * f * f), 1. / n), 2.);
    const double amplitude = 2. * f * std::asin(std::sqrt(0.5 * u));  // 1 - cos(A/f) = u
    const double integral  = std::sqrt(_PI_) * std::tgamma(1. + 0.5 / n) /
                             std::tgamma(0.5 + 0.5 / n);
    return 0.5 * _PI_ * std::sqrt(2. * energy) / (amplitude * integral);
  };
  // A fit to the Floquet exponents of delta'' + [k^2 + V''(phi)] delta = 0 in that well: 0.3% off
  // for n = 1.2 to 2.2. n = 2 is Lame's equation (Greene, Kofman, Linde and Starobinsky,
  // hep-ph/9705347).
  p.resonance_k_over_omega = [](const std::vector<double>& q) {
    const double x = q[2] - 2.;
    return 1.5 - 0.17 * x + 0.064 * x * x;
  };
  p.parameter_names = "m [1/Mpc], f, n, Theta_initial";
  return p;
}
