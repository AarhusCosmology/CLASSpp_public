#include "bbn_weak.h"

#include <algorithm>
#include <cmath>

#include "arrays.h"
#include "bbn_nuclides.h"
#include "constants.h"
#include "errors.h"
#include "quadrature.h"

namespace {

/** Neutron-proton mass difference in units of the laboratory electron mass. Built
 *  from the NUCLEAR masses in bbn_nuclides.h -- atomic masses would give the
 *  neutron-to-hydrogen difference, which is wrong by one electron mass here. */
const double kQ = kDeltaMnpMeV / kElectronMassMeV;

/** Fermi-Dirac occupation at scaled energy, written to underflow rather than
 *  overflow: the argument is always non-negative. */
inline double Occupation(double energy_over_T) {
  const double e = std::exp(-energy_over_T);
  return e / (1.0 + e);
}

/** beta * F(eps), where beta = sqrt(eps^2 - 1) and F is the non-relativistic
 *  Fermi function for a lepton of charge `sign` in the field of the proton.
 *
 *  Returned as a PRODUCT because F alone diverges as 1/beta at threshold while
 *  the phase-space factor beta vanishes there; the product is finite and smooth.
 *  Forming it directly avoids both the 0/0 and the overflow that a separate
 *  F would hit for a repelled positron near threshold. */
double BetaTimesFermi(double eps, int sign) {
  const double beta = std::sqrt(std::max(eps * eps - 1.0, 0.0));
  const double y    = 2.0 * _PI_ * kAlphaEM * eps; /* = 2 pi eta * beta */

  if (sign > 0) {
    /* Attractive (electron): beta*F = y / (1 - exp(-y/beta)).
       As beta -> 0 the exponential vanishes and this tends to y, finite. */
    if (beta <= 0.0) {
      return y;
    }
    return y / (1.0 - std::exp(-y / beta));
  }

  /* Repulsive (positron): beta*F = y * exp(-y/beta) / (1 - exp(-y/beta)),
     which tends to 0 at threshold -- the Coulomb barrier -- and to beta at
     high energy. Written with exp(-y/beta) so it never overflows. */
  if (beta <= 0.0) {
    return 0.0;
  }
  const double e = std::exp(-y / beta);
  return y * e / (1.0 - e);
}

}  // namespace

BbnWeakRates::BbnWeakRates(double tau_n_seconds, double electron_mass_ratio, int nodes)
    : tau_n_(tau_n_seconds), m_e_(electron_mass_ratio * kElectronMassMeV) {
  /* Checked BEFORE anything is sized: a negative node count reaches the vector
     constructor as an enormous size_t, and a non-positive lifetime would divide
     into the normalization below and hand back rates of the wrong sign rather
     than failing. Neither is a value a sampler varies -- one is an API argument,
     the other is nonsense rather than an unlikely cosmology -- so both abort. */
  class_test_severe(nodes < 8, "BbnWeakRates needs at least 8 quadrature nodes, got %d", nodes);
  class_test_severe(!(tau_n_seconds > 0.),
                    "BbnWeakRates needs a positive neutron lifetime, got %g s",
                    tau_n_seconds);
  /* A physical parameter a sampler varies, so this rejects the point. At m_e >= Q
     the neutron would be stable and the decay integral below empty. */
  class_test(!(electron_mass_ratio > 0.) || !(electron_mass_ratio < kQ),
             "BBN needs 0 < m_e < m_n - m_p, got m_e/m_e,lab = %g",
             electron_mass_ratio);
  q_ = kQ / electron_mass_ratio;

  x_.resize(nodes);
  w_.resize(nodes);
  std::vector<double> mu(nodes);
  std::vector<double> weight(nodes);
  quadrature_gauss_legendre(mu.data(), weight.data(), nodes, 1.0e-14);
  for (int i = 0; i < nodes; ++i) {
    x_[i] = 0.5 * (mu[i] + 1.0);
    w_[i] = 0.5 * weight[i];
  }

  /* Normalization. In vacuum every occupation vanishes and only the decay
     channel survives, so
         1/tau_n = K * Int_1^q d(eps) eps * beta F(eps) * (q - eps)^2 .
     Solving for K absorbs G_F, V_ud, g_A and the (1 + 3 g_A^2) factor into one
     measured number, which is why tau_n is the only weak-sector input. */
  const double decay_integral = Integrate(1.0, kQ, [](double eps) {
    const double gap = kQ - eps;
    return eps * BetaTimesFermi(eps, +1) * gap * gap;
  });
  const double r2             = electron_mass_ratio * electron_mass_ratio;
  norm_                       = r2 * r2 * electron_mass_ratio / (tau_n_ * decay_integral);
}

namespace {
/** How many decay lengths of each channel's exponential the integrals keep. Each
 *  channel is integrated in the variable that makes its decay have unit scale, so
 *  one fixed Gauss-Legendre rule serves all of them across the whole temperature
 *  range. */
constexpr double kTail = 60.0;
}  // namespace

void BbnWeakRates::Rates(double T_gamma_mev,
                         double T_nu_mev,
                         double* lambda_np,
                         double* lambda_pn) const {
  const double z_nu = m_e_ / T_nu_mev;
  Channels(
      T_gamma_mev,
      [z_nu](double w) { return Occupation(w * z_nu); },
      kTail / z_nu,
      lambda_np,
      lambda_pn);
}

void BbnWeakRates::Rates(double T_gamma_mev,
                         const NeutrinoOccupation& f_nue,
                         double tail_mev,
                         double* lambda_np,
                         double* lambda_pn) const {
  const double m_e = m_e_;
  Channels(
      T_gamma_mev,
      [&f_nue, m_e](double w) { return f_nue(w * m_e); },
      kTail * tail_mev / m_e,
      lambda_np,
      lambda_pn);
}

template <typename NuOccupation>
void BbnWeakRates::Channels(double T_gamma_mev,
                            const NuOccupation& f_nu,
                            double nu_span,
                            double* lambda_np,
                            double* lambda_pn) const {
  /* Inverse photon temperature in units of the electron mass. */
  const double z = m_e_ / T_gamma_mev;
  const double q = q_; /* Q in units of THIS electron mass */

  /* Occupations. f_e is evaluated at the electron/positron energy in T_gamma;
     f_nu, the caller's, at the neutrino energy. Keeping these as two separate
     functions makes it impossible to read one at the other's energy. */
  const auto f_e = [z](double eps) { return Occupation(eps * z); };

  const double e_span = kTail / z;

  /* ---- n -> p ------------------------------------------------------------ */

  /* (1) n + nu_e -> p + e-. Integrated over the neutrino energy w = eps - q. */
  const double i1 = Integrate(0.0, nu_span, [&](double w) {
    const double eps = w + q;
    return w * w * f_nu(w) * eps * BetaTimesFermi(eps, +1) * (1.0 - f_e(eps));
  });

  /* (2) n + e+ -> p + nubar_e. No Coulomb factor: the positron shares its state
     with a neutron, not with the proton. Integrated over the positron energy. */
  const double i2 = Integrate(1.0, 1.0 + e_span, [&](double eps) {
    const double w = eps + q;
    return eps * BetaTimesFermi(eps, -1) * f_e(eps) * w * w * (1.0 - f_nu(w));
  });

  /* (3) n -> p + e- + nubar_e, the decay channel, over the finite Dalitz range. */
  const double i3 = Integrate(1.0, q, [&](double eps) {
    const double w = q - eps;
    return eps * BetaTimesFermi(eps, +1) * (1.0 - f_e(eps)) * w * w * (1.0 - f_nu(w));
  });

  /* ---- p -> n : the exact reverses ---------------------------------------- */

  /* (1') p + e- -> n + nu_e. */
  const double j1 = Integrate(0.0, e_span, [&](double y) {
    const double eps = q + y;
    const double w   = y;
    return eps * BetaTimesFermi(eps, +1) * f_e(eps) * w * w * (1.0 - f_nu(w));
  });

  /* (2') p + nubar_e -> n + e+. */
  const double j2 = Integrate(1.0, 1.0 + nu_span, [&](double eps) {
    const double w = eps + q;
    return eps * BetaTimesFermi(eps, -1) * (1.0 - f_e(eps)) * w * w * f_nu(w);
  });

  /* (3') p + e- + nubar_e -> n, the inverse of decay. Tiny, but it is what makes
     the two directions satisfy detailed balance exactly at a common temperature,
     which bbn_weak_test checks. */
  const double j3 = Integrate(1.0, q, [&](double eps) {
    const double w = q - eps;
    return eps * BetaTimesFermi(eps, +1) * f_e(eps) * w * w * f_nu(w);
  });

  *lambda_np = norm_ * (i1 + i2 + i3);
  *lambda_pn = norm_ * (j1 + j2 + j3);
}

namespace {
std::vector<double> ThermalRates(const BbnWeakRates& exact,
                                 const std::vector<double>& T_gamma,
                                 const std::vector<double>& T_nu,
                                 bool n_to_p) {
  class_test_severe(T_gamma.size() != T_nu.size(),
                    "BBN weak-rate table: %zu photon and %zu neutrino temperatures",
                    T_gamma.size(),
                    T_nu.size());
  std::vector<double> rates(T_gamma.size());
  for (std::size_t i = 0; i < T_gamma.size(); ++i) {
    double np = 0.;
    double pn = 0.;
    exact.Rates(T_gamma[i], T_nu[i], &np, &pn);
    rates[i] = n_to_p ? np : pn;
  }
  return rates;
}
}  // namespace

BbnWeakTable::BbnWeakTable(const BbnWeakRates& exact,
                           const std::vector<double>& x,
                           const std::vector<double>& T_gamma,
                           const std::vector<double>& T_nu)
    : BbnWeakTable(x,
                   ThermalRates(exact, T_gamma, T_nu, true),
                   ThermalRates(exact, T_gamma, T_nu, false)) {}

BbnWeakTable::BbnWeakTable(const std::vector<double>& x,
                           const std::vector<double>& lambda_np,
                           const std::vector<double>& lambda_pn)
    : x_(x) {
  const std::size_t n = x_.size();
  class_test_severe(n < 4 || lambda_np.size() != n || lambda_pn.size() != n,
                    "BBN weak-rate table needs at least 4 matching nodes, got %zu/%zu/%zu",
                    n,
                    lambda_np.size(),
                    lambda_pn.size());
  for (std::size_t i = 1; i < n; ++i) {
    class_test_severe(!(x_[i] > x_[i - 1]),
                      "BBN weak-rate table needs a strictly increasing grid, but node %zu is "
                      "at %.17g after %.17g",
                      i,
                      x_[i],
                      x_[i - 1]);
  }

  ln_rates_.resize(2 * n);
  ln_second_.resize(ln_rates_.size());
  for (std::size_t i = 0; i < n; ++i) {
    const double np = lambda_np[i];
    const double pn = lambda_pn[i];
    /* Clamped rather than guarded with an if: log(0) is -inf, and these
       translation units are built with -ffinite-math-only, where materialising
       an infinity is undefined rather than merely large. */
    ln_rates_[2 * i]     = np > 0. ? std::max(std::log(np), kLogFloor) : kLogFloor;
    ln_rates_[2 * i + 1] = pn > 0. ? std::max(std::log(pn), kLogFloor) : kLogFloor;
  }

  array_spline_table_lines(x_.data(),
                           static_cast<int>(n),
                           ln_rates_.data(),
                           2,
                           ln_second_.data(),
                           _SPLINE_EST_DERIV_);
}

void BbnWeakTable::Rates(double x, double* lambda_np, double* lambda_pn) const {
  const int n    = static_cast<int>(x_.size());
  const double v = std::clamp(x, x_.front(), x_.back());
  /* The bracketing interval, by bisection: the grid need not be uniform. */
  int lo = static_cast<int>(std::upper_bound(x_.begin(), x_.end(), v) - x_.begin()) - 1;
  lo     = std::clamp(lo, 0, n - 2);

  const double h  = x_[lo + 1] - x_[lo];
  const double b  = (v - x_[lo]) / h;
  const double a  = 1.0 - b;
  const double h2 = h * h / 6.0;
  const double ca = (a * a * a - a) * h2;
  const double cb = (b * b * b - b) * h2;

  const std::size_t i0 = static_cast<std::size_t>(lo) * 2;
  const std::size_t i1 = i0 + 2;

  const double ln_np = a * ln_rates_[i0] + b * ln_rates_[i1] + ca * ln_second_[i0] +
                       cb * ln_second_[i1];
  const double ln_pn = a * ln_rates_[i0 + 1] + b * ln_rates_[i1 + 1] + ca * ln_second_[i0 + 1] +
                       cb * ln_second_[i1 + 1];

  *lambda_np = std::exp(ln_np);
  *lambda_pn = std::exp(ln_pn);
}
