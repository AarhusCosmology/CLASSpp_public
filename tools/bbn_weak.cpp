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

/** Nucleon masses, MeV: the scale of the finite-nucleon-mass corrections. */
constexpr double kNeutronMassMeV = NuclearMassMeV(kNuclides[kNucN]);
constexpr double kProtonMassMeV  = NuclearMassMeV(kNuclides[kNucP]);

/** Axial coupling g_A (PDG; g_V = 1) and the isovector anomalous magnetic moment
 *  kappa_p - kappa_n of weak magnetism. The total rate is normalised to tau_n, so
 *  these two only weight the finite-nucleon-mass terms against each other. */
constexpr double kAxialCoupling = 1.2756;
constexpr double kWeakMagnetism = 1.79284734463 + 1.91304273;

/** Fermi-Dirac occupation at scaled energy, written to underflow rather than
 *  overflow: the argument is always non-negative. */
inline double Occupation(double energy_over_T) {
  const double e = std::exp(-energy_over_T);
  return e / (1.0 + e);
}

/** beta * F(eps), where beta = sqrt(eps^2 - 1) is the electron's momentum and F is
 *  the non-relativistic Fermi function for an electron in the field of the proton.
 *
 *  Returned as a PRODUCT because F alone diverges as 1/beta at threshold while
 *  the phase-space factor beta vanishes there; the product is finite and smooth.
 *
 *  Only the attractive factor exists. Until 21 December 2026 the two positron
 *  channels carried the repulsive one, against their own comment: it lowered them
 *  by 2.3% or more and raised Y_p by 1.45e-3 [M, the spec]. */
double BetaTimesFermi(double eps) {
  const double beta = std::sqrt(std::max(eps * eps - 1.0, 0.0));
  const double y    = 2.0 * _PI_ * kAlphaEM * eps; /* = 2 pi eta * beta */
  /* beta*F = y / (1 - exp(-y/beta)). As beta -> 0 the exponential vanishes and
     this tends to y, finite. */
  if (beta <= 0.0) {
    return y;
  }
  return y / (1.0 - std::exp(-y / beta));
}

/** The dilogarithm Li2(x) for 0 <= x <= 1/2, given u = -ln(1 - x) <= ln 2: the
 *  series Li2 = sum_n B_n u^{n+1} / (n+1)! in the Bernoulli numbers, which converges
 *  for |u| < 2 pi and here to 1e-18 with the terms kept. The power series in x needs
 *  five times as many, and this sits in every integrand of the weak rates. */
double DilogOfLog(double u) {
  const double u2 = u * u;
  /* B_n / (n+1)! for n = 2, 4, ..., 18. */
  const double even =
      1.0 / 36.0 +
      u2 * (-1.0 / 3600.0 +
            u2 * (1.0 / 211680.0 + u2 * (-1.0 / 10886400.0 +
                                         u2 * (1.0 / 526901760.0 +
                                               u2 * (-4.0647616451442255e-11 +
                                                     u2 * (8.9216910204564526e-13 +
                                                           u2 * (-1.9939295860721076e-14 +
                                                                 u2 * 4.5189800296199182e-16)))))));
  return u - 0.25 * u2 + u * u2 * even;
}

/** The dilogarithm Li2(x) at x = 2 beta / (1 + beta) = 2p / (eps + p), for an electron
 *  of energy eps and momentum p in units of its mass. 1 - x = 1/(eps + p)^2 is formed
 *  directly: x itself tends to 1 at high energy. */
double DilogOfVelocity(double eps, double p) {
  const double log_sum     = std::log(eps + p); /* -ln(1 - x) = 2 ln(eps + p) */
  const double one_minus_x = 1.0 / ((eps + p) * (eps + p));
  if (one_minus_x >= 0.5) {
    return DilogOfLog(2.0 * log_sum);
  }
  /* Li2(x) = pi^2/6 - ln(x) ln(1 - x) - Li2(1 - x). */
  const double log_x = std::log1p(-one_minus_x);
  return _PI_ * _PI_ / 6.0 + 2.0 * log_x * log_sum - DilogOfLog(-log_x);
}

/** The zero-temperature radiative correction to a channel in which the electron (or
 *  positron) has energy eps and momentum p and the neutrino has energy w, all in units
 *  of the electron mass, with q = Q/m_e (handed over as ln 2q, which is the same for
 *  all of a table's integrands):
 *
 *      1 + alpha/(2 pi) [ S(eps, w) - 3 ln(m_p / 2Q) ] ,
 *
 *  S being Sirlin's universal function (Sirlin 1967; Pitrou et al. 2018, appendix
 *  B.6). The 3 ln(m_p/m_e) inside S and the subtracted 3 ln(m_p/2Q) leave 3 ln(2q),
 *  so the proton mass drops out. The constant factors that resum the leading
 *  logarithms (Czarnecki, Marciano and Sirlin 2004) are the same for every channel
 *  and for the free decay, and the normalisation to tau_n removes them.
 *
 *  The same factor multiplies a reaction and its reverse, which have the same eps and
 *  w, so detailed balance at a common temperature is untouched. */
double RadiativeFactor(double eps, double p, double w, double log_2q) {
  const double b = p / eps;
  /* R = atanh(b)/b, and atanh(b) = ln(eps + p) because eps^2 - p^2 = 1. Near
     threshold both this and the dilogarithm term are 0/0; their limits are 1 and 8. */
  const bool slow           = b < 1.0e-4;
  const double R            = slow ? 1.0 + b * b / 3.0 : std::log(eps + p) / b;
  const double dilog_over_b = slow ? 2.0 / (1.0 + b) * (1.0 + 0.5 * b / (1.0 + b))
                                   : DilogOfVelocity(eps, p) / b;
  /* ln(2w) is integrable at w = 0 and the Born weight w^2 removes it; a node never
     sits exactly there, but a floor keeps the logarithm finite if one ever does. */
  const double log_2w = std::log(2.0 * std::max(w, 1.0e-300));
  const double sirlin = 3.0 * log_2q - 0.75 + 4.0 * (R - 1.0) * (w / (3.0 * eps) - 1.5 + log_2w) +
                        R * (2.0 * (1.0 + b * b) + w * w / (6.0 * eps * eps) - 4.0 * b * R) -
                        4.0 * dilog_over_b;
  return 1.0 + kAlphaEM / (2.0 * _PI_) * sirlin;
}

/** What one channel needs besides the energies: the masses in units of the electron
 *  mass the rates are evaluated at, the photon temperature, and the switches. */
struct WeakKinematics {
  double log_2q      = 0.; /**< ln(2 Q / m_e) */
  double m_proton    = 0.; /**< m_p / m_e */
  double m_neutron   = 0.; /**< m_n / m_e */
  double temperature = 0.; /**< T_gamma / m_e, the nucleons' temperature */
  BbnWeakCorrections corrections;
};

/** The integrand of one channel over the electron energy eps (momentum p eps d eps):
 *
 *      p eps [ chi + chi_FM ] F_Coulomb R_radiative .
 *
 *  `to_proton` is the direction (n -> p or p -> n), `electron` says whether the charged
 *  lepton is an electron or a positron, w is the neutrino energy and `nu_incoming` says
 *  whether the neutrino is absorbed (its occupation enters) or emitted (its blocking
 *  factor does). `lepton_factor` is the electron's or positron's occupation or blocking
 *  factor, whichever the channel has.
 *
 *  chi = w^2 f_nu f_e is the Born weight. chi_FM is the correction of first order in
 *  1/m_N of Pitrou et al. 2018, section III.G and appendix B.3, in the form PRIMAT
 *  and PRyMordial code it, with a signed electron energy E and a signed neutrino
 *  energy e = E -+ q: negative
 *  energies stand for the particle on the other side of the reaction, where the
 *  occupation f(e) becomes the blocking factor 1 - f(-e). G_NK below is
 *  d^K/de^K [e^N f(e)], which is where the derivatives of the spectrum enter.
 *
 *  The Coulomb factor is on the channels with the electron and the proton on the same
 *  side: n + nu -> p + e-, the decay, and their reverses. A positron is always on the
 *  neutron's side, so its two channels have none (Pitrou et al., section III.E). */
double ChannelIntegrand(const WeakKinematics& kin,
                        bool to_proton,
                        bool electron,
                        double eps,
                        double w,
                        bool nu_incoming,
                        const BbnNeutrinoOccupation& nu,
                        double lepton_factor) {
  const double p = std::sqrt(std::max(eps * eps - 1.0, 0.0));
  /* The neutrino's occupation or blocking factor as a function of the signed energy e. */
  const double e  = nu_incoming ? w : -w;
  const double F0 = nu_incoming ? nu.f : 1.0 - nu.f;
  const double F1 = nu.d1;
  const double F2 = nu_incoming ? nu.d2 : -nu.d2;

  double chi = e * e * F0;
  if (kin.corrections.finite_mass) {
    const double sgnq = to_proton ? 1.0 : -1.0;
    /* The signed electron energy: positive when the charged lepton is produced (the
       electron of n -> p, the positron of p -> n), negative when it is absorbed. */
    const double en   = (electron == to_proton) ? eps : -eps;
    const double M    = to_proton ? kin.m_proton : kin.m_neutron;
    const double T    = kin.temperature;
    const double gA   = kAxialCoupling;
    const double norm = 1.0 + 3.0 * gA * gA;
    const double sg   = sgnq * gA;
    const double wm   = 2.0 * kWeakMagnetism * sg;
    const double f1   = ((1.0 + sg) * (1.0 + sg) + wm) / norm;
    const double f2   = ((1.0 - sg) * (1.0 - sg) - wm) / norm;
    const double f3   = (gA * gA - 1.0) / norm;
    const double sum  = f1 + f2 + f3;

    const double e2         = e * e;
    const double e3         = e2 * e;
    const double e4         = e2 * e2;
    const double G20        = e2 * F0;
    const double G30        = e3 * F0;
    const double G21        = 2.0 * e * F0 + e2 * F1;
    const double G31        = 3.0 * e2 * F0 + e3 * F1;
    const double G41        = 4.0 * e3 * F0 + e4 * F1;
    const double G22        = 2.0 * F0 + 4.0 * e * F1 + e2 * F2;
    const double G32        = 6.0 * e * F0 + 6.0 * e2 * F1 + e3 * F2;
    const double G42        = 12.0 * e2 * F0 + 8.0 * e3 * F1 + e4 * F2;
    const double p2         = p * p;
    const double mass_ratio = to_proton ? kin.m_neutron / kin.m_proton
                                        : kin.m_proton / kin.m_neutron;

    chi += f1 * G20 * p2 / (M * en) - f2 * G30 / M + sum * T / (2.0 * M) * (G42 + G22 * p2) +
           sum / (2.0 * M) * (G41 + G21 * p2) - (f1 + f2) * T / M * (G31 - G21 * p2 / en) -
           3.0 * f3 * T / M * G20 + f3 / (3.0 * M) * G31 * p2 / en +
           f3 * T / (3.0 * M) * G32 * p2 / en - sum * 1.5 * T * (1.0 - mass_ratio) * G21;
  }

  /* An electron is on the proton's side in both directions, a positron never. */
  double factor = electron ? eps * BetaTimesFermi(eps) : eps * p;
  if (kin.corrections.radiative) {
    factor *= RadiativeFactor(eps, p, w, kin.log_2q);
  }
  return factor * chi * lepton_factor;
}

}  // namespace

BbnWeakRates::BbnWeakRates(double tau_n_seconds,
                           double electron_mass_ratio,
                           int nodes,
                           BbnWeakCorrections corrections)
    : tau_n_(tau_n_seconds), m_e_(electron_mass_ratio * kElectronMassMeV),
      corrections_(corrections) {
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
         1/tau_n = K * Int_1^q d(eps) [the decay channel's integrand, in vacuum] ,
     which in the Born approximation is eps * beta F(eps) * (q - eps)^2 and carries
     the same corrections as the rates otherwise. Solving for K absorbs G_F, V_ud,
     the (1 + 3 g_A^2) factor and the constant part of the radiative correction into
     one measured number, which is why tau_n is the only weak-sector input. The
     integral is at the LABORATORY electron mass and at zero temperature. */
  WeakKinematics lab;
  lab.log_2q      = std::log(2.0 * kQ);
  lab.m_proton    = kProtonMassMeV / kElectronMassMeV;
  lab.m_neutron   = kNeutronMassMeV / kElectronMassMeV;
  lab.corrections = corrections_;
  const BbnNeutrinoOccupation vacuum;
  const double decay_integral = Integrate(1.0, kQ, [&](double eps) {
    return ChannelIntegrand(lab, true, true, eps, kQ - eps, false, vacuum, 1.0);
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
      [z_nu](double w) {
        /* Fermi-Dirac and its derivatives in w, through f (1 - f) so that nothing
           overflows. */
        BbnNeutrinoOccupation o;
        o.f              = Occupation(w * z_nu);
        const double f1f = o.f * (1.0 - o.f);
        o.d1             = -z_nu * f1f;
        o.d2             = z_nu * z_nu * f1f * (1.0 - 2.0 * o.f);
        return o;
      },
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
      [&f_nue, m_e](double w) {
        /* From MeV to units of the electron mass. */
        BbnNeutrinoOccupation o  = f_nue(w * m_e);
        o.d1                    *= m_e;
        o.d2                    *= m_e * m_e;
        return o;
      },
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

  WeakKinematics kin;
  kin.log_2q      = std::log(2.0 * q);
  kin.m_proton    = kProtonMassMeV / m_e_;
  kin.m_neutron   = kNeutronMassMeV / m_e_;
  kin.temperature = 1.0 / z;
  kin.corrections = corrections_;

  /* Occupations. f_e is evaluated at the electron/positron energy in T_gamma;
     f_nu, the caller's, at the neutrino energy. Keeping these as two separate
     functions makes it impossible to read one at the other's energy. */
  const auto f_e = [z](double eps) { return Occupation(eps * z); };

  const double e_span = kTail / z;

  /* ---- n -> p ------------------------------------------------------------ */

  /* (1) n + nu_e -> p + e-. Integrated over the neutrino energy w = eps - q. */
  const double i1 = Integrate(0.0, nu_span, [&](double w) {
    const double eps = w + q;
    return ChannelIntegrand(kin, true, true, eps, w, true, f_nu(w), 1.0 - f_e(eps));
  });

  /* (2) n + e+ -> p + nubar_e. No Coulomb factor: the positron is on the neutron's
     side. Integrated over t with eps = 1 + t^2: without the Coulomb factor the
     integrand starts as the momentum, sqrt(eps^2 - 1), and that square root at the
     threshold would cost the Gauss-Legendre rule three digits (2.6e-7 at T9 = 3 with
     256 nodes [M]). In t it is smooth. */
  const double i2 = Integrate(0.0, std::sqrt(e_span), [&](double t) {
    const double eps = 1.0 + t * t;
    const double w   = eps + q;
    return 2.0 * t * ChannelIntegrand(kin, true, false, eps, w, false, f_nu(w), f_e(eps));
  });

  /* (3) n -> p + e- + nubar_e, the decay channel, over the finite Dalitz range. */
  const double i3 = Integrate(1.0, q, [&](double eps) {
    const double w = q - eps;
    return ChannelIntegrand(kin, true, true, eps, w, false, f_nu(w), 1.0 - f_e(eps));
  });

  /* ---- p -> n : the exact reverses ---------------------------------------- */

  /* (1') p + e- -> n + nu_e. */
  const double j1 = Integrate(0.0, e_span, [&](double y) {
    const double eps = q + y;
    return ChannelIntegrand(kin, false, true, eps, y, false, f_nu(y), f_e(eps));
  });

  /* (2') p + nubar_e -> n + e+. No Coulomb factor and the same variable as in (2). */
  const double j2 = Integrate(0.0, std::sqrt(nu_span), [&](double t) {
    const double eps = 1.0 + t * t;
    const double w   = eps + q;
    return 2.0 * t * ChannelIntegrand(kin, false, false, eps, w, true, f_nu(w), 1.0 - f_e(eps));
  });

  /* (3') p + e- + nubar_e -> n, the inverse of decay. Tiny, but it is what makes
     the two directions satisfy detailed balance exactly at a common temperature
     in the Born approximation, which bbn_weak_test checks. */
  const double j3 = Integrate(1.0, q, [&](double eps) {
    const double w = q - eps;
    return ChannelIntegrand(kin, false, true, eps, w, true, f_nu(w), f_e(eps));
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
