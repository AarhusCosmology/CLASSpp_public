#include "bbn_plasma.h"

#include <cmath>

#include "bbn_nuclides.h"
#include "constants.h"
#include "quadrature.h"

namespace {

/** hbar*c in MeV cm, and the resulting (1 MeV)^3 in cm^-3. */
constexpr double kHbarCMeVcm = 1.973269804e-11;
const double kMeV3ToInvCm3   = 1.0 / (kHbarCMeVcm * kHbarCMeVcm * kHbarCMeVcm);

/** 1 MeV/c^2 in grams: 1e6 eV in joules, divided by c^2, times 1000 g/kg. */
const double kMeVToGram = 1.0e6 * _eV_ / (_c_ * _c_) * 1.0e3;

/** 1 MeV^4 in g/cm^3 -- the single place the natural-unit plasma meets cgs. */
const double kMeV4ToGramPerCm3 = kMeV3ToInvCm3 * kMeVToGram;

/** Newton's constant in cgs (cm^3 g^-1 s^-2), from the SI value CLASS uses. */
const double kNewtonCgs = _G_ * 1.0e3;

/** Riemann zeta(3), for the photon number density. */
constexpr double kZeta3 = 1.2020569031595942854;

}  // namespace

BbnPlasma::BbnPlasma(const BbnPlasmaOptions& options)
    : m_e_(options.electron_mass_mev), qed_(options.qed), u_(options.nodes), w_(options.nodes) {
  const int nodes    = options.nodes;
  const double u_max = options.u_max;
  std::vector<double> mu(nodes);
  std::vector<double> weight(nodes);
  quadrature_gauss_legendre(mu.data(), weight.data(), nodes, 1.0e-14);

  /* Map the [-1,1] rule onto [0, u_max]. */
  for (int i = 0; i < nodes; ++i) {
    u_[i] = 0.5 * u_max * (mu[i] + 1.0);
    w_[i] = 0.5 * u_max * weight[i];
  }
}

double BbnPlasma::RhoPhoton(double T_mev) {
  return (_PI_ * _PI_ / 15.0) * T_mev * T_mev * T_mev * T_mev;
}

double BbnPlasma::NumberDensityPhoton(double T_mev) {
  const double n_natural = 2.0 * kZeta3 / (_PI_ * _PI_) * T_mev * T_mev * T_mev;
  return n_natural * kMeV3ToInvCm3;
}

double BbnPlasma::RhoNeutrino(double T_nu_mev, double n_eff) {
  /* Per effective species (neutrino plus antineutrino, one helicity each):
     rho = 7/8 * 2 * pi^2/30 * T^4 = 7/8 * pi^2/15 * T^4. */
  const double t2 = T_nu_mev * T_nu_mev;
  return n_eff * (7.0 / 8.0) * (_PI_ * _PI_ / 15.0) * t2 * t2;
}

double BbnPlasma::HubbleFromRho(double rho_mev4) {
  const double rho_cgs = rho_mev4 * kMeV4ToGramPerCm3;
  return std::sqrt(8.0 * _PI_ * kNewtonCgs * rho_cgs / 3.0);
}

double BbnPlasma::InvCm3ToMeV3() {
  return 1.0 / kMeV3ToInvCm3;
}

BbnEmState BbnPlasma::ElectromagneticState(double T_mev) const {
  const double t2 = T_mev * T_mev;
  const double t3 = t2 * T_mev;
  const double t4 = t3 * T_mev;

  /* Photons: analytic. */
  BbnEmState state{};
  state.rho      = (_PI_ * _PI_ / 15.0) * t4;
  state.pressure = state.rho / 3.0;
  state.drho_dT  = 4.0 * state.rho / T_mev;

  /* Electron-positron pairs, four internal degrees of freedom (two spins, two
     charges), zero chemical potential:

        rho     = (2/pi^2) T^4 Int du u^2 eps       f(eps)
        p       = (2/pi^2) T^4 Int du u^4/(3 eps)   f(eps)
        drho/dT = (2/pi^2) T^3 Int du u^2 eps^2   (-f'(eps))

     with u = p/T and eps = sqrt(u^2 + z^2), z = m_e/T. All three share eps and
     the exponential, so they are accumulated in one pass. */
  const double z  = m_e_ / T_mev;
  const double z2 = z * z;

  double integral_rho = 0.0;
  double integral_p   = 0.0;
  double integral_c   = 0.0;

  /* The Fermi-Dirac integrals of the QED correction, 2511.04747 eqs. (D.16)-(D.20)
     without their 1/pi^2: k and K over the occupation, j and J over its slope,
     j' = dj/dtau over its curvature. */
  double sum_k  = 0.0;
  double sum_K  = 0.0;
  double sum_j  = 0.0;
  double sum_J  = 0.0;
  double sum_jp = 0.0;

  for (std::size_t i = 0; i < u_.size(); ++i) {
    const double u   = u_[i];
    const double u2  = u * u;
    const double eps = std::sqrt(u2 + z2);
    /* The occupation f = 1/(e^E + 1), its slope -f' = e^E/(e^E + 1)^2 and, for the
       QED part, e^E (1 - e^E)/(e^E + 1)^3, all from one exponential. Written in
       e^{-E}, they underflow instead of overflowing -- which matters because this
       translation unit is built with -ffast-math, where a materialised infinity is
       undefined rather than merely large. */
    const double e  = std::exp(-eps);
    const double d  = 1.0 + e;
    const double f  = e / d;
    const double fp = f / d;

    integral_rho += w_[i] * u2 * eps * f;
    integral_p   += w_[i] * u2 * u2 / (3.0 * eps) * f;
    integral_c   += w_[i] * u2 * eps * eps * fp;

    if (qed_) {
      const double curve  = -fp * (1.0 - e) / d;
      sum_k              += w_[i] * f / eps;
      sum_K              += w_[i] * u2 * f / eps;
      sum_j              += w_[i] * fp;
      sum_J              += w_[i] * u2 * fp;
      sum_jp             += w_[i] * curve / eps;
    }
  }

  const double prefactor  = 2.0 / (_PI_ * _PI_);
  state.rho              += prefactor * t4 * integral_rho;
  state.pressure         += prefactor * t4 * integral_p;
  state.drho_dT          += prefactor * t3 * integral_c;

  if (!qed_) {
    return state;
  }

  /* Once the pairs are gone the integrals underflow, and the correction with them;
     J also divides below. e^-700 is far below anything the plasma carries. */
  const double inv_pi2 = 1.0 / (_PI_ * _PI_);
  const double J       = sum_J * inv_pi2;
  if (!(J > 1.0e-280)) {
    return state;
  }
  const double k  = sum_k * inv_pi2;
  const double K  = sum_K * inv_pi2;
  const double j  = sum_j * inv_pi2;
  const double jp = z * sum_jp * inv_pi2;

  const double e2      = 4.0 * _PI_ * kAlphaEM;
  const double e3      = e2 * std::sqrt(e2);
  const double sqrt2pi = std::sqrt(2.0) * _PI_;
  const double sqrtJ   = std::sqrt(J);

  /* The pressure P = T^4 Pt(tau) and, per eqs. (D.9)-(D.15), the derivatives that
     give rho - 3P = -m_e T^3 dPt/dtau and d^2P/dT^2 = 2 T^2 G2(tau). */
  const double Pt  = e2 * (-0.5 * (1.0 / 3.0 + K) * K) + e3 * J * sqrtJ / (3.0 * sqrt2pi);
  const double dPt = e2 * (z * k * (1.0 / 6.0 + K)) + e3 * (-z * j * sqrtJ / (2.0 * sqrt2pi));
  const double G2  = e2 * (-(3.0 * J + 2.0 * (J + K) * (1.0 + 3.0 * J) + z2 * j * (1.0 + 6.0 * K)) /
                           12.0) +
                     e3 * ((8.0 * J + 5.0 * z2 * j - z2 * z * jp + z2 * z2 * j * (j / J) / 2.0) *
                           std::sqrt(J / 2.0) / (4.0 * _PI_));

  const double pressure  = t4 * Pt;
  const double trace     = -m_e_ * t3 * dPt;
  state.pressure        += pressure;
  state.rho             += trace + 3.0 * pressure;
  state.drho_dT         += 2.0 * t3 * G2;

  return state;
}
