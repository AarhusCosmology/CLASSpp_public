#pragma once

/** @file bbn_plasma.h Thermodynamics of the BBN plasma and the expansion rate.
 *
 *  Design: docs/superpowers/specs/2026-09-06-bbn-nuclear-network-design.md section 3,
 *  with the electron mass and the QED equation of state of
 *  docs/superpowers/specs/2026-11-28-electron-mass-bbn-design.md
 *
 *  CLASS's own background cannot be used here: it contains no electrons or
 *  positrons and pins T_gamma = T_cmb/a with a fixed N_eff at all times, so its H
 *  at T ~ MeV is wrong by a large factor. This is a self-contained plasma, with a
 *  rho_extra seam (see BbnExpansion) for anything the caller wants to add.
 *
 *  Units in this file: temperatures and energy densities in MeV and MeV^4,
 *  number densities in cm^-3, H in s^-1. The MeV^4 -> cgs conversion happens in
 *  exactly one place, HubbleFromRho().
 */

#include <vector>

#include "bbn_nuclides.h"

/** Thermodynamic state of the sector that is thermally COUPLED to the photons:
 *  photons plus electron-positron pairs. Baryons are added by the solver, which
 *  is the only thing that knows the composition. Neutrinos are not here: they are
 *  a separate fluid, which the solver couples to this one through the energy
 *  transfer of bbn_neutrino.h. */
struct BbnEmState {
  double rho;      /**< MeV^4 */
  double pressure; /**< MeV^4 */
  double drho_dT;  /**< MeV^3 */
};

/** How the photon-pair plasma is modelled. */
struct BbnPlasmaOptions {
  /** Electron mass in MeV. A varying-m_e cosmology changes it; the e+- pairs then
   *  annihilate at a different temperature. */
  double electron_mass_mev = kElectronMassMeV;

  /** Add the finite-temperature QED correction to the equation of state, to
   *  O(e^3). Off by default so that the plasma alone is the free gas the
   *  limit tests below check; the solver turns it on. */
  bool qed = false;

  int nodes    = 128;  /**< quadrature nodes for the e+- integrals */
  double u_max = 60.0; /**< upper limit in units of p/T; the integrand falls as e^{-u} */
};

/** Photon + electron-positron thermodynamics.
 *
 *  The electron-positron integrals are done by Gauss-Legendre quadrature on a
 *  fixed grid built once. The integrands are analytic in the integration
 *  variable, so the rule converges geometrically and a modest node count reaches
 *  machine precision; bbn_plasma_test measures that rather than assuming it.
 *
 *  The QED correction is the perturbative pressure of Escudero, Jackson, Laine
 *  and Sandner, arXiv:2511.04747 eqs. (4.1) and (D.9)-(D.22), as their
 *  nudec_BSM_v2 evaluates it at its default order:
 *
 *      P = T^4 [ P_0(tau) + e^2 P_2(tau) + e^3 P_3(tau) ],   tau = m_e/T,
 *      P_2 = -(1/2) (1/3 + K) K,        P_3 = J^{3/2} / (3 sqrt(2) pi),
 *
 *  with rho and d rho/dT from its first two temperature derivatives. K, k, J, j
 *  and j' are Fermi-Dirac integrals of tau, done on the same grid as the free
 *  pairs. It lowers the pressure by ~0.3% while the pairs are relativistic and
 *  vanishes with them; through the entropy it shares between photons and
 *  neutrinos it is worth ~+0.01 of N_eff. */
class BbnPlasma {
 public:
  explicit BbnPlasma(const BbnPlasmaOptions& options = {});

  /** Photons plus electron-positron pairs at photon temperature T (MeV).
   *
   *  The pairs are treated with zero chemical potential. The true value is set by
   *  charge neutrality and is of order the baryon-to-photon ratio, ~1e-9, so it
   *  is negligible in every quantity computed here. */
  BbnEmState ElectromagneticState(double T_mev) const;

  double ElectronMassMeV() const {
    return m_e_;
  }

  /** Energy density of Nnu effective neutrino species at temperature T_nu (MeV),
   *  thermal and without chemical potential. The caller owns T_nu: the solver
   *  heats it through the energy transfer of bbn_neutrino.h, or propagates it as
   *  1/a when the neutrinos are taken as instantaneously decoupled. */
  static double RhoNeutrino(double T_nu_mev, double n_eff);

  /** Photon energy density alone, MeV^4. */
  static double RhoPhoton(double T_mev);

  /** Photon number density, cm^-3. */
  static double NumberDensityPhoton(double T_mev);

  /** H in s^-1 from a total energy density in MeV^4. */
  static double HubbleFromRho(double rho_mev4);

  /** Conversion used by the solver to express baryon energy densities. */
  static double InvCm3ToMeV3();

 private:
  double m_e_;
  bool qed_;
  std::vector<double> u_; /**< quadrature abscissae in p/T */
  std::vector<double> w_; /**< quadrature weights */
};
