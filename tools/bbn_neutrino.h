#pragma once

/** @file bbn_neutrino.h Energy transfer from the e+- plasma into the neutrinos.
 *
 *  Design: docs/superpowers/specs/2026-11-28-electron-mass-bbn-design.md
 *
 *  The momentum-averaged neutrino decoupling of Escudero, Jackson, Laine and
 *  Sandner (arXiv:2511.04747, the nudec_BSM_v2 code, GPL-3), in its mode with one
 *  temperature for all three flavours and no chemical potential. While the pairs
 *  annihilate the neutrinos are not quite decoupled, and take a small share of
 *  the entropy: that is ~0.034 of the 0.044 by which N_eff exceeds 3, the rest
 *  being the QED equation of state in bbn_plasma.h.
 *
 *  The rate is their eqs. (2.22)-(2.28) at mu = 0 and T_nue = T_numu:
 *
 *      d rho_nu / dt = (32 G_F^2 / pi^5) sum_{a = e, mu, tau} [
 *            (X_a f_a1 + Y_a f_a2) (T^9 - T_nu^9)
 *          + (7/4) (X_a f_s1 + Y_a f_s2) T^4 T_nu^4 (T - T_nu) ],
 *
 *  for annihilation into and scattering of neutrinos, with X_a = 4 (g_L^2 + g_R^2)
 *  and Y_a = 4 g_L g_R. The coefficients f(m_e/T) are their tabulation of the
 *  collision integrals with the full electron-mass dependence, read from a data
 *  file. Through them, and through the pairs' equation of state, the decoupling
 *  responds to the electron mass. */

#include <string>
#include <vector>

class BbnNeutrinoTransfer {
 public:
  /** @param rates_file         the coefficient table, bbn/neutrino_decoupling_rates.dat
   *  @param electron_mass_mev  m_e during decoupling */
  BbnNeutrinoTransfer(const std::string& rates_file, double electron_mass_mev);

  /** Energy per unit volume and time from the photon-pair plasma at T_gamma into
   *  all three flavours at the common T_nu, MeV^4 s^-1. Positive while the plasma
   *  is the hotter of the two. */
  double Rate(double T_gamma_mev, double T_nu_mev) const;

 private:
  double m_e_;
  double tau_step_ = 0.; /**< spacing of the uniform m_e/T grid */
  int n_           = 0;
  /** Interleaved per node: the annihilation and scattering combinations
   *  sum_a (X_a f_a1 + Y_a f_a2) and sum_a (X_a f_s1 + Y_a f_s2). */
  std::vector<double> values_;
  std::vector<double> second_; /**< spline second derivatives, same layout */
};
