#pragma once

/** @file bbn_density_matrix.h The neutrino density matrices through decoupling, after a
 *  standard hot big bang or a low reheating: the neutrino stage of the BBN network computed
 *  from the momentum-dependent 3x3 density matrices.
 *
 *  Design: docs/superpowers/specs/2026-12-18-density-matrix-stage-design.md
 *
 *  The equations are FortEPiaNO's (Gariazzo, de Salas and Pastor, arXiv:1905.11290; Bennett
 *  et al., arXiv:2012.02726; its notes, sections "Equations", "Collision integrals" and "Low
 *  reheating"), in its variables: x = m_e a, y = a p, z = a T_gamma and w, its comoving
 *  neutrino temperature. Each momentum node carries a 3x3 Hermitian rho(y) in the flavour
 *  basis, evolved by
 *
 *    drho/dx = sqrt(3 m_Pl^2 / (8 pi rho_tot)) { -i x^2/m_e^3 [H_eff, rho] + m_e^3/x^4 I[rho] },
 *
 *  with H_eff the vacuum mass matrix over 2y plus the charged-lepton and neutrino potentials,
 *  and I[rho] the collision integrals with full quantum statistics. z follows from energy
 *  conservation, and after a low reheating the decaying scalar adds its density to rho_tot
 *  and its heat to the photons.
 *
 *  What is in (see the spec's milestones): neutrino-electron and neutrino-neutrino collisions
 *  for all entries of rho, vacuum oscillations and the matter potentials, the scalar, and the
 *  finite-temperature QED corrections to order e^3 (without FortEPiaNO's optional log term). */

#include <vector>

#include "bbn_stage.h"
#include "evolver_options.h"

struct NeutrinoMatricesInput {
  int momenta    = 30;   /**< Gauss-Laguerre nodes below y_max */
  double y_max   = 20.0; /**< comoving momentum cut */
  double x_start = 0.01; /**< m_e a at the start: 51 MeV, or 0.51 GeV after a reheating */
  double x_end   = 35.0; /**< m_e a at the end; continued until m_e/T_gamma >= 25 */
  int samples    = 500;  /**< stage samples, log-spaced in x */
  double rtol    = 1.0e-5;

  /** Vacuum mixing, as FortEPiaNO's explanatory.ini: sin^2 of the angles, and the mass
   *  splittings in eV^2. No CP phase. */
  bool oscillations     = true;
  double sin2_theta12   = 0.307;
  double sin2_theta13   = 0.0218;
  double sin2_theta23   = 0.545;
  double dm21           = 7.53e-5;
  double dm31           = 2.5283e-3;
  bool matter_potential = true;

  /** Neutrino-electron collisions for the diagonal and for the off-diagonal entries. */
  bool nue_diagonal    = true;
  bool nue_offdiagonal = true;
  /** Neutrino-neutrino scattering and pair processes with the full density matrices, for all
   *  entries (FortEPiaNO's FULL_F_NU, fortepiano-opt's lopt_nunu_full). */
  bool nunu = true;
  /** The finite-temperature QED corrections to the e+- photon plasma, to order e^3 without the
   *  logarithmic term (FortEPiaNO's defaults ftqed_temperature_corr, ftqed_ord3 and
   *  ftqed_e_mth_leptondens): the energy density and the dz/dx coefficients G1, G2, and the
   *  electrons' thermal mass in the collisions and in the matter potential. */
  bool qed = true;

  /** radau5 gets the analytic Jacobian (false: it differences derivs with numjac). */
  bool analytic_jacobian = true;

  /** Worker threads for the kernels, the right-hand side and the Jacobian (CLASS's
   *  number_of_threads). The work is split without reductions across threads, so the result
   *  does not depend on the number. */
  int threads = 1;

  /** T_RH in MeV: the scalar decays at Gamma = 3 H(T_RH) ~ (T_RH/0.7 MeV)^2 s^-1, as in
   *  FortEPiaNO's low-reheating model. 0: no scalar, and the plasma starts in equilibrium. */
  double reheating_mev = 0.0;
};

struct NeutrinoMatricesResult {
  BbnStageSamples stage;      /**< from the photons' hottest sample on, for SolveBbn */
  double neff          = 0.0; /**< (8/7)(11/4)^{4/3} rho_nu/rho_gamma at the end */
  double me_over_t_end = 0.0; /**< m_e/T_gamma = x/z where it ended: at least 25 */
  std::vector<double> y;      /**< the momentum nodes */
  EvolverStats stats;
};

NeutrinoMatricesResult SolveNeutrinoMatrices(const NeutrinoMatricesInput& input);

/** For testing: integrate to x, then compare the analytic Jacobian there with central
 *  differences. Returns the largest |analytic - differenced| over all entries, each relative
 *  to the largest entry of its row (rows of very different scales are compared fairly). */
double NeutrinoMatricesJacobianError(const NeutrinoMatricesInput& input, double x);

/** The first n_nodes Gauss-Laguerre nodes (weight y^3 e^-y) below y_max, from the smallest
 *  rule that has that many, as FortEPiaNO chooses them (compute_Laguerre of quadrature.h);
 *  and the weights of int dy y^3 g(y) and of int dy g(y) on them. */
void NeutrinoMomentumGrid(int n_nodes,
                          double y_max,
                          std::vector<double>* y,
                          std::vector<double>* w_y3,
                          std::vector<double>* w_plain);
