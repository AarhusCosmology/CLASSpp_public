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

#include <array>
#include <functional>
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
  /** Integrate with ndf15 instead of radau5. Without a reheating it is about twice as fast, but only
   *  as accurate at an rtol of 1e-8 as radau5 at 1e-5. After a low reheating with the inverted
   *  ordering it can get stuck above order 2 (docs/superpowers/specs/
   *  2026-12-28-numerical-jacobian-design.md). exact_sample_every must be 0. */
  bool ndf15 = false;

  /** Vacuum mixing: sin^2 of the angles, and the mass splittings in eV^2. The best fit of
   *  NuFIT 7.0 (Esteban et al., arXiv:2612.27390, table 2, "with ATM-tables": Super-Kamiokande,
   *  IceCube and ORCA atmospheric data), normal ordering. Until 26.7.4 it was NuFIT 6.1's with
   *  SK atmospheric data (0.3088, 0.02248, 0.470, 7.537e-5, 2.511e-3), the input of the
   *  low-reheating project's fortepiano-opt (ini/low_reheating_project.ini). FortEPiaNO's
   *  example files have 0.307, 0.0218, 0.545, 7.53e-5 and 2.5283e-3; at T_RH = 3 MeV the change
   *  from those to NuFIT 6.1 moved N_eff by 4e-4. No CP
   *  phase: it acts in the mu-tau block, where all interactions are equal, so that it changes
   *  neither N_eff, the nu_e spectrum nor the mass-basis diagonal (Froustey, Pitrou & Volpe,
   *  arXiv:2008.01074, appendix F). */
  bool oscillations   = true;
  double sin2_theta12 = 0.3038;
  double sin2_theta13 = 0.02237;
  double sin2_theta23 = 0.480;
  double dm21         = 7.449e-5;
  double dm31         = 2.506e-3;

  /** Gauss-Legendre points on each of the (at most three) smooth pieces of the electron
   *  integral of nu nubar <-> e+ e- (fortepiano-opt's lopt_ann_quad, whose 8 this is: 5 give
   *  the same N_eff to 1e-6). 0: the electron momentum on the neutrino nodes, as FortEPiaNO,
   *  where the integral's end between two nodes and its kinks leave an error of 9.3/N^2 in
   *  N_eff at T_RH = 3 MeV, against 0.9/N^2 with this rule. */
  int annihilation_points = 8;
  /** Neutrino-neutrino scattering and pair processes with the full density matrices, for all
   *  entries (FortEPiaNO's FULL_F_NU, fortepiano-opt's lopt_nunu_full). */
  bool nunu = true;
  /** The finite-temperature QED corrections to the e+- photon plasma, to order e^3 without the
   *  logarithmic term (FortEPiaNO's defaults ftqed_temperature_corr, ftqed_ord3 and
   *  ftqed_e_mth_leptondens): the energy density and the dz/dx coefficients G1, G2, and the
   *  electrons' thermal mass in the collisions and in the matter potential. */
  bool qed = true;

  /** m > 0: every m-th sample of each leg is the end of a radau5 step, and the others are
   *  interpolated within at most m sample intervals (EvolverOptions::exact_sample_every;
   *  fortepiano-opt's lopt_out_steps, by Steen Hannestad). 0: the steps follow the error control
   *  alone. In fortepiano-opt the interpolated samples of z were up to 6e-6 off at rtol 1e-5, and 4
   *  brought them to 2e-7 for 2 to 6% more time. Here, with radau5's error in the RMS norm as in
   *  fortepiano-opt, they are 1.1e-6 and 4.1e-6 off for x > 10 at T_RH = 3 and 1 MeV without it,
   *  and 4 brings them to 2.3e-7 and 2.8e-7 for 20 to 28% more time; Y_p and D/H move by less
   *  than 1e-7 and 4e-7 (relative) either way [measured 2026-12-19, 50 momenta, normal ordering,
   *  against rtol 1e-7 with every sample a step end]. 1 makes every sample a step end, for
   *  references. */
  int exact_sample_every = 0;

  /** r > 0: the nu-e kernels are reused at a fixed x (fortepiano-opt's lopt_kern_reuse, by Steen
   *  Hannestad, whose project value 1e-5 this is). For each of the last eight x the kernels of two
   *  values of z are kept; a z equal to a kept one gets its kernels, and a z within r (relative) of
   *  both, and no further from either than twice their distance, gets the straight line through
   *  them, if the electrons' thermal mass lies on the same line to 1e-9. Newton's iterations, the
   *  step's end and the Jacobian's difference in z are all at one x with values of z that differ
   *  very little. 0: the kernels are calculated for each new (x, z). */
  double kernel_reuse = 1.0e-5;

  /** Worker threads for the kernels, the right-hand side and the Jacobian (CLASS's
   *  number_of_threads). The work is split without reductions across threads, so the result
   *  does not depend on the number. */
  int threads = 1;

  /** T_RH in MeV: the scalar decays at Gamma = 3 H(T_RH) ~ (T_RH/0.7 MeV)^2 s^-1, as in
   *  FortEPiaNO's low-reheating model. 0: no scalar, and the plasma starts in equilibrium. */
  double reheating_mev = 0.0;

  /** The radiation of other species, which joins the expansion rate: R(a) = a^4 rho(a) /
   *  rho_gamma,0 with CLASS's a (1 today), constant for radiation (N_eff of it times
   *  (7/8)(4/11)^{4/3}). Empty: none. It is placed with the photons' final comoving
   *  temperature z_end (SolveNeutrinoMatrices). Refused after a reheating: how much of it
   *  there was during the reheating depends on where it comes from, which R today does not
   *  say. */
  std::function<double(double a)> other_radiation;
  double T_cmb = 2.7255; /**< K, with z_end the map from the stage's a to CLASS's */
};

struct NeutrinoMatricesResult {
  BbnStageSamples stage;      /**< from the photons' hottest sample on, for SolveBbn */
  double neff          = 0.0; /**< (8/7)(11/4)^{4/3} rho_nu/rho_gamma at the end */
  double me_over_t_end = 0.0; /**< m_e/T_gamma = x/z where it ended: at least 25 */
  std::vector<double> y;      /**< the momentum nodes */
  EvolverStats stats;

  /** At the end of the stage: rho_aa for the flavours e, mu, tau, and the diagonal of
   *  U^+ rho U for the mass eigenstates 1, 2, 3, at the nodes y; and each eigenstate's N_eff,
   *  (8/7)(11/4)^{4/3} rho_i / rho_gamma. */
  std::array<std::vector<double>, 3> f_flavour;
  std::array<std::vector<double>, 3> f_mass;
  std::array<double, 3> neff_mass{};
  double z_end   = 0.0; /**< a T_gamma at the end */
  double z_other = 0.0; /**< the z_end that placed other_radiation in the last solve */
  int solves     = 0;   /**< solves of the matrices: 2 if the standard z_end missed */
  /** The nu-e kernels of the last solve: calculated, taken as kept, and from a straight line
   *  (NeutrinoMatricesInput::kernel_reuse). */
  long long kernels_calculated = 0;
  long long kernels_kept       = 0;
  long long kernels_line       = 0;
};

NeutrinoMatricesResult SolveNeutrinoMatrices(const NeutrinoMatricesInput& input);

/** The comoving temperature T_s of the Fermi-Dirac spectrum f_eq = 1/(e^{y/T_s} + 1) that divides
 *  the density matrices to give the solver's variables, for a reheating at reheating_mev (T_RH in
 *  MeV; 0: none). The tolerances take the variables rho/f_eq to be of order one at most.
 *
 *  Without a reheating T_s = 1, as in FortEPiaNO. After a low one the neutrinos are made by a plasma
 *  whose comoving temperature z ends well above 1, their spectrum falls as e^{-y/z}, and with
 *  T_s = 1 the variables grow as e^{y - y/z}: at T_RH = 0.5 MeV and x = 35 to 4e11 at y = 50,
 *  beside imaginary parts of the flavour coherences of 4 at the same node. The rounding error of
 *  the large entries is then above what radau5's Newton iteration asks of the small ones, and with
 *  y_max of 50 to 80 the step collapsed at T_RH < 1 MeV (found and cured by Steen Hannestad).
 *
 *  So T_s = max(1, 2.75 (T_RH/MeV)^(-1/3)), an upper bound of the final z. The scalar starts with
 *  the same comoving density at any T_RH and decays when H ~ Gamma ~ T_RH^2, so at a ~ T_RH^(-4/3)
 *  (matter domination), and z = a T there goes as T_RH^(-1/3): z_end (T_RH/MeV)^(1/3) is 2.61,
 *  2.67, 2.71, 2.67 and 2.39 at 0.1, 0.2, 0.5, 1 and 3 MeV [measured 2026-12-26]. It is not simply
 *  a large constant, because errors are absolute below f_eq: T_s = 5 moved N_eff by 2.3e-4 at
 *  30 MeV, where z ends at 0.75. */
double StateTemperature(double reheating_mev);

/** The mass ordering: which mass eigenstate is the lightest, and the mixing that goes with it. */
enum class NeutrinoOrdering { normal, inverted };

/** NuFIT 7.0's best fit for the ordering with ATM-tables (arXiv:2612.27390, table 2), into in's
 *  mixing. Normal: the defaults above. Inverted: sin^2 theta_12 = 0.3034, sin^2 theta_13 =
 *  0.02244, sin^2 theta_23 = 0.548, Delta m^2_21 = 7.437e-5 eV^2 and Delta m^2_32 = -2.505e-3
 *  eV^2, so Delta m^2_31 = -2.43063e-3 eV^2. Until 26.7.4 the inverted ordering had NuFIT 6.0's
 *  with SK atmospheric data (0.308, 0.02231, 0.550, 7.49e-5, -2.484e-3). */
void SetNeutrinoMixing(NeutrinoOrdering ordering, NeutrinoMatricesInput* in);

/** The smallest sum of the three masses (eV) that the splittings dm21 and dm31 (eV^2) allow:
 *  the lightest massless. dm31 > 0 is the normal ordering (m1 lightest), dm31 < 0 the inverted
 *  one (m3 lightest). */
double MinimalNeutrinoMassSum(double dm21, double dm31);

/** The masses m1, m2, m3 (eV) of the mass eigenstates whose sum is `sum` (eV), with the
 *  splittings dm21 and dm31 (eV^2; the ordering by the sign of dm31). Below the smallest sum
 *  the splittings cannot hold, and the smallest sum's masses are scaled down by sum / minimum,
 *  so that the masses go on continuously to zero at sum = 0. */
std::array<double, 3> NeutrinoMasses(double sum, double dm21, double dm31);

/** For testing: integrate to x, then compare the analytic Jacobian there with central
 *  differences. Returns the largest |analytic - differenced| over all entries, each relative
 *  to the largest entry of its row (rows of very different scales are compared fairly). */
double NeutrinoMatricesJacobianError(const NeutrinoMatricesInput& input, double x);

/** The first n_nodes Gauss-Laguerre nodes (weight y^3 e^-y) below y_max, from the smallest
 *  rule that has that many, as FortEPiaNO chooses them (GaussLaguerre of quadrature.h);
 *  and the weights of int dy y^3 g(y) and of int dy g(y) on them. */
void NeutrinoMomentumGrid(int n_nodes,
                          double y_max,
                          std::vector<double>* y,
                          std::vector<double>* w_y3,
                          std::vector<double>* w_plain);
