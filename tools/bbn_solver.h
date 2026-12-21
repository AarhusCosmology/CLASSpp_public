#pragma once

/** @file bbn_solver.h Primordial light-element abundances from a solved nuclear network.
 *
 *  Design: docs/superpowers/specs/2026-09-06-bbn-nuclear-network-design.md for the
 *  network; docs/superpowers/specs/2026-11-28-electron-mass-bbn-design.md for the
 *  electron mass, the neutrino decoupling and the QED plasma; and
 *  docs/superpowers/specs/2026-12-17-bbn-neutrino-stage-design.md for the split into
 *  a neutrino stage and a network that runs on it.
 *
 *  Two solves. The first, SolveNeutrinoDecoupling, follows the photon-pair plasma
 *  and the heated neutrinos without baryons, with the photon temperature as the
 *  independent variable, and hands over a neutrino stage (bbn_stage.h): the thermal
 *  history and the electron-neutrino spectrum in ln a. The second runs the nine
 *  abundances and the time on a stage, in ln a: the stage gives T_gamma and the
 *  energy density, the baryons are added to H, and eta follows from a T_gamma
 *  exactly. Any code that produces a stage can drive the network the same way.
 *
 *  The 2026-09-06 design solved everything as one coupled system, so that the
 *  nuclear back-heating of the plasma was structural. It measured that term at
 *  2.9e-10 in Y_p and 4.2e-9 in D/H, and the split gives it up.
 *
 *  This is a cosmology-free library: it takes numbers, not a CLASS module, so
 *  bbn_solver_test can drive it without constructing a Cosmology.
 */

#include <functional>
#include <string>
#include <vector>

#include "bbn_nuclides.h"
#include "bbn_stage.h"
#include "output_table.h"

struct BbnInput {
  double omega_b = 0.02242; /**< Omega_b h^2 */

  /** Radiation beyond the three Standard-Model neutrinos, in effective species,
   *  free-streaming since before the integration starts. With N_eff of the
   *  Standard Model taken as 3.046 this is the sBBN table's axis N_eff - 3.046. */
  double delta_neff = 0.0;

  double tau_n = 878.4;  /**< free neutron lifetime, s */
  double T_cmb = 2.7255; /**< photon temperature today, K */

  /** m_e during BBN over the laboratory value (a varying-m_e cosmology). It moves
   *  the weak rates, the pairs' annihilation and the neutrino decoupling; tau_n
   *  stays the laboratory lifetime. */
  double electron_mass = 1.0;

  /** Heat the neutrinos from the annihilating pairs (bbn_neutrino.h), rather than
   *  decoupling them instantaneously. Needs neutrino_rates_file. */
  bool neutrino_heating = true;
  /** The finite-temperature QED correction to the plasma (bbn_plasma.h). */
  bool qed_plasma = true;
  /** The zero-temperature radiative correction to the n <-> p rates (bbn_weak.h). */
  bool weak_radiative = true;
  /** The finite-nucleon-mass corrections to the n <-> p rates (bbn_weak.h). */
  bool weak_finite_mass = true;
  /** The decoupling rate coefficients; required when neutrino_heating is on. */
  std::string neutrino_rates_file;

  double T9_initial = 100.0;  /**< start of the integration, 10^9 K */
  double T9_final   = 0.01;   /**< end of the integration, 10^9 K */
  double tolerance  = 1.0e-8; /**< relative tolerance handed to the evolver */

  std::string rates_file; /**< path to the REACLIB data file; required */

  /** Samples of the decoupling's stage, evenly spaced in ln T_gamma. The network's
   *  splines of the thermal history and its weak-rate table are built on them. At
   *  least 4; bbn_solver_test measures what 512 costs against 2048. */
  int weak_table_points = 512;

  /** Momenta of the decoupling stage's spectrum, on a grid quadratic in the index up
   *  to y = a p = 60 (bbn_stage_test: 81 such points reproduce a heated Fermi-Dirac
   *  spectrum to 2.5e-9). */
  int stage_momenta = 101;

  /** Optional extra energy density in MeV^4 as a function of the scale factor,
   *  normalised to a = 1 at T9_initial.
   *
   *  The seam of section 8 of the network spec. It acts in the decoupling, whose H it
   *  joins, and so reaches the network through the stage. Left null, the expansion is
   *  Standard-Model plus whatever delta_neff asks for. Nothing in CLASS fills it. The
   *  history's t starts at 1/(2H), so it assumes that what rho_extra adds at
   *  T9_initial is radiation. */
  std::function<double(double a)> rho_extra;

  /** Rows of BbnResult::history, evenly spaced in ln T from T9_initial to T9_final.
   *  ndf15 interpolates to them rather than stepping to them, so they cost little
   *  (docs/superpowers/specs/2026-12-04-bbn-history-output-design.md). */
  int history_rows = 400;
};

struct BbnResult {
  /** The two candidate helium conventions, both reported.
   *
   *  They differ through the He4 binding energy by roughly half a percent, and
   *  spec section 6.1 deliberately declines to assert which one CLASS's YHe
   *  means -- the comparison against sBBN_2017.dat decides it. Reporting both
   *  keeps that an empirical question rather than a silent assumption. */
  double Yp_nucleon = 0.0; /**< 4 * Y_He4, the nucleon-number fraction */
  double Yp_mass    = 0.0; /**< rho_He4 / rho_b, the true mass fraction */

  double DoverH   = 0.0;
  double He3overH = 0.0; /**< includes tritium, which beta-decays to He3 */
  double Li7overH = 0.0; /**< includes Be7, which electron-captures to Li7 */
  double Li6overH = 0.0;

  double eta_final = 0.0; /**< baryon-to-photon ratio today */
  double eta10     = 0.0; /**< 10^10 * eta_final */
  double aT_ratio  = 0.0; /**< (aT)_final / (aT)_initial; (11/4)^(1/3) if instantaneous */
  /** N_eff of the three Standard-Model neutrinos at the end, (8/7)(11/4)^(4/3)
   *  rho_nu/rho_gamma: 3 exactly when they decouple instantaneously. */
  double neff_standard = 0.0;
  double time_final    = 0.0; /**< s, counted from T9_initial (history's t is cosmic time) */

  std::vector<double> abundances; /**< final Y_i = n_i/n_b, indexed by BbnNuclideIndex */

  /** The whole solve, history_rows rows in time order: z, t [s], T_g [K], T_nu/T_g,
   *  eta and the nine Y_i = n_i/n_b. T_nu is the temperature of a thermal spectrum
   *  with the stage's neutrino energy density. CLASS writes it as bbn.dat and classy returns it
   *  from get_bbn() (docs/superpowers/specs/2026-12-04-bbn-history-output-design.md). */
  OutputTable history{"BBN"};
};

/** The network on the momentum-averaged decoupling: SolveBbn(input, the stage of
 *  SolveNeutrinoDecoupling(input)). Throws on a malformed rate file or a failed
 *  integration. */
BbnResult SolveBbn(const BbnInput& input);

/** The network on a given stage. Of `input` it uses the baryon density, tau_n, T_cmb,
 *  the electron mass (in the weak rates), the temperature range, the tolerance, the
 *  rate file and the history rows; the rest made the stage, and is the stage's.
 *
 *  The stage must start at or above T9_initial. It may end before T9_final, and is
 *  then continued by free streaming, but only once the pairs are gone
 *  (m_e/T_gamma >= 20 at its last sample); otherwise the solve is refused. */
BbnResult SolveBbn(const BbnInput& input, const BbnNeutrinoStage& stage);

/** The neutrino decoupling alone: the plasma and the neutrinos from T9_initial to
 *  T9_final, without baryons or reactions, so no reaction-rate file is needed.
 *  Its N_eff is the network's, which is what CLASS shifts N_ur by when m_e varies. */
struct BbnDecoupling {
  double neff_standard = 0.0; /**< as in BbnResult */
  double aT_ratio      = 0.0; /**< as in BbnResult */
  /** weak_table_points samples, thermal neutrinos at the heated T_nu: what SolveBbn
   *  runs the network on. */
  BbnStageSamples stage;
};
BbnDecoupling SolveNeutrinoDecoupling(const BbnInput& input);
