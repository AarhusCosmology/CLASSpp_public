/** @file precision.h Precision parameters and the enums they use. */
#ifndef CLASS_PRECISION_H
#define CLASS_PRECISION_H

#include <float.h>  // DBL_EPSILON
#include <string>

#include "constants.h"    // physics constants used in precision defaults
#include "errors.h"       // status codes
#include "evolver_erk.h"  // ErkControllerConfig, for erk_controller_config()

class FileContent;  // forward decl for precision::parse

/** parameters related to the precision of the code and to the method of calculation */

/**
 * list of evolver types for integrating perturbations over time
 */
enum class evolver_type {
  ndf15 = 1, /* stiff integrator. 0 was the legacy fixed-step Cash-Karp rk, now removed */
  rkdp45,    /* Dormand-Prince 4(5) explicit adaptive integrator */
  etd        /* exponential Rosenbrock (ETDRK4, Cox-Matthews); integrates a species-reported
             Jacobian DIAGONAL exactly, so a diagonal stiffness stops limiting
             the step at explicit cost. Available on the background and the
             perturbations; species that report no diagonal get the explicit
             scheme, since at diag = 0 the phi functions reduce ETDRK4 to
             classical RK4. Thermodynamics passes no diagonal.

             Worth it where a diagonal stiffness dominates, which on the dncdm_inv
             perturbations it does across the measured range (Gamma = 1e5 .. 1e9,
             1.2x to 4.9x faster than rkdp45). Elsewhere the diagonal is zero and
             this is RK4 with a per-step overhead, so it is opt-in per module. */
  ,
  tsit5 /* Tsitouras 5(4) explicit adaptive integrator. Same shape as rkdp45
           (7 stages, FSAL, 4th-order dense output) and driven by the same core
           in evolver_erk.cpp, so choosing between them changes the Butcher
           tableau and nothing else. */
};

/**
 * Different ways to present output files
 */

enum class file_format { class_format, camb_format };

/** Approximation scheme labels used as precision parameter defaults */

enum class tca_method {
  first_order_MB,
  first_order_CAMB,
  first_order_CLASS,
  second_order_CRS,
  second_order_CLASS,
  compromise_CLASS
};
enum class rsa_method { rsa_null, rsa_MD, rsa_MD_with_reio, rsa_none };
enum class rsa_idr_method { rsa_idr_none, rsa_idr_MD };
enum class ufa_method { ufa_mb, ufa_hu, ufa_CLASS, ufa_none };
enum class ncdmfa_method { ncdmfa_mb, ncdmfa_hu, ncdmfa_CLASS, ncdmfa_none };

/**
 * All precision parameters.
 *
 * Includes integrations
 * steps, flags telling how the computation is to be performed, etc.
 */
struct precision {
  std::string class_dir;

  /*
   * Background Quantities
   * */

  /**
   * Default initial value of scale factor used in the integration of background quantities.
   * For models like ncdm, the code may decide to start the integration earlier.
   */
  double a_ini_over_a_today_default = 1.e-14;
  /**
   * Default stepsize in conformal time for the background integration,
   * in units for the conformal Hubble time. dtau = back_integration_stepsize/aH
   *
   * This is NOT the integrator's step: background_solve_evolver drives the ODE to
   * tol_background_integration and has dense output, so this knob only sets how densely
   * the solution is SAMPLED into the stored table (background_module.cpp computes
   * bt_size_ = |ln a_ini| / back_integration_stepsize) and therefore how accurately every
   * later consumer can interpolate it. Its cost is dense-output reconstruction plus the
   * spline over bt_size_ rows, not integration work, which is why loosening it buys much
   * less than the row count suggests.
   *
   * #397 moved it 7e-3 -> 0.07 as part of the precision campaign; it is back at 7e-3 here,
   * because the 10x coarser table was not paying for itself. Measured, one thread, lensed
   * LCDM + mPk with one massive neutrino, five interleaved pairs: 1.089 s at 7e-3 against
   * 1.086 s at 0.07, i.e. 0.3% and inside the run-to-run spread. The bound is structural
   * rather than lucky -- background and thermodynamics together are 0.03 s of that 1.09 s
   * (0.02 s at 0.07), so no setting of this knob can be worth more than ~1% of a CMB run.
   * It goes the right way on accuracy at that price: 1.3e-4 on TT, 1.0e-3 on EE, 2.4e-4 on
   * P(k), with 7e-3 the finer of the two.
   *
   * What the coarser table did cost is paid by every consumer that interpolates the
   * background in ln a and inherits this spacing without being in a position to notice it.
   * DNCDM's reduced collision table was one: at 0.07 every Galerkin run in the hpc_prod
   * campaign diverged. That species now owns its own spacing (`dncdm<i>.dr_table_max_dlna`,
   * PR #413), but it was
   * not the only such consumer, merely the one that failed loudly.
   */
  double back_integration_stepsize = 7.e-3;
  /**
   * Tolerance of the background integration, giving the allowed relative integration error.
   * Passed to the evolver in background_solve_evolver(). The default is 1e-6 (not the
   * historical 1e-2): the removed legacy RK solver had no dense output, so the requested
   * output points capped the step size and the step count acted as the effective precision
   * knob; the evolver instead relies on this tolerance directly, so it must be tight.
   */
  double tol_background_integration = 1e-7;
  /**
   * The m/H at which an ultra-light axion (and NEDE's trigger) leaves the Klein-Gordon equation for
   * Passaglia & Hu's effective fluid (arXiv:2201.10238): their reference scheme, which matches the
   * cycle-averaged density to < 1e-3 at 10 and converges as (m/H)^-3. It must exceed 1, and
   * 1/H_over_m_NEDE for the trigger, whose phase the NEDE junction conditions read at the
   * transition. A later switch costs the background table rows per oscillation: at 10 the field
   * makes 10 rad per e-fold, 90 rows per period at back_integration_stepsize 7e-3.
   */
  double ula_switch_m_over_H = 10.;
  /**
   * Shooting for several unknowns (InputModule::DoShooting, Newton's method) stops once the
   * summed |Newton step| in the unknowns falls below this. Each unknown is measured in units of
   * its own seed's magnitude, so this is relative. One unknown (Brent's method, fzero_Brent)
   * converges on tol_shooting_deltaF alone. class_public's name and default.
   */
  double tol_shooting_deltax = 1e-4;
  /**
   * Shooting stops once the summed |residual| falls below this; for one unknown, only then.
   * Every residual is in the units the data see it in: Omega (fractions of the critical
   * density) for densities and budget closures, and 100*theta_s itself. class_public's name
   * and default.
   */
  double tol_shooting_deltaF = 1e-6;
  /**
   * Tolerance of the deviation of \f$ \Omega_r \f$ from 1 for which to start integration:
   * The starting point of integration will be chosen,
   * such that the Omega of radiation at that point is close to 1 within tolerance.
   * (Class starts background integration during complete radiation domination)
   */
  double tol_initial_Omega_r = 1.e-4;
  /**
   * Tolerance of relative deviation of the used non-cold dark matter mass compared to that which would give the correct density.
   * The dark matter mass is estimated from the dark matter density using a Newton-Method.
   * In the nonrelativistic limit, this could be estimated using M=density/number density
   */
  double tol_M_ncdm = 1.e-7;
  /**
   * Tolerance on the relative precision of the integration over
   * non-cold dark matter phase-space distributions in the synchronous gauge.
   * The convenience input key "tol_ncdm" sets both this and tol_ncdm_newtonian.
   * 0.0034 again since 2026-10-09: with 0.03 (2026-08-21 to 2026-10-09), together
   * with l_max_ncdm and ncdm_fluid_trigger_tau_over_tau_k, P(k) with massive
   * neutrinos was 3.8e-3 low at k = 5/Mpc (see
   * docs/superpowers/specs/2026-10-09-ncdm-precision-defaults-design.md).
   */
  double tol_ncdm_synchronous = 0.0034;
  /**
   * Tolerance on the relative precision of the integration over
   * non-cold dark matter phase-space distributions in the newtonian gauge.
   * Newtonian gauge needs a finer ncdm momentum grid than synchronous for the
   * same P(k) accuracy, hence the tighter default.
   */
  double tol_ncdm_newtonian = 9.05e-5;
  /**
   * Tolerance on the relative precision of the integration over
   * non-cold dark matter phase-space distributions during the background evolution.
   */
  double tol_ncdm_bg = 1.e-5;
  /**
   * Tolerance on the initial deviation of non-cold dark matter from being fully relativistic.
   * Using w = pressure/density, this quantifies the maximum deviation from 1/3. (for relativistic species)
   */
  double tol_ncdm_initial_w = 1.e-3;
  /**
   * 1: scale the metric drivers of the ncdm hierarchy (the dlnf0/dlnq terms) so that their
   * momentum sum equals the rho+p of the background grid, which is what the Einstein
   * equations see; 0: leave them to the quadrature. The quadrature misses that sum by
   * 2e-3 on the default synchronous grid and 2e-5 on the Newtonian one, so the species
   * does not conserve energy and momentum. That cost 2.9e-3 in TT at l < 20 for m = 1 eV,
   * and in Newtonian gauge, where the comoving density cancels to (k/aH)^2, 1.2% in P(k)
   * at k = 1e-5 h/Mpc (#497). ncdm_decay_dr is normalised too, on its single grid: the
   * spline derivative of its ln f misses the sum by enough on 16 trapezoid bins that the
   * gauges differed by 5% in TT (1.7e-3 now), and synchronous TT at l < 20 of a Gamma = 1e5,
   * 0.3 eV parent was 1.2e-3 off a 32-bin Laguerre grid (8e-6 now); 1.7% slower on one thread.
   * 0 until 2026-11-05.
   */
  int ncdm_driver_normalisation = 1;
  /**
   * Tolerance on the deviation of the conformal time of equality from the true value in 1/Mpc.
   */
  double tol_tau_eq = 1.e-6;
  /**
   * Minimum amount of cdm to allow calculations in synchronous gauge comoving with cdm.
   */
  double Omega0_cdm_min_synchronous = 1.e-10;
  /**
   * Big Bang Nucleosynthesis file path. The file specifies the predictions for
   * \f$ Y_\mathrm{He} \f$ for given \f$ \omega_b \f$ and \f$ N_\mathrm{eff} \f$.
   */
  std::string sBBN_file = "/bbn/sBBN_2017.dat";

  /**
   * Forward nuclear reaction rates for the solved BBN network, used when
   * `YHe = network` instead of the interpolation table above. Tables of the rate
   * against T9 or JINA REACLIB seven-parameter sets; see tools/bbn_rates.h. Reverse
   * rates are derived by detailed balance and are deliberately not expressible in
   * this file. Three files are shipped:
   *  - `/bbn/rates_primat2024.dat` (default): the twelve key reactions as the tables of
   *    PRIMAT's compilation, with d(p,gamma)He3 of Moscoso et al. (2021), which
   *    includes the LUNA measurement;
   *  - `/bbn/rates_pis2020.dat`: the same with the three deuterium reactions of
   *    PArthENoPE 3.0, for which D/H is 2.5% higher;
   *  - `/bbn/rates_reaclib.dat`: the REACLIB fits that were the default until version
   *    26.7, with d(p,gamma)He3 of Descouvemont et al. (2004), before LUNA.
   */
  std::string bbn_rates_file = "/bbn/rates_primat2024.dat";

  /**
   * Rate coefficients of the neutrino decoupling in the solved BBN network, and
   * of the N_eff shift a varying electron mass causes: the electron-mass factors
   * of Escudero, Jackson, Laine and Sandner (arXiv:2511.04747); see
   * tools/bbn_neutrino.h.
   */
  std::string neutrino_decoupling_rates_file = "/bbn/neutrino_decoupling_rates.dat";

  /*
   * Spectral distortions (DistortionsModule)
   */

  /** Green's function of the thermalisation; made by scripts/make_distortions_greens_function.py */
  std::string sd_greens_file = "/distortions/greens_function.dat";
  /** Matrices of the frequency hierarchy; made by scripts/make_frequency_hierarchy.py */
  std::string sd_hierarchy_file = "/distortions/frequency_hierarchy.dat";
  double sd_z_min               = 1.02e3; /**< last redshift at which heat counts */
  /** The same for the anisotropies, where the heat ends smoothly over the last e-fold. */
  double sd_z_min_anisotropies = 100.;
  /** perturb_sampling_stepsize while there is heat, for the anisotropies. */
  double sd_sampling_stepsize = 0.02;
  /** Last multipole of the distortions. They are followed while there is heat, also when the photons
   *  stream freely, where l_max_g = 12 would be too few. */
  int sd_l_max           = 25;
  double sd_z_max        = 5.e6; /**< first one; heat from before it only changes T_cmb */
  int sd_z_size          = 1000; /**< number of redshifts, uniform in ln(1+z) */
  double k_min_acc_diss  = 0.12; /**< smallest k of the acoustic waves that dissipate, 1/Mpc */
  double k_max_acc_diss  = 2.e5; /**< largest one; k_D at sd_z_max is 4e4 */
  double sd_k_per_decade = 50.;  /**< steps of the integral over k */

  /** Relative tolerance for the BBN network integration. */
  double tol_bbn_integration = 1.e-8;

  /**
   * Temperature in 10^9 K at which the BBN network starts.
   *
   * Must be well above weak freeze-out (T9 ~ 10) so that the initial n/p ratio
   * really is the equilibrium one; the abundances are insensitive to it above
   * that (measured: Y_p moves by 1e-6 between T9 = 100 and T9 = 1000).
   */
  double bbn_T9_initial = 100.;

  /** Temperature in 10^9 K at which the BBN network stops. */
  double bbn_T9_final = 0.01;

  /** Momenta of the neutrino density matrices of 'bbn_neutrinos = density_matrix': the
   *  Gauss-Laguerre nodes below bbn_density_matrix_y_max (tools/bbn_density_matrix.h). With
   *  the annihilation terms' own electron quadrature N_eff converges as 0.9/N^2 (fortepiano-opt,
   *  18 December 2026). 50 below y = 30, the default, are within 1.1e-5, 1.8e-4, 2.7e-4 and
   *  2e-5 of 74 below 30 at T_RH = 1, 2, 3 MeV and without a reheating [measured 2026-12-18],
   *  in the time 60 below 20 took; the neutron fraction then converges to about 1e-5. */
  int bbn_density_matrix_momenta = 50;

  /** The comoving momentum y = a p up to which the density matrices' nodes go. After a low
   *  reheating the photons' comoving temperature a T is larger (2.7 at the end for T_RH = 1 MeV,
   *  against 1.4 without), and with 20, FortEPiaNO's default, N_eff was 1.2% low at 1 MeV
   *  (0.238869 against 0.241829), 0.11% at 2 MeV and 0.01% at 3 MeV [measured 2026-12-18, as
   *  fortepiano-opt's report]. 30 is the default for all T_RH, so that the grid does not change
   *  with it. Below 1 MeV it leaves N_eff low, by 0.5%, 2.9% and 9% at 0.5, 0.3 and 0.2 MeV
   *  (2.5e-4 at most in absolute terms, and Y_p and D/H off by less than 3e-4 relative). For
   *  0.1% take 50 with 65 momenta at 0.5 and 0.3 MeV, and 60 with 72 at 0.2 MeV [measured
   *  2026-12-23]. */
  double bbn_density_matrix_y_max = 30.;

  /** Relative tolerance of the density matrices' radau5 integration, whose error is measured
   *  in the RMS norm. At 1e-5, N_eff, Y_p and D/H are within 8e-7 (relative) of a run at 1e-7,
   *  without a reheating and at T_RH = 3 MeV with either ordering, and at 1.5 and 1 MeV with the
   *  normal one. At 1.5 MeV with the inverted ordering they are within 5e-6, 3e-6 and 3e-6; at
   *  1 MeV a run at 1e-7 with that ordering did not end in 50 minutes [measured 2026-12-26]. */
  double tol_bbn_density_matrix = 1.e-5;

  /** m_e a where the density matrices start; 0 chooses 0.01 (51 MeV) in a standard history
   *  and 0.001 after a low reheating, FortEPiaNO's examples. A reheating must have heated the
   *  photons above bbn_T9_initial by then. */
  double bbn_density_matrix_x_start = 0.;

  /** m > 0: every m-th sample of the density matrices' stage is the end of a radau5 step
   *  (fortepiano-opt's lopt_out_steps; tools/bbn_density_matrix.h). 0, the default: steps by
   *  the error control alone, whose interpolated samples of z are within 1.1e-6 and 4.1e-6
   *  for x > 10 at T_RH = 3 and 1 MeV, which moves Y_p by less than 1e-7 and D/H by less
   *  than 4e-7 (relative); 4 brings them to 2.3e-7 and 2.8e-7 for 20 to 28% more time, and
   *  1 makes every sample a step end, for references [measured 2026-12-19]. The final values
   *  are step values either way. */
  int bbn_density_matrix_exact_samples = 0;

  /** The density matrices' nu-e kernels at a fixed x are reused for values of z within this
   *  relative distance, through the straight line between two calculated sets
   *  (tools/bbn_density_matrix.h; fortepiano-opt's lopt_kern_reuse, whose project value this
   *  is: a third of the kernels and 12 to 13% of its run time saved, its final values moved
   *  by at most 3e-9). 0: the kernels are calculated for each new z. */
  double bbn_density_matrix_kernel_reuse = 1.e-5;

  /*
   *  Thermodynamical quantities
   * */

  /**
   * The initial z for the recfast calculation of the recombination history, e.g. 10^4
   */
  double recfast_z_initial = 20000.;
  /**
   * Number of recfast integration steps, e.g. if this is 1.10^4 and the previous one is 10^4, the step will be Delta z = 0.5
   */
  int recfast_Nz0 = 20000;
  /**
   * If there is interacting DM, we want the thermodynamics table to
   * start at a much larger z, in order to capture the possible
   * non-trivial behavior of the dark matter interaction rate at early
   * times:
   *
   * - The new initial redshift will be thermo_z_initial_idm_dr
   *
   * - the highest redhsift will be sampled with thermo_Nz1_idm_dr values, and the step will be
   * Delta z = (thermo_z_initial_idm_dr-recfast_z_initial)/thermo_Nz1_idm_dr
   * For instance, if the previous value is 10^9 and this value is 10^4, then Delta z simeq 10^5
   *
   * - But the first interval after recfast_z_initial will be better
   * sampled with thermo_Nz2_idm_dr values, in order to ensure a smoother
   * transition from a small step to a large step. The intermediate
   * stepsize will then be
   * Delta z = (thermo_z_initial_idm_dr-recfast_z_initial)/thermo_Nz1_idm_dr/thermo_Nz1_idm_dr.
   * For instance, if the three values are (10^9, 10^4, 10^2), then the intermediate timestep is Delta z simeq 10^3
  */
  double thermo_z_initial_idm_dr = 1.0e9;
  int thermo_Nz1_idm_dr          = 10000;
  int thermo_Nz2_idm_dr          = 100;
  /**
   * Tolerance for thermodynamical integration. RECFAST now uses the shared evolver
   * interface with dense output, so this is a true ODE tolerance rather than a
   * legacy per-redshift-bin RK correction tolerance.
   */
  double tol_thermo_integration = 1.0e-7;
  /*
   * Recfast 1.4 switch parameters
   */
  int recfast_Heswitch =
      6; /**< from recfast 1.4, specifies how accurate the Helium recombination should be handled */
  double recfast_fudge_He =
      0.8472367977; /**< fudge factor for Peeble's equation coefficient of Helium: CAMB 2's CosmoRec refit (recfast 1.4: 0.86, see recfast_calibration) */

  /*
   * Recfast 1.5 parameters
   */
  int recfast_Hswitch =
      1; /**< from recfast 1.5, specifies how accurate the Hydrogen recombination should be handled */
  double recfast_fudge_H =
      1.14; /**< from recfast 1.4, fudge factor for Peeble's equation coeffient of Hydrogen */
  double recfast_delta_fudge_H =
      -0.015; /**< from recfast 1.5.2, increasing Hydrogen fudge factor if Hswitch is enabled */
  /* The six Gaussian constants of recfast 1.5's Peebles-prefactor fit, as refitted to CosmoRec
     by CAMB 2; recfast 1.5.2's own values (-0.14, 0.079, 7.28, 6.73, 0.18, 0.33) are
     recfast_calibration = planck. */
  double recfast_AGauss1 = -0.1395272483; /**< Gaussian Peeble prefactor fit, amplitude */
  double recfast_AGauss2 = 0.0729891952;  /**< Gaussian Peeble prefactor fit, amplitude */
  double recfast_zGauss1 = 7.2813061282;  /**< Gaussian Peeble prefactor fit, center */
  double recfast_zGauss2 = 6.7667038679;  /**< Gaussian Peeble prefactor fit, center */
  double recfast_wGauss1 = 0.1638966410;  /**< Gaussian Peeble prefactor fit, width */
  double recfast_wGauss2 = 0.2785834127;  /**< Gaussian Peeble prefactor fit, width */

  /*
   * RECFAST calibrated to CosmoRec (CAMB 2: Lewis, arXiv:2607.14854). The input
   * 'recfast_calibration' sets recfast_fudge_He, the six Gaussian constants above and this
   * switch as a group: 'cosmorec' (the default since 2026-10-08, as in CAMB 2: Lewis' refit
   * to a CosmoRec reference, x_e to 1.1e-4 through H and 7.8e-5 through He I recombination)
   * or 'planck' (RECFAST 1.5.2 as Planck used it, which ACT DR6 found no longer sufficient).
   * Why and how it was validated: docs/superpowers/specs/2026-09-30-act-dr6-precision-design.md;
   * why it is the default: docs/superpowers/specs/2026-10-08-hyrec-helium-cosmorec-design.md
   */
  bool recfast_He_rate_correction =
      true; /**< multiply dx_He/dz by CAMB 2's He I rate correction F_He (arXiv:2607.14854, 'Recombination model and calibration'), which carries CosmoRec's helium radiative transfer; part of recfast_calibration = cosmorec */

  /*
   * HYREC-2 calibrated to CosmoRec. HYREC-2's helium is a Peebles-type equation whose
   * 2^1P escape probability treats H I continuum absorption analytically; CosmoRec solves
   * the radiative transfer of the 584 A photons, which diffuse in frequency into the H I
   * wings and recombine helium faster. 'hyrec_calibration = cosmorec' multiplies HYREC-2's
   * dx_HeII/dlna by a rational function of the photon temperature fitted to CosmoRec, as
   * recfast_He_rate_correction does for RECFAST. 'cosmorec' is the default; 'none' is
   * HYREC-2 as distributed. See docs/superpowers/specs/2026-10-08-hyrec-helium-cosmorec-design.md.
   */
  bool hyrec_He_rate_correction =
      true; /**< multiply HYREC-2's helium rate by its CosmoRec calibration; set by hyrec_calibration */

  double recfast_z_He_1 = 8000.0; /**< from recfast 1.4, Starting value of Helium recombination 1 */
  double recfast_delta_z_He_1 =
      50.0; /**< Smoothing factor for recombination approximation switching, found to be OK on 3.09.10 */
  double recfast_z_He_2 = 5000.0; /**< from recfast 1.4, Ending value of Helium recombination 1 */
  double recfast_delta_z_He_2 =
      100.0; /**< Smoothing factor for recombination approximation switching, found to be OK on 3.09.10 */
  double recfast_z_He_3 = 3500.0; /**< from recfast 1.4, Starting value of Helium recombination 2 */
  double recfast_delta_z_He_3 =
      50.0; /**< Smoothing factor for recombination approximation switching, found to be OK on 3.09.10 */
  /* The ODE takes over from Saha where the Saha fraction falls to these values. 0.999 rather
     than RECFAST's 0.995: the true solution already lags Saha there by 1e-4 in x_e, and
     starting the ODE from the Saha value leaves a kink in x_e(z) that an earlier start
     removes; the integrators handle the extra stiffness at no measurable cost. The
     hydrogen value also stays below HYREC-2's TR_MAX (z ~ 1700). */
  double recfast_x_He0_trigger =
      0.999; /**< Saha fraction of HeII at which the helium ODE takes over */
  double recfast_x_H0_trigger =
      0.999; /**< Saha fraction of HII at which the hydrogen ODE takes over */
  double recfast_x_H0_trigger2 =
      0.999; /**< x_H below which RECFAST uses Peebles' C factor rather than 1; kept equal to recfast_x_H0_trigger */

  double recfast_H_frac =
      1.0e-3; /**< from recfast 1.4, specifies the time at which the temperature evolution is calculated by the more precise equation */

  double reionization_z_start_max = 50.0; /**< Maximum starting value in z for reionization */
  double reionization_sampling    = 0.01; /**< Sampling density in z during reionization */
  double reionization_optical_depth_tol =
      1.0e-4; /**< Relative tolerance on finding the user-given optical depth of reionization given a certain redshift of reionization */
  double reionization_start_factor =
      8.0; /**< Searching optical depth corresponding to the redshift is started from an initial offset beyond z_reionization_start, multiplied by reionization_width */

  int thermo_rate_smoothing_radius =
      10; /**< Smoothing in redshift of the variation rate of \f$ \exp(-\kappa) \f$, g, and \f$ \frac{dg}{d\tau} \f$ that is used as a timescale afterwards */

  std::string hyrec_path =
      "/hyrec/"; /**< Directory holding HYREC-2's data tables. HYREC-2 appends its own
                      file names (Alpha_inf.dat, R_inf.dat, fit_swift.dat,
                      two_photon_tables.dat), so it takes a directory rather than the
                      three individual paths CLASS used before. A missing trailing
                      separator is appended at parse time. */

  double k_min_tau0 =
      0.1; /**< number defining k_min for the computation of Cl's and P(k)'s (dimensionless): (k_min tau_0), usually chosen much smaller than one */

  double k_max_tau0_over_l_max =
      1.8; /**< number defining k_max for the computation of Cl's (dimensionless): (k_max tau_0)/l_max, usually chosen around two. Since v3.2.2, the separate full-Limber grid keeps CMB lensing accurate at high l, allowing the standard transfer grid to stop at 1.8 instead of 2.4. */
  double k_max_tau0_above_l_max =
      2500.; /**< the scalar CMB C_l's take k_max tau_0 = max(k_max_tau0_over_l_max l_max, l_max + this), with l_max the multipoles asked for (without the lensing headroom delta_l_max). Below l_max ~ 3000 the transfer functions carry power above k tau_0 = 1.8 l_max: with that alone, unlensed TT is 11% low at l = 200 for l_max_scalars = 200, and the lensed TT at the top of l_max_scalars = 2000 has twice the error. Above l_max ~ 3000 the damping tail removes it. See docs/superpowers/specs/2026-10-27-cmb-k-range-design.md. */
  double k_max_tau0_above_l_max_tensors =
      1500.; /**< the same for the tensor CMB C_l's: k_max tau_0 = max(k_max_tau0_over_l_max l_max_tensors, l_max_tensors + this). With 1.8 l_max alone tensor BB was 1%, 3% and 8% low at l = 200, 300 and 400 for l_max_tensors = 500, because the source of the gravitational waves is not damped and the Bessel tail above l carries its power. 1500 reaches the cut of the B transfer function (transfer_neglect_delta_k_T_b r_a(tau_rec) ~ 1400), which then sets the error: 1e-3, 2e-3 and 6e-3. 0 restores the old range. See docs/superpowers/specs/2026-11-27-tensor-vector-k-range-design.md. */
  double k_max_tau0_above_l_max_vectors =
      1500.; /**< the same for the vector CMB C_l's: with 1.8 l_max_vectors alone vector EE ('iso') was up to 5% off at l <= 450 for l_max_vectors = 500, 8% at l = 500; with 1500 every vector spectrum is within 1.4e-4, flat or curved. 0 restores the old range. */
  double k_step_sub =
      0.08; /**< step in k space, in units of one period of acoustic oscillation at decoupling, for scales inside sound horizon at decoupling */
  double k_step_super =
      0.002; /**< step in k space, in units of one period of acoustic oscillation at decoupling, for scales above sound horizon at decoupling */
  double k_step_transition =
      0.4; /**< dimensionless number regulating the transition from 'sub' steps to 'super' steps. Decrease for more precision. */
  double k_step_super_reduction =
      0.1; /**< the step k_step_super is reduced by this amount in the k-->0 limit (below scale of Hubble and/or curvature radius) */

  double k_per_decade_for_pk =
      10.0; /**< if values needed between kmax inferred from k_oscillations and k_kmax_for_pk, this gives the number of k per decade outside the BAO region*/

  double idmdr_boost_k_per_decade_for_pk =
      1.0; /**< boost factor for the case of DAO in idm-idr models */

  double k_per_decade_for_bao =
      70.0; /**< if values needed between kmax inferred from k_oscillations and k_kmax_for_pk, this gives the number of k per decade inside the BAO region (for finer sampling)*/

  double k_bao_center =
      3.0; /**< in ln(k) space, the central value of the BAO region where sampling is finer is defined as k_rec times this number (recommended: 3, i.e. finest sampling near 3rd BAO peak) */

  double k_bao_width =
      4.0; /**< in ln(k) space, width of the BAO region where sampling is finer: this number gives roughly the number of BAO oscillations well resolved on both sides of the central value (recommended: 4, i.e. finest sampling from before first up to 3+4=7th peak) */

  double start_small_k_at_tau_c_over_tau_h =
      0.0015; /**< largest wavelengths start being sampled when universe is sufficiently opaque. This is quantified in terms of the ratio of thermo to hubble time scales, \f$ \tau_c/\tau_H \f$. Start when start_largek_at_tau_c_over_tau_h equals this ratio. Decrease this value to start integrating the wavenumbers earlier in time. */

  double start_large_k_at_tau_h_over_tau_k =
      0.07; /**< largest wavelengths start being sampled when mode is sufficiently outside Hubble scale. This is quantified in terms of the ratio of hubble time scale to wavenumber time scale, \f$ \tau_h/\tau_k \f$ which is roughly equal to (k*tau). Start when this ratio equals start_large_k_at_tau_k_over_tau_h. Decrease this value to start integrating the wavenumbers earlier in time. */

  double start_vectors_at_omega_tau =
      0.01; /**< vector modes also start no later than om*tau equals this value (om as for start_isocurvature_at_omega_tau): V starts as V_0 (1 - c_H tau), c_H of the order of om (eq. 3.9 of 2410.03612). Decrease to start earlier in time. */

  double start_isocurvature_at_omega_tau =
      0.01; /**< non-adiabatic scalar modes (cdi, bi, nid, niv) also start no later than om*tau equals this value, om = a rho_m / sqrt(rho_r): their initial conditions are series in om*tau, whose error falls as (om*tau)^3 (cdi, bi) and (om*tau)^2 (nid). Decrease to start earlier in time. */

  /**
   * when to switch off tight-coupling approximation: first condition:
   * \f$ \tau_c/\tau_H \f$ > tight_coupling_trigger_tau_c_over_tau_h.
   * Decrease this value to switch off earlier in time.  If this
   * number is larger than start_sources_at_tau_c_over_tau_h, the code
   * returns an error, because the source computation requires
   * tight-coupling to be switched off.
   */
  double tight_coupling_trigger_tau_c_over_tau_h = 0.015;

  /**
   * when to switch off tight-coupling approximation:
   * second condition: \f$ \tau_c/\tau_k \equiv k \tau_c \f$ <
   * tight_coupling_trigger_tau_c_over_tau_k.
   * Decrease this value to switch off earlier in time.
   */
  double tight_coupling_trigger_tau_c_over_tau_k = 0.04;

  /** Tensor-mode counterparts of the two tight-coupling triggers above.
   *
   *  Kept separate because the two modes reach their closures differently: the
   *  scalar TCA selects one of tight_coupling_approximation's schemes, while the
   *  tensor closure is PhotonsSpecies::TensorTightCoupling(), which no input
   *  parameter selects.
   *
   *  The k-trigger stays at 0.01. Correcting the closure and carrying it to
   *  first order in tau_c (#398) made 0.04 eight times cheaper in accuracy than
   *  it was -- 14.0% -> 1.74% on BB over l = 100-300 against a converged
   *  reference -- but 0.01 still delivers 0.18% there, and loosening buys no
   *  measurable time: 0.5% on a tensor-only run at l_max_tensors = 1500, inside
   *  the noise. Tensors are cheap; there is nothing to trade the accuracy for. */
  double tight_coupling_trigger_tau_c_over_tau_h_ten = 0.015;
  double tight_coupling_trigger_tau_c_over_tau_k_ten = 0.01;

  /** The same two triggers for vector modes (class_public v3.4.3's values). Their tight
   *  coupling is first order too: the photon quadrupole follows the fluid velocity, eq. 3.32
   *  of 2410.03612. */
  double tight_coupling_trigger_tau_c_over_tau_h_vec = 0.015;
  double tight_coupling_trigger_tau_c_over_tau_k_vec = 0.01;

  double start_sources_at_tau_c_over_tau_h =
      0.008; /**< sources start being sampled when universe is sufficiently opaque. This is quantified in terms of the ratio of thermo to hubble time scales, \f$ \tau_c/\tau_H \f$. Start when start_sources_at_tau_c_over_tau_h equals this ratio. Decrease this value to start sampling the sources earlier in time. */

  int tight_coupling_approximation = static_cast<int>(
      tca_method::compromise_CLASS); /**< method for tight coupling approximation */

  double idm_dr_tight_coupling_trigger_tau_c_over_tau_k =
      0.01; /**< when to switch off the dark-tight-coupling approximation, first condition (see normal tca for full definition) */
  double idm_dr_tight_coupling_trigger_tau_c_over_tau_h =
      0.015; /**< when to switch off the dark-tight-coupling approximation, second condition (see normal tca for full definition) */

  /**
   * When to switch off the DRMD dark tight coupling: it holds while Gamma > this x aH. The
   * approximation is of zeroth order (theta_idm = theta_idr, no slip), so it misses the damping a
   * finite coupling gives the acoustic oscillations and must end while the coupling is very tight.
   * Below it the exact equations run, with the evolver restarted at every decade of Gamma/(aH)
   * (IDM_DRMD_IDR_DRMD_Species::ApproximationRegimeAt): without the restarts ndf15 kept the
   * Jacobian of the switch while Gamma died away, and the slip grew without bound.
   */
  double idm_drmd_tight_coupling_trigger_G_over_aH = 100000;
  int l_max_g =
      12; /**< number of momenta in Boltzmann hierarchy for photon temperature (scalar), at least 4 */
  int l_max_pol_g =
      10; /**< number of momenta in Boltzmann hierarchy for photon polarization (scalar), at least 4 */
  int l_max_dr =
      17; /**< number of momenta in Boltzmann hierarchy for decay radiation, at least 4 */
  int l_max_dr_col =
      -1; /**< highest multipole of the decay-radiation collision term, at least 2. It reads the parent's multipole of the same l, so it can reach no further than either hierarchy; -1 (default): as far as both reach, per species (#137). An explicit value beyond either is an error. */
  int l_max_dncdm_col =
      17; /**< max multipole receiving the DNCDM inverse-decay collision term; must be <= l_max_ncdm */
  int l_max_ur =
      17; /**< number of momenta in Boltzmann hierarchy for relativistic neutrino/relics (scalar), at least 4 */
  int l_max_idr =
      17; /**< number of momenta in Boltzmann hierarchy for interacting dark radiation */
  int l_max_ncdm =
      17; /**< number of momenta in Boltzmann hierarchy for non-cold relics (scalar), at least 4;
             17 again since 2026-10-09 (10 from 2026-08-21), see tol_ncdm_synchronous */
  int l_max_g_ten =
      5; /**< number of momenta in Boltzmann hierarchy for photon temperature (tensor), at least 4 */
  int l_max_pol_g_ten =
      5; /**< number of momenta in Boltzmann hierarchy for photon polarization (tensor), at least 4 */
  int l_max_g_vec =
      5; /**< number of momenta in Boltzmann hierarchy for photon temperature (vector), at least 4; one more in the TAM basis */
  int l_max_pol_g_vec =
      5; /**< number of momenta in Boltzmann hierarchy for photon polarization (vector), at least 4; one more in the TAM basis */
  int l_max_ur_vec =
      17; /**< number of momenta in the vector Boltzmann hierarchy of relativistic neutrinos/relics, at least 4 */

  double curvature_ini = 1.0; /**< initial condition for curvature for adiabatic */
  double entropy_ini   = 1.0; /**< initial condition for entropy perturbation for isocurvature */
  double gw_ini        = 1.0; /**< initial condition for tensor metric perturbation h */

  /**
   * default step \f$ d \tau \f$ for sampling the source function, in units of the timescale involved in the sources: \f$ (\dot{\kappa}- \ddot{\kappa}/\dot{\kappa})^{-1} \f$
   */
  double perturb_sampling_stepsize = 0.1;
  /**
   * Age fraction above which source sampling is twice as fine; 1.0 disables the
   * boost. It used to improve the low-l CMB lensing line-of-sight integral, which
   * the transfer module now samples with its own logarithmic late-time step
   * (cmb_lensing_sampling_factor, cmb_lensing_sampling_fraction).
   */
  double perturbations_sampling_boost_above_age_fraction = 1.;

  /**
   * control parameter for the precision of the perturbation integration,
   * IMPORTANT FOR SETTING THE STEPSIZE OF NDF15
   */
  double tol_perturb_integration = 0.0001;

  /**
   * Newtonian gauge only: modes with k below this multiple of a_0 H_0 are integrated at
   * tol_perturb_integration * (k / (this * a_0 H_0))^2, but not below 1e-10. On super-horizon
   * scales the Newtonian-gauge delta and 3aH theta/k^2 are of
   * order the potential and cancel to the comoving density, (k/aH)^2 smaller, so an
   * integration error of tol in them is an error of tol (aH/k)^2 in P(k): -18% at
   * k = 1e-5 h/Mpc for m_ncdm = 1 eV, 1.5e-3 for LambdaCDM (#497); now 5e-4 and 1.4e-4.
   * Costs 1-7% of a Newtonian P(k) run on one thread. 0 switches it off (until 2026-11-05).
   */
  double tol_perturb_newtonian_k_over_a0H0 = 5.;

  /**
   * cutoff relevant for controlling stiffness in the PPF scheme, X_max for
   * X = (c_Gamma k/aH)^2 cs2. It is necessary for explicit evolvers, not for
   * ndf15, but kept for both. Above X_max the closure takes Gamma's
   * quasi-static value S/(1 + X)^2, and between X_max/2 and X_max it blends
   * continuously into it (PpfComponent::Close); results do not depend on it
   * between 1e3 and 1e5 (P(k) to 4e-6). (CAMB uses a cutoff value of 30.)
   */
  double c_gamma_k_H_square_max = 1.0e3;

  /**
   * precision with which the code should determine (by bisection) the
   * times at which sources start being sampled, and at which
   * approximations must be switched on/off (units of Mpc)
   */
  double tol_tau_approx = 1e-6;

  /**
   * method for switching off photon perturbations
   */
  int radiation_streaming_approximation = static_cast<int>(rsa_method::rsa_MD_with_reio);

  /**
   * when to switch off photon perturbations, ie when to switch
   * on photon free-streaming approximation (keep density and thtau, set
   * shear and higher momenta to zero):
   * first condition: \f$ k \tau \f$ > radiation_streaming_trigger_tau_h_over_tau_k
   *
   * 45 since 2026-10-27 (class_public's value), 26 from 2026-08-21. At 26, with
   * neglect_CMB_sources_below_visibility = 0.008, lensed EE was 8.6e-3 off a converged reference
   * over l = 30-2500 (median of 160 LambdaCDM posterior draws), a significance of 2.3 sigma for a
   * cosmic-variance-limited measurement, and TE 4.5e-3 (1.05); 45 and 2e-3 take them to 1.1e-3
   * (0.73) and 1.6e-3 (0.41) for 2-3% on one thread. Most of the EE error was this trigger's: at 35
   * EE is 1.7e-3 (0.97). The cheap values had been chosen because they cancel part of another
   * error in the directions Planck constrains, mostly omega_b: on Planck PR4 CamSpec + low-l + ACT
   * DR6 lensing + DESI DR2 the cosmological bias goes from 0.090 to 0.168 sigma (LambdaCDM) and
   * 0.144 to 0.174 (w0wa), while the spread of delta chi^2 falls from 0.71 to 0.50. Most of that
   * other error was the cubic interpolation of the Bessel functions (see hyper_sampling_flat). See
   * docs/superpowers/specs/2026-10-27-precision-sync-design.md.
   */
  double radiation_streaming_trigger_tau_over_tau_k = 45.;

  /**
   * when to switch off photon perturbations, ie when to switch
   * on photon free-streaming approximation (keep density and theta, set
   * shear and higher momenta to zero):
   * second condition:
   */
  double radiation_streaming_trigger_tau_c_over_tau = 5.0;

  /**
   * method for dark radiation free-streaming approximation. On since 2026-12-30: it makes the
   * perturbations of runs with idr about 6 times faster. P(k) moves by 2e-5 for Delta N_eff = 0.34
   * and by up to 3e-4 for 3. Not used for a fluid, for nindex_idm_dr < 2, and while the radiation
   * scatters. See
   * docs/superpowers/specs/2026-12-30-dark-radiation-and-ncdm-evolver-defaults-design.md.
   */
  int idr_streaming_approximation = static_cast<int>(rsa_idr_method::rsa_idr_MD);
  double idr_streaming_trigger_tau_over_tau_k =
      50.0; /**< when to switch on dark radiation (idr) free-streaming approximation, first condition */
  double idr_streaming_trigger_tau_c_over_tau =
      10.0; /**< when to switch on dark radiation (idr) free-streaming approximation, second condition */

  int ur_fluid_approximation = static_cast<int>(
      ufa_method::ufa_CLASS); /**< method for ultra relativistic fluid approximation */

  /**
   * when to switch off ur (massless neutrinos / ultra-relativistic
   * relics) fluid approximation
   */
  double ur_fluid_trigger_tau_over_tau_k = 20.;

  int ncdm_fluid_approximation = static_cast<int>(
      ncdmfa_method::ncdmfa_CLASS); /**< method for non-cold dark matter fluid approximation */

  /**
   * when to switch off ncdm (massive neutrinos / non-cold
   * relics) fluid approximation. 31 again since 2026-10-09: at 15 (from 2026-08-21)
   * the switch came while neutrinos are still relativistic at k > 0.5/Mpc, see
   * tol_ncdm_synchronous.
   */
  double ncdm_fluid_trigger_tau_over_tau_k = 31.;

  /**
   * whether CMB source functions can be approximated as zero when
   * visibility function g(tau) is tiny. 2e-3 since 2026-10-27, 0.008 from 2026-08-21: at 0.008
   * it was half of the lensed EE error (see radiation_streaming_trigger_tau_over_tau_k); with the
   * trigger there at 45, 2e-3 is as accurate as class_public's 1e-3.
   */
  double neglect_CMB_sources_below_visibility = 2e-3;

  /**
   * The type of evolver to use: options are ndf15, rk, rkdp45 or etd.
   *
   * PER-MODULE, because the three callers do not want the same integrator. The
   * decaying-NCDM inverse-decay sector is the case that forced this: its
   * BACKGROUND Jacobian is genuinely dense (every parent momentum bin couples to
   * every daughter bin through the collision integral, so ndf15 abandons
   * sparsity and costs ~84x more than rkdp45 for answers agreeing to 4e-9
   * of the energy budget), while its PERTURBATION Jacobian stays sparse and
   * stiffness-limited, where an implicit method is the natural choice. With one
   * global setting that model cannot express its own best configuration.
   *
   * Input is an XOR: either the blanket `evolver` key, or any subset of
   * `evolver_background` / `evolver_thermodynamics` / `evolver_perturbations`
   * (unset members keep the default). Mixing the two is rejected rather than
   * silently resolved by a precedence rule -- see precision::parse.
   */
  evolver_type evolver_background     = evolver_type::ndf15;
  evolver_type evolver_thermodynamics = evolver_type::ndf15;
  evolver_type evolver_perturbations  = evolver_type::ndf15;

  /**
   * Collect explicit-RK step-acceptance histograms during the perturbations.
   *
   * Step COUNTERS are always collected -- they are a plain increment per step
   * into a per-call struct, so they cost nothing measurable. The histograms are
   * different: each step costs a log10 to find its bin, so they are opt-in. Only
   * the explicit Runge-Kutta evolvers produce them.
   */
  bool evolver_histograms = false;

  /**
   * Step-size controller, error norm and interpolant for the explicit embedded
   * pairs (rkdp45, tsit5). They do nothing for the other integrators.
   *
   *  rk_controller  0 = legacy    the historical control: an I controller with no
   *                               cap on how fast h may grow, which also grows h
   *                               on the step right after a rejection. Throws away
   *                               ~13% of its steps on LCDM + Mnu.
   *                 1 = capped    the same with a growth cap and no growth right
   *                               after a rejection. Measured worth almost nothing
   *                               on its own (13.7% -> 12.3% rejected).
   *                 2 = pi        Hairer/Gustafsson PI control. Rejections fall to
   *                               ~4.4% and, because the step sequence is smoother,
   *                               it delivers more accuracy per step than the extra
   *                               steps cost: ~9% cheaper at matched accuracy on
   *                               both C_l and P(k). Not the default because at a
   *                               FIXED tolerance it is 3.6% dearer for accuracy
   *                               nobody is short of -- realising its value means
   *                               loosening tol_perturb_integration with it, and
   *                               that knob is shared with ndf15, where the same
   *                               number means something ~45x different.
   *  rk_error_norm  0 = max norm of the scaled error (MATLAB ode45; historical)
   *                 1 = RMS norm (Hairer's DOPRI5)
   *  rk_interpolant 0 = the pair's own continuous extension, which is 4th order
   *                     over a 5th-order step
   *                 1 = quintic Hermite through the last three step ends, using
   *                     the values and the FSAL derivatives already in hand. One
   *                     order better for no extra derivative evaluations and no
   *                     change to the step sequence. THE DEFAULT, because a 4th-
   *                     order interpolant under a 5th-order step means the sources
   *                     CLASS stores are systematically one order worse than the
   *                     solution the error controller is protecting, and a user
   *                     has no way to see or fix that. Measured on LCDM + Mnu it
   *                     is 1.3-2.0x more accurate on lensed C_l at identical RHS
   *                     count and a wall-time difference inside the noise, and
   *                     P(k) is untouched (at z_pk = 0 it reads a single stored
   *                     tau, which is a step end either way).
   *  rk_output_stepping
   *                 0 = serve output points from the interpolant
   *                 1 = truncate h so every output point is a step end, which
   *                     never interpolates. A DIAGNOSTIC, not a setting: it is the
   *                     only way to separate interpolation error from accumulated
   *                     error, and it costs 1.31x at matched accuracy.
   *
   * rk_safety and rk_fac_min/rk_fac_max bound the step-size change factor and are
   * read by every controller including `legacy`. Note that rk_safety and
   * rk_pi_beta together fix the error ratio the controller settles at, so raising
   * safety is equivalent to loosening the tolerance rather than being free.
   *
   * They travel to the evolver with each call, in EvolverOptions::erk.
   */
  int rk_controller      = 0;
  int rk_error_norm      = 0;
  int rk_output_stepping = 0;
  int rk_interpolant     = 1;
  double rk_safety       = 0.8;
  double rk_fac_min      = 0.1;
  double rk_fac_max      = 5.0;
  double rk_pi_beta      = 0.04;

  /** The controller settings as the evolver wants them. Built here so the three
      callers do not each repeat the mapping. */
  ErkControllerConfig erk_controller_config() const {
    ErkControllerConfig c;
    c.kind            = static_cast<ErkControllerKind>(rk_controller);
    c.norm            = static_cast<EvolverErrorNorm>(rk_error_norm);
    c.output_stepping = static_cast<ErkOutputStepping>(rk_output_stepping);
    c.interpolant     = static_cast<ErkInterpolant>(rk_interpolant);
    c.safety          = rk_safety;
    c.fac_min         = rk_fac_min;
    c.fac_max         = rk_fac_max;
    c.pi_beta         = rk_pi_beta;
    return c;
  }

  /*
   * Primordial parameters
   * */

  double k_per_decade_primordial =
      10.0; /**< logarithmic sampling for primordial spectra (number of points per decade in k space) */

  double primordial_inflation_ratio_min =
      100.0; /**< for each k, start following wavenumber when aH = k/primordial_inflation_ratio_min */
  double primordial_inflation_ratio_max =
      1.0 /
      50.0; /**< for each k, stop following wavenumber, at the earliest, when aH = k/primordial_inflation_ratio_max */
  int primordial_inflation_phi_ini_maxit =
      10000; /**< maximum number of iteration when searching a suitable initial field value phi_ini (value reached when no long-enough slow-roll period before the pivot scale) */
  double primordial_inflation_bg_stepsize =
      0.1; /**< the longest integration step during inflation, in e-folds */
  double primordial_inflation_tol_integration =
      1.0e-6; /**< tolerance of the integration of the background and the modes during inflation */
  double primordial_inflation_attractor_precision_pivot =
      0.001; /**< targeted precision when searching attractor solution near phi_pivot */
  double primordial_inflation_attractor_precision_initial =
      0.1; /**< targeted precision when searching attractor solution near phi_ini */
  int primordial_inflation_attractor_maxit =
      10; /**< maximum number of iteration when searching attractor solution */
  double primordial_inflation_tol_curvature =
      1.0e-3; /**< for each k, stop following wavenumber, at the latest, when curvature perturbation R is stable up to to this tolerance */
  double primordial_inflation_aH_ini_target =
      0.9; /**< control the step size in the search for a suitable initial field value */
  double primordial_inflation_end_dphi =
      1.0e-10; /**< first bracketing width, when trying to bracket the value phi_end at which inflation ends naturally */
  double primordial_inflation_end_logstep =
      10.0; /**< logarithmic step for updating the bracketing width, when trying to bracket the value phi_end at which inflation ends naturally */
  double primordial_inflation_small_epsilon =
      0.1; /**< value of slow-roll parameter epsilon used to define a field value phi_end close to the end of inflation (doesn't need to be exactly at the end): epsilon(phi_end)=small_epsilon (should be smaller than one) */
  double primordial_inflation_small_epsilon_tol = 0.01; /**< tolerance in the search for phi_end */
  double primordial_inflation_extra_efolds =
      2.0; /**< a small number of efolds, irrelevant at the end, used in the search for the pivot scale (backward from the end of inflation) */

  /*
   * Transfer function parameters
   * */

  /* The C_l are computed at sampled multipoles, logarithmic steps of l_logstep at low l and then
     linear steps of l_linstep, and interpolated in between by the acoustic spline
     (include/acoustic_spline.h), which at a step of 50 is as accurate as the cubic spline at 30.
     50 since 2026-10-27, 40 before: against a converged reference on Planck PR4 CamSpec + low-l +
     ACT DR6 lensing + DESI DR2 (l_max_scalars 3000), the cosmological bias goes from 0.077 to
     0.090 sigma (LCDM) and 0.137 to 0.139 (w0wa), for 4% less time on one thread. See
     docs/superpowers/specs/2026-10-27-acoustic-l-interpolation-design.md. */
  int l_linstep =
      50; /**< linear step in l over which bessel and transfer functions are sampled, at high l */

  double l_logstep =
      1.12; /**< maximum spacing of values of l over which Bessel and transfer functions are sampled (so, spacing becomes linear instead of logarithmic at some point) */

  double hyper_x_min =
      1.0e-5; /**< flat case: lower bound on the smallest value of x at which we sample \f$ \Phi_l^{\nu}(x)\f$ or \f$ j_l(x)\f$ */
  /* 12 since 2026-10-27, 8 before. The flat-space Bessel functions are interpolated by cubic
     Hermite polynomials; at 8 points per period their error took the CMB transfer functions a few
     1e-4 low across the 2nd-4th acoustic peaks, which Planck reads as a shift of omega_b. With
     radiation_streaming_trigger_tau_over_tau_k at its accurate value, 12 takes the cosmological
     bias on Planck PR4 CamSpec + low-l + ACT DR6 lensing + DESI DR2 from 0.168 to 0.138 sigma
     (LCDM) and 0.174 to 0.144 (w0wa) for 1-2% on one thread; quintic interpolation removes the
     error at 6 points but costs 10% in the transfer kernel as it stands. See
     docs/superpowers/specs/2026-10-27-precision-sync-design.md. */
  double hyper_sampling_flat =
      12.0; /**< flat case: number of sampled points x per approximate wavelength \f$ 2\pi \f$, should remain >7.5 */
  double hyper_sampling_curved_low_nu =
      8.0; /**< open/closed cases: number of sampled points x per approximate wavelength \f$ 2\pi/\nu\f$, when \f$ \nu \f$ smaller than hyper_nu_sampling_step. Equal to hyper_sampling_flat until 2026-10-27, when the flat case went to 12 for the error of its cubic interpolation; these wavenumbers are interpolated at order 6. Below 8 the low-l spectra lose accuracy at no saving in time (see docs/superpowers/specs/2026-09-08-limber-effective-multipole-design.md) */
  double hyper_sampling_curved_high_nu =
      3.0; /**< open/closed cases: number of sampled points x per approximate wavelength \f$ 2\pi/\nu\f$, when \f$ \nu \f$ greater than hyper_nu_sampling_step. Deliberately below the >7.5 floor that hyper_sampling_flat documents, and it does cost accuracy: the nu in (hyper_nu_sampling_step, hyper_flat_approximation_nu) band slides down in q as \f$ K \to 0 \f$ until it carries the low-l power, so raising this to 8 buys 15x/51x/420x on \f$ C_l^{\phi\phi} \f$ at l<=10 for Omega_k = -1e-4/-1e-5/-1e-6, and 23% on \f$ C_l^{EE} \f$ at -1e-6. It buys nothing measurable at |Omega_k| >= 0.01 while costing +52% there (closed; +12% open), and a linearly sampled MCMC almost never visits |Omega_k| < 1e-4, so 3.0 is kept: speed at the expense of very nearly flat models. Raise it if you take numerical dC_l/dOmega_k with a step below ~1e-4. See docs/superpowers/specs/2026-09-08-limber-effective-multipole-design.md */
  double hyper_nu_sampling_step =
      1000.0; /**< open/closed cases: value of nu at which sampling changes  */
  double hyper_phi_min_abs =
      1e-8; /**< small value of Bessel function used in calculation of first point x (\f$ \Phi_l^{\nu}(x) \f$ equals hyper_phi_min_abs) */
  double hyper_x_tol = 1.0e-4; /**< tolerance parameter used to determine first value of x */
  double hyper_flat_approximation_nu =
      4000.0; /**< value of nu below which the flat approximation is used to compute Bessel function */

  double q_linstep = 0.45;
  /**< asymptotic linear sampling step in q space, in units of \f$ 2\pi/r_a(\tau_rec) \f$
       (comoving angular diameter distance to recombination), very important for CMB */

  double q_logstep_spline = 400.;
  /**< initial logarithmic sampling step in q space, in units of \f$ 2\pi/r_a(\tau_{rec})\f$
       (comoving angular diameter distance to recombination), very important for CMB and LSS */

  double q_logstep_open = 6.0;
  /**< in open models, the value of q_logstep_spline must be decreased according to curvature.
       Increasing this number will make the calculation more accurate for large positive
       Omega_k */

  double q_logstep_trapzd = 20.0;
  /**< initial logarithmic sampling step in q space, in units of \f$ 2\pi/r_a(\tau_{rec}) \f$
       (comoving angular diameter distance to recombination), in the case of small q's in the
       closed case, for which one must use trapezoidal integration instead of spline (the
       number of q's for which this is the case decreases with curvature and vanishes in the
       flat limit) */

  double q_numstep_transition = 250.0;
  /**< number of steps for the transition from q_logstep_trapzd steps to q_logstep_spline steps
       (transition must be smooth for spline) */

  double q_logstep_limber =
      1.1; /**< logarithmic q-step ratio for the separate full-Limber CMB lensing grid. Accepted as a default, but it is coarse: against a converged 1.01 grid this leaves ~3.1e-3 in \f$ C_l^{\phi\phi} \f$ in every geometry, flat included, converging as O(h^2) (7.4e-4 at 1.05, 1.5e-4 at 1.02). Tighten it if you need lensing-potential accuracy better than a few 0.1%. See docs/superpowers/specs/2026-09-08-limber-effective-multipole-design.md */
  double k_max_extrapolated =
      70.; /**< the linear sources are continued past the last perturbation mode up to this k (1/Mpc) by AsymptoticExtrapolation, and trusted there: halofit and HMcode decide up to which redshift they are computable from it, and the full-Limber CMB lensing source is continued to it, times the non-linear correction there. 0 trusts only the computed modes, as before 2026-10-21. See docs/superpowers/specs/2026-10-21-lensing-source-extrapolation-design.md */
  double k_max_limber_over_l_max_scalars =
      0.0005; /**< full-Limber perturbation source cutoff k_max/l_max_scalars in 1/Mpc */

  /* Scalar CMB transfer functions are set to zero for l < (k - delta_k(l)) r_a(tau_rec): beyond
     that k the source only meets the oscillating tail of the Bessel function. The margin grows
     with l, delta_k(l) = transfer_neglect_delta_k_S_X sqrt(l / (l + transfer_neglect_l_half_S_X)),
     because at low l the integrand dies off within a small part of the k range a constant cut
     keeps. Set to the margin each type needs to keep its C_l within 1e-4, for l <= 4000; an
     l_half of 0 makes the cut constant again, as it was until 2026-10-21. See
     docs/superpowers/specs/2026-10-21-transfer-neglect-per-l-design.md. */
  double transfer_neglect_delta_k_S_t0 =
      0.19; /**< for the temperature source T0 of the scalar mode, the high-l margin delta_k in 1/Mpc: for l < (k-delta_k(l)) r_a(tau_rec), the transfer function is set to zero */
  double transfer_neglect_delta_k_S_t1 =
      0.05; /**< same for temperature source function T1 of scalar mode */
  double transfer_neglect_delta_k_S_t2 =
      0.15; /**< same for temperature source function T2 of scalar mode */
  double transfer_neglect_delta_k_S_e =
      0.165; /**< same for polarization source function E of scalar mode */
  double transfer_neglect_l_half_S_t0 =
      50.; /**< for the temperature source T0 of the scalar mode, the l at which the margin is delta_k/sqrt(2); 0 keeps it at delta_k for every l */
  double transfer_neglect_l_half_S_t1 = 20.;  /**< same for T1 of scalar mode */
  double transfer_neglect_l_half_S_t2 = 100.; /**< same for T2 of scalar mode */
  double transfer_neglect_l_half_S_e  = 400.; /**< same for E of scalar mode */
  double transfer_neglect_delta_k_V_t1 =
      1.0; /**< same for temperature source function T1 of vector mode */
  double transfer_neglect_delta_k_V_t2 =
      1.0; /**< same for temperature source function T2 of vector mode */
  double transfer_neglect_delta_k_V_e =
      1.0; /**< same for polarization source function E of vector mode */
  double transfer_neglect_delta_k_V_b =
      1.0; /**< same for polarization source function B of vector mode */
  double transfer_neglect_delta_k_T_t2 =
      0.2; /**< same for temperature source function T2 of tensor mode */
  double transfer_neglect_delta_k_T_e =
      0.25; /**< same for polarization source function E of tensor mode */
  double transfer_neglect_delta_k_T_b =
      0.1; /**< same for polarization source function B of tensor mode */

  double transfer_neglect_late_source =
      1200.0; /**< value of l above which the CMB polarisation sources are neglected at late time; the temperature keeps its late sources, which hold the late ISW effect */

  double l_switch_limber =
      30.; /**< when to use the Limber approximation for project gravitational potential cl's */
  double cmb_lensing_sampling_factor =
      1.; /**< logarithmic time step of the CMB lensing line-of-sight integral at late times, Delta tau = (tau0-tau) cmb_lensing_sampling_factor / min(l_switch_limber, l_max_scalars). Decrease for more precision. */
  double cmb_lensing_sampling_fraction =
      0.001; /**< the CMB lensing source is sampled until tau = (1-cmb_lensing_sampling_fraction) tau0 (closer to us, it does not contribute). Decrease for more precision. */
  // For density Cl, we recommend not to use the Limber approximation
  // at all, and hence to put here a very large number (e.g. 10000); but
  // if you have wide and smooth selection functions you may wish to
  // use it; then 100 might be OK
  double l_switch_limber_for_nc_local_over_z =
      100.0; /**< when to use the Limber approximation for local number count contributions to cl's (relative to central redshift of each bin) */
  // For terms integrated along the line-of-sight involving spherical
  // Bessel functions (but not their derivatives), Limber
  // approximation works well. High precision can be reached with 2000
  // only. But if you have wide and smooth selection functions you may
  // reduce to e.g. 30.
  double l_switch_limber_for_nc_los_over_z =
      30.0; /**< when to use the Limber approximation for number count contributions to cl's integrated along the line-of-sight (relative to central redshift of each bin) */

  double selection_cut_at_sigma =
      5.0; /**< in sigma units, where to cut gaussian selection functions */
  double selection_sampling =
      50.0; /**< controls sampling of integral over time when selection functions vary quicker than Bessel functions. Increase for better sampling. */
  double selection_sampling_bessel =
      20.0; /**< controls sampling of integral over time when selection functions vary slower than Bessel functions. Increase for better sampling. IMPORTANT for lensed contributions. */
  double selection_sampling_bessel_los =
      20.0; /**< controls sampling of integral over time when selection functions vary slower than Bessel functions. This parameter is specific to number counts contributions to Cl integrated along the line of sight. Increase for better sampling */
  double selection_sampling_bessel_min =
      1.; /**< for evenly spaced time samplings (number counts, galaxy lensing): minimum number of sampled points per radian of the Bessel functions j_l(q(tau0-tau)) for computing a line-of-sight integral. Above the corresponding q, the sampled Bessel function stops oscillating and the trapezoidal sum aliases; the Limber approximation is used instead. Results are identical between Nyquist (1/pi) and 1. */
  double selection_tophat_edge =
      0.1; /**< controls how smooth are the edge of top-hat window function (<<1 for very sharp, 0.1 for sharp) */

  /*
   * Nonlinear module precision parameters
   * */

  double sigma_k_per_decade =
      80.; /**< logarithmic stepsize controlling the precision of integrals for sigma(R,k) and similar quantitites */

  double nonlinear_min_k_max =
      2.0; /**< with halofit or HMcode, the perturbation modes are computed at least up to this k (1/Mpc); the P(k,z) output is still limited by P_k_max. Beyond the last mode the linear spectrum is continued (k_max_extrapolated). 5/Mpc until 2026-10-21; at 2/Mpc P_NL stays within 6e-4 of modes solved to 70/Mpc up to z = 3, at 1/Mpc it is 4e-3 off at z = 3. The continuation assumes the sources have their high-k form above a third of this k: true for cold dark matter, baryons, dark energy and massive neutrinos (tested to 0.2 eV each, and 1 eV within 2e-3), but not near a free-streaming cutoff. A species whose cutoff lies there (thermal warm dark matter of 0.1 to 7 keV) has its modes solved up to k_max_extrapolated instead, by itself: with 1 keV as a quarter of the dark matter, P_NL at z = 3 was 5e-2 off at 2/Mpc. See docs/superpowers/specs/2026-10-21-lensing-source-extrapolation-design.md and 2026-10-22-nonlinear-followups-design.md */

  /** parameters relevant for HALOFIT computation */

  double halofit_min_k_nonlinear =
      1.0e-4; /**< value of k in 1/Mpc below which non-linear corrections will be neglected */

  double halofit_min_k_max = 2.0; /**< DEPRECATED: should use instead nonlinear_min_k_max */

  double halofit_kR_max = 5.0;
  /**< halofit's sigma integrals use a Gaussian window exp(-(kR)^2), and are integrated until
       kR reaches this value, extrapolating the linear P(k) above the computed k_max if needed.
       sigma itself converges by kR ~ sqrt(-log(halofit_sigma_precision)) ~ 1.7, but the third
       integral carries a weight 4(kR)^2(1-(kR)^2) whose (kR)^4 term needs kR ~ 4 (measured;
       CAMB uses 4 for its top-hat). Truncating there biases the curvature C and through it
       P_nl. */

  double halofit_k_per_decade = 80.0;
  /**< halofit needs to evaluate integrals (linear power spectrum times some kernels). They are
       sampled using this logarithmic step size. */

  double halofit_sigma_precision = 0.05;
  /**< a smaller value will lead to a more precise halofit result at the *highest* redshift at
       which halofit can make computations, at the expense of requiring a larger k_max; but
       this parameter is not relevant for the precision on P_nl(k,z) at other redshifts, so
       there is normally no need to change it */

  double halofit_tol_sigma = 1.0e-6;
  /**< tolerance required on sigma(R) when matching the condition sigma(R_nl)=1, which defines
       the wavenumber of non-linearity, k_nl=1./R_nl */

  double pk_eq_z_max = 5.0;    /**< Maximum z for the pk_eq method */
  double pk_eq_tol   = 1.0e-7; /**< Tolerance on the pk_eq method for finding the pk */

  /** Parameters relevant for HMcode computation */

  double hmcode_max_k_extra = 1.e6;
  /**< parameter specifying the maximum k value for the extrapolation of the linear power
       spectrum (needed for the sigma computation) */

  double hmcode_min_k_max = 2.; /**< DEPRECATED: should use instead nonlinear_min_k_max */

  double hmcode_tol_sigma = 1.e-6;
  /**< tolerance required on sigma(R) when matching the condition sigma(R_nl)=1, which defines
       the wavenumber of non-linearity, k_nl=1./R_nl */

  /**
   * parameters controlling stepsize and min/max r & a values for
   * sigma(r) & grow table
   */
  int n_hmcode_tables      = 64;
  double rmin_for_sigtab   = 1.e-5;
  double rmax_for_sigtab   = 1.e3;
  double ainit_for_growtab = 1.e-3;
  double amax_for_growtab  = 1.;

  /**
   * parameters controlling stepsize and min/max halomass values for the
   * 1-halo-power integral
   */
  int nsteps_for_p1h_integral  = 256;
  double mmin_for_p1h_integral = 1.e3;
  double mmax_for_p1h_integral = 1.e18;
  double hmcode_p1h_k_per_decade =
      12.; /**< wavenumbers per decade at which the 1-halo integral is computed; it is smooth in ln k, and splined to the k of the spectrum */

  /*
   * Lensing precision parameters
   * */

  int accurate_lensing =
      0; /**< 0: sum over theta < pi/16 with a tapered end; 1: Gauss-Legendre over the whole sphere, ten times slower. With num_mu_minus_lmax = 70 the latter has too few nodes and is the less accurate one from l ~ 0.4 l_max in TT and l ~ 300 in BB (at l_max_scalars = 3000 BB is 10% off near the top): raise num_mu_minus_lmax to about l_max with it. Its use is BB at l < 100 (with 0, 1 to 2e-2 off at l < 30, more for a larger tau_reio). See docs/superpowers/specs/2026-12-26-fast-lensing-quadrature-design.md. */
  int num_mu_minus_lmax =
      70; /**< difference between num_mu and l_max, increase for more precision */
  int delta_l_max =
      1000; /**< difference between l_max in unlensed and lensed spectra: the unlensed C_l's above l_max_scalars that the lensing convolution needs. 500 until 2026-10-27, when the k range stopped following it (k_max_tau0_above_l_max): 1000 makes the lensed TT in the top 250 multipoles 3-4x more accurate at l_max_scalars = 2500-3000, for -3.8% to +3.5% time against the old rule with 500. */
  double tol_gauss_legendre =
      DBL_EPSILON; /**< tolerance with which quadrature points are found: must be very small for an accurate integration (if not entered manually, set automatically to match machine precision) */

  /** @name - general precision parameters */
  //@{
  double smallest_allowed_variation =
      DBL_EPSILON; /**< machine-dependent, assigned automatically by the code */
  //@}

  /** Prepend the runtime class_dir to the relative data-file path defaults
   *  (sBBN_file, hyrec_*). Call once after class_dir is set and before parse(),
   *  so a user-supplied absolute override in parse() still replaces verbatim. */
  void ResolveDataPaths();

  /** Parse precision parameters from a configuration file. */
  void parse(const FileContent& fc);
};

#endif  // CLASS_PRECISION_H
