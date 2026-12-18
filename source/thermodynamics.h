/** @file thermodynamics.h Input data and shared types for thermodynamics. */

#ifndef __THERMODYNAMICS__
#define __THERMODYNAMICS__

#include <string>
#include <vector>

#include "background.h"
#include "energy_deposition.h"
//#include "arrays.h"
//#include "helium.h"
//#include "hydrogen.h"

/**
 * List of possible recombination algorithms.
 */

enum recombination_algorithm { recfast, hyrec };

/**
 * Time dependence of the fine-structure constant and the electron mass: none, or a
 * single step at varconst_transition_redshift, with the varied values above it and
 * today's below.
 */

enum varconst_dependence { varconst_none, varconst_instant };

/**
 * List of possible reionization schemes.
 */

enum reionization_parametrization {
  reio_none,      /**< no reionization */
  reio_camb,      /**< reionization parameterized like in CAMB */
  reio_bins_tanh, /**< binned reionization history with tanh inteprolation between bins */
  reio_half_tanh, /**< half a tanh, instead of the full tanh */
  reio_many_tanh, /**< similar to reio_camb but with more than one tanh */
  reio_inter      /**< linear interpolation between specified points */
};

/**
 * Is the input parameter the reionization redshift or optical depth?
 */

enum reionization_z_or_tau {
  reio_z,  /**< input = redshift */
  reio_tau /**< input = tau */
};

/**
 * A smooth step function, for smoothing the analytic helium transitions in recfast.
 */

#define f1(x) \
  (-0.75 * (x) * ((x) * (x) / 3. - 1.) + 0.5) /**< goes from 0 to 1 when x goes from -1 to 1 */

#define _BBN_ (-1)

/* YHe sentinel selecting the SOLVED nuclear reaction network (tools/bbn_solver.h)
   rather than the interpolation table. Distinct from _BBN_ so that the default
   stays the table and no existing run changes. */
#define _BBN_NETWORK_ (-2)

/** The neutrino stage that `YHe = network` runs on
 *  (docs/superpowers/specs/2026-12-17-bbn-neutrino-stage-design.md). */
enum class BbnNeutrinos {
  averaged,      /**< the momentum-averaged decoupling, solved for each run */
  fortepiano,    /**< a FortEPiaNO run's save_BBN output, read from a folder */
  density_matrix /**< the 3x3 neutrino density matrices, solved for each run */
};

/**
 * Input parameters for the thermodynamics calculation.
 *
 * Computed thermodynamic tables belong to ThermodynamicsModule; this structure
 * holds the shared configuration read by InputModule.
 */

struct thermo {
  /** @name - input parameters initialized by user in input module
   *  (all other quantities are computed in this module, given these parameters
   *   and the content of the 'precision' and 'background' structures) */

  //@{

  double YHe = _BBN_; /**< \f$ Y_{He} \f$: primordial helium fraction */

  /** Free neutron lifetime in seconds, PDG 2022. Used only by `YHe = network`. */
  double tau_n = 878.4;

  /** The neutrino stage of `YHe = network`, and for BbnNeutrinos::fortepiano the
   *  folder that holds it. */
  BbnNeutrinos bbn_neutrinos = BbnNeutrinos::averaged;
  std::string bbn_fortepiano_output;
  /** T_RH in MeV of BbnNeutrinos::density_matrix: the scalar of FortEPiaNO's low-reheating
   *  model decays at Gamma = 3 H(T_RH). 0: a standard hot big bang. */
  double bbn_reheating_temperature = 0.;

  enum recombination_algorithm recombination = recfast; /**< recombination code */

  /** @name - varying fundamental constants (Hart & Chluba, arXiv:1705.03925) */
  //@{
  enum varconst_dependence varconst_dep = varconst_none;
  double varconst_alpha                 = 1.;  /**< alpha at early times, relative to today */
  double varconst_me                    = 1.;  /**< m_e at early times, relative to today */
  double varconst_transition_redshift   = 50.; /**< where varconst_instant steps back */
  double bbn_alpha_sensitivity          = 1.;  /**< d ln Y_He / d alpha, for a Y_He from BBN */
  //@}

  enum reionization_parametrization reio_parametrization = reio_camb; /**< reionization scheme */

  enum reionization_z_or_tau reio_z_or_tau =
      reio_z; /**< is the input parameter the reionization redshift or optical depth? */

  double tau_reio = 0.0925; /**< if above set to tau, input value of reionization optical depth */

  double z_reio = 11.357; /**< if above set to z,   input value of reionization redshift */

  bool compute_cb2_derivatives =
      false; /**< do we want to include in computation derivatives of baryon sound speed? */

  bool compute_damping_scale =
      false; /**< do we want to compute the simplest analytic approximation to the photon damping (or diffusion) scale? */

  /** @name - three-zone baryon clumping (H0 Olympics 2107.10291 sec. 2.4.1). On for
   *  b > 0; the zone shape defaults are the paper's one-parameter model M1. */
  //@{
  double baryon_clumping_b       = 0.;      /**< variance of n_b over its mean squared */
  double baryon_clumping_f_V_2   = 1. / 3.; /**< volume fraction of zone 2 */
  double baryon_clumping_Delta_1 = 0.1;     /**< baryon density of zone 1 over the mean */
  double baryon_clumping_Delta_2 = 1.;      /**< baryon density of zone 2 over the mean */
  //@}

  /** @name - four-parameter recombination history (H0 World Cup 2607.13283 eq. mod_rec):
   *  x_e(z) = x_e^(0)(z - Delta z) [1 + A exp(-(z - z_gauss)^2 / (2 sigma^2))]. Off for
   *  Delta z = A = 0. */
  //@{
  double modrec_Delta_z     = 0.; /**< shift of the standard history; > 0 recombines earlier */
  double modrec_A_gauss     = 0.; /**< amplitude of the Gaussian bump */
  double modrec_z_gauss     = 0.; /**< centre of the bump */
  double modrec_sigma_gauss = 0.; /**< width of the bump in z */
  //@}

  /** parameters for reio_camb */

  double reionization_width = 0.5; /**< width of H reionization */

  double reionization_exponent = 1.5; /**< shape of H reionization */

  double helium_fullreio_redshift = 3.5; /**< redshift for of helium reionization */

  double helium_fullreio_width = 0.5; /**< width of helium reionization */

  /** parameters for reio_bins_tanh */

  int binned_reio_num = 0; /**< with how many bins do we want to describe reionization? */

  std::vector<double> binned_reio_z; /**< central z value for each bin */

  std::vector<double> binned_reio_xe; /**< imposed \f$ X_e(z)\f$ value at center of each bin */

  double binned_reio_step_sharpness =
      0.3; /**< sharpness of tanh() step interpolating between binned values */

  /** parameters for reio_many_tanh */

  int many_tanh_num = 0; /**< with how many jumps do we want to describe reionization? */

  std::vector<double> many_tanh_z; /**< central z value for each tanh jump */

  std::vector<double>
      many_tanh_xe; /**< imposed \f$ X_e(z)\f$ value at the end of each jump (ie at later times)*/

  double many_tanh_width = 0.5; /**< sharpness of tanh() steps */

  /** parameters for reio_inter */

  int reio_inter_num = 0; /**< with how many jumps do we want to describe reionization? */

  std::vector<double> reio_inter_z; /**< discrete z values */

  std::vector<double> reio_inter_xe; /**< discrete \f$ X_e(z)\f$ values */

  /** parameters for energy injection */

  enum energy_deposition_function chi_type =
      deposition_Galli_2013; /**< how injected energy is split between deposition channels */

  double annihilation =
      0.; /**< parameter describing CDM annihilation (f <sigma*v> / m_cdm, see e.g. 0905.0003) */

  bool has_on_the_spot =
      true; /**< flag to specify if we want to use the on-the-spot approximation **/

  double decay = 0.; /**< parameter describing CDM decay (f/tau, see e.g. 1109.6322)*/

  double annihilation_variation = 0.; /**< if this parameter is non-zero,
				     the function F(z)=(f <sigma*v> /
				     m_cdm)(z) will be a parabola in
				     log-log scale between zmin and
				     zmax, with a curvature given by
				     annihlation_variation (must be
				     negative), and with a maximum in
				     zmax; it will be constant outside
				     this range */

  double annihilation_z = 1000.; /**< if annihilation_variation is non-zero,
			     this is the value of z at which the
			     parameter annihilation is defined, i.e.
			     F(annihilation_z)=annihilation */

  double annihilation_zmax = 2500.; /**< if annihilation_variation is non-zero,
				redshift above which annihilation rate
				is maximal */

  double annihilation_zmin = 30.; /**< if annihilation_variation is non-zero,
				redshift below which annihilation rate
				is constant */

  double annihilation_f_halo =
      0.; /**< takes the contribution of DM annihilation in halos into account*/
  double annihilation_z_halo = 30.; /**< characteristic redshift for DM annihilation in halos*/

  //@}

  /** @name - technical parameters */

  //@{

  short thermodynamics_verbose =
      0; /**< flag regulating the amount of information sent to standard output (none if set to zero) */

  //@}
};

/**
 * Temporary structure where all the recombination history is defined and stored.
 *
 * This structure is used internally by the thermodynamics module,
 * but never passed to other modules.
 */

struct recombination {
  /** @name - indices of vector of thermodynamics variables related to recombination */

  //@{

  int index_re_z   = -1; /**< redshift \f$ z \f$ */
  int index_re_xe  = -1; /**< ionization fraction \f$ x_e \f$ */
  int index_re_Tb  = -1; /**< baryon temperature \f$ T_b \f$ */
  int index_re_wb  = -1; /**< baryon equation of state parameter \f$ w_b \f$ */
  int index_re_cb2 = -1; /**< squared baryon adiabatic sound speed \f$ c_b^2 \f$ */
  int index_re_dkappadtau =
      -1;          /**< Thomson scattering rate \f$ d \kappa / d \tau \f$ (units 1/Mpc) */
  int re_size = 0; /**< size of this vector */

  //@}

  /** @name - table of the above variables at each redshift, and number of redshifts */

  //@{

  int rt_size = 0; /**< number of lines (redshift steps) in the table */
  std::vector<double>
      recombination_table; /**< table recombination_table[index_z*preco->re_size+index_re] with all other quantities (array of size preco->rt_size*preco->re_size) */

  //@}

  /** @name - recfast parameters needing to be passed to
      thermodynamics_recombination_derivs() routine */

  //@{

  double CDB     = 0.0; /**< defined as in RECFAST */
  double CR      = 0.0; /**< defined as in RECFAST */
  double CK      = 0.0; /**< defined as in RECFAST */
  double CL      = 0.0; /**< defined as in RECFAST */
  double CT      = 0.0; /**< defined as in RECFAST */
  double fHe     = 0.0; /**< defined as in RECFAST */
  double CDB_He  = 0.0; /**< defined as in RECFAST */
  double CK_He   = 0.0; /**< defined as in RECFAST */
  double CL_He   = 0.0; /**< defined as in RECFAST */
  double fu      = 0.0; /**< defined as in RECFAST */
  double H_frac  = 0.0; /**< defined as in RECFAST */
  double Tnow    = 0.0; /**< defined as in RECFAST */
  double Nnow    = 0.0; /**< defined as in RECFAST */
  double Bfact   = 0.0; /**< defined as in RECFAST */
  double CB1     = 0.0; /**< defined as in RECFAST */
  double CB1_He1 = 0.0; /**< defined as in RECFAST */
  double CB1_He2 = 0.0; /**< defined as in RECFAST */
  double H0      = 0.0; /**< defined as in RECFAST */
  double YHe     = 0.0; /**< defined as in RECFAST */

  /* parameters for energy injection */

  double annihilation =
      0.0; /**< parameter describing CDM annihilation (f <sigma*v> / m_cdm, see e.g. 0905.0003) */

  bool has_on_the_spot =
      false; /**< flag to specify if we want to use the on-the-spot approximation **/

  double decay = 0.0; /**< parameter describing CDM decay (f/tau, see e.g. 1109.6322)*/

  double annihilation_variation = 0.0; /**< if this parameter is non-zero,
				     the function F(z)=(f <sigma*v> /
				     m_cdm)(z) will be a parabola in
				     log-log scale between zmin and
				     zmax, with a curvature given by
				     annihlation_variation (must be
				     negative), and with a maximum in
				     zmax; it will be constant outside
				     this range */

  double annihilation_z = 0.0; /**< if annihilation_variation is non-zero,
			     this is the value of z at which the
			     parameter annihilation is defined, i.e.
			     F(annihilation_z)=annihilation */

  double annihilation_zmax = 0.0; /**< if annihilation_variation is non-zero,
				redshift above which annihilation rate
				is maximal */

  double annihilation_zmin = 0.0; /**< if annihilation_variation is non-zero,
				redshift below which annihilation rate
				is constant */

  double annihilation_f_halo =
      0.0; /**< takes the contribution of DM annihilation in halos into account*/
  double annihilation_z_halo = 0.0; /**< characteristic redshift for DM annihilation in halos*/

  //@}
};

/**
 * Temporary structure where all the reionization history is defined and stored.
 *
 * This structure is used internally by the thermodynamics module,
 * but never passed to other modules.
 */

struct reionization {
  /** @name - indices of vector of thermodynamics variables related to reionization */

  //@{

  int index_re_z   = -1; /**< redshift \f$ z \f$ */
  int index_re_xe  = -1; /**< ionization fraction \f$ x_e \f$ */
  int index_re_Tb  = -1; /**< baryon temperature \f$ T_b \f$ */
  int index_re_wb  = -1; /**< baryon equation of state parameter \f$ w_b \f$ */
  int index_re_cb2 = -1; /**< squared baryon adiabatic sound speed \f$ c_b^2 \f$ */
  int index_re_dkappadtau =
      -1; /**< Thomson scattering rate \f$ d \kappa / d \tau\f$ (units 1/Mpc) */
  int index_re_dkappadz =
      -1; /**< Thomson scattering rate with respect to redshift \f$ d \kappa / d z\f$ (units 1/Mpc) */
  int index_re_d3kappadz3 =
      -1;          /**< second derivative of previous quantity with respect to redshift */
  int re_size = 0; /**< size of this vector */

  //@}

  /** @name - table of the above variables at each redshift, and number of redshifts */

  //@{

  int rt_size = 0; /**< number of lines (redshift steps) in the table */
  std::vector<double>
      reionization_table; /**< table reionization_table[index_z*preio->re_size+index_re] with all other quantities (array of size preio->rt_size*preio->re_size) */

  //@}

  /** @name - reionization optical depth inferred from reionization history */

  //@{

  double reionization_optical_depth =
      0.0; /**< reionization optical depth inferred from reionization history */

  //@}

  /** @name - indices describing input parameters used in the definition of the various possible functions x_e(z) */

  //@{

  /* parameters used by reio_camb */

  int index_reio_redshift = -1; /**< hydrogen reionization redshift */
  int index_reio_exponent =
      -1; /**< an exponent used in the function x_e(z) in the reio_camb scheme */
  int index_reio_width =
      -1; /**< a width defining the duration of hydrogen reionization in the reio_camb scheme */
  int index_reio_xe_before = -1; /**< ionization fraction at redshift 'reio_start' */
  int index_reio_xe_after  = -1; /**< ionization fraction after full reionization */
  int index_helium_fullreio_fraction =
      -1; /**< helium full reionization fraction inferred from primordial helium fraction */
  int index_helium_fullreio_redshift = -1; /**< helium full reionization redshift */
  int index_helium_fullreio_width =
      -1; /**< a width defining the duration of helium full reionization in the reio_camb scheme */

  /* parameters used by reio_bins_tanh, reio_many_tanh, reio_inter */

  int reio_num_z         = 0;  /**< number of reionization jumps */
  int index_reio_first_z = -1; /**< redshift at which we start to impose reionization function */
  int index_reio_first_xe =
      -1; /**< ionization fraction at redshift first_z (inferred from recombination code) */
  int index_reio_step_sharpness = -1; /**< sharpness of tanh jump */

  /* parameters used by all schemes */

  int index_reio_start = -1; /**< redshift above which hydrogen reionization neglected */

  //@}

  /** @name - vector of such parameters, and its size */

  std::vector<double>
      reionization_parameters; /**< vector containing all reionization parameters necessary to compute xe(z) */
  int reio_num_params = 0; /**< length of vector reionization_parameters */

  //@}

  /** @name - index of line in recombination table corresponding to first line of reionization table */

  //@{

  int index_reco_when_reio_start =
      -1; /**< index of line in recombination table corresponding to first line of reionization table*/

  //@}
};

/**
 * @name some flags
 */

//@{

//@}

/**
 * @name Some basic constants needed by RECFAST:
 */

//@{

#define _m_e_ 9.1093837139e-31   /**< electron mass in Kg (CODATA 2022) */
#define _m_p_ 1.67262192595e-27  /**< proton mass in Kg (CODATA 2022) */
#define _m_H_ 1.673575e-27       /**< Hydrogen mass in Kg */
#define _not4_ 3.9715            /**< Helium to Hydrogen mass ratio */
#define _sigma_ 6.6524587051e-29 /**< Thomson cross-section in m^2 (CODATA 2022) */

//@}

/**
 * @name Some specific constants needed by RECFAST:
 */

//@{

#define _RECFAST_INTEG_SIZE_ 3

#define _Lambda_ 8.2245809
#define _Lambda_He_ 51.3
#define _L_H_ion_ 1.096787737e7
#define _L_H_alpha_ 8.225916453e6
#define _L_He1_ion_ 1.98310772e7
#define _L_He2_ion_ 4.389088863e7
#define _L_He_2s_ 1.66277434e7
#define _L_He_2p_ 1.71134891e7
#define _A2P_s_ 1.798287e9           /*updated like in recfast 1.4*/
#define _A2P_t_ 177.58e0             /*updated like in recfast 1.4*/
#define _L_He_2Pt_ 1.690871466e7     /*updated like in recfast 1.4*/
#define _L_He_2St_ 1.5985597526e7    /*updated like in recfast 1.4*/
#define _L_He2St_ion_ 3.8454693845e6 /*updated like in recfast 1.4*/
#define _sigma_He_2Ps_ 1.436289e-22  /*updated like in recfast 1.4*/
#define _sigma_He_2Pt_ 1.484872e-22  /*updated like in recfast 1.4*/

//@}

/**
 * @name Some specific constants needed by recfast_derivs:
 */

//@{

#define _a_PPB_ 4.309
#define _b_PPB_ (-0.6166)
#define _c_PPB_ 0.6703
#define _d_PPB_ 0.5300
#define _T_0_ pow(10., 0.477121) /* from recfast 1.4 */
#define _a_VF_ pow(10., -16.744)
#define _b_VF_ 0.711
#define _T_1_ pow(10., 5.114)
#define _a_trip_ pow(10., -16.306) /* from recfast 1.4 */
#define _b_trip_ 0.761             /* from recfast 1.4 */

//@}

/**
 * @name Some limits imposed on cosmological parameter values:
 */
//@{

#define _YHE_BIG_ 0.5    /**< maximal \f$ Y_{He} \f$ */
#define _YHE_SMALL_ 0.01 /**< minimal \f$ Y_{He} \f$ */
#define _Z_REC_MAX_ 2000.
#define _Z_REC_MIN_ 500.

//@}

#endif
