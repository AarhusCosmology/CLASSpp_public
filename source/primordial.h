/** @file primordial.h Input data and shared types for primordial spectra. */

#ifndef __PRIMORDIAL__
#define __PRIMORDIAL__

#include <string>

#include "perturbations.h"

/** enum defining how the primordial spectrum should be computed */

enum primordial_spectrum_type {
  analytic_Pk,
  two_scales,
  inflation_V,
  inflation_H,
  inflation_V_end,
  external_Pk
};

/** enum defining whether the spectrum routine works with linear or logarithmic input/output */

enum linear_or_logarithmic { linear, logarithmic };

/** enum defining the type of inflation potential function V(phi) */

enum potential_shape { polynomial, natural, higgs_inflation, monodromy };

/** enum defining which quantity plays the role of a target for evolving inflationary equations */

enum target_quantity { _aH_, _phi_, _end_inflation_, _a_ };

/** enum specifying if we want to integrate equations forward or backward in time */

enum integration_direction { backward, forward };

/** enum specifying if we want to evolve quantities with conformal or proper time */

enum time_definition { conformal, proper };

/** enum specifying how, in the inflation_V_end case, the value of phi_pivot should calculated */

enum phi_pivot_methods { N_star, ln_aH_ratio, ln_aH_ratio_auto };

/** enum specifying how the inflation module computes the primordial spectrum (default: numerical) */

enum inflation_module_behavior { numerical, analytical };

/**
 * Input parameters for primordial spectra.
 *
 * Computed spectra belong to PrimordialModule; this structure holds the shared
 * configuration read by InputModule.
 */

struct primordial {
  /** @name - input parameters initialized by user in input module
      (all other quantities are computed in this module, given these parameters
      and the content of the 'precision' and 'perturbs' structures) */

  //@{

  double k_pivot = 0.05; /**< pivot scale in \f$ Mpc^{-1} \f$ */

  enum primordial_spectrum_type primordial_spec_type =
      analytic_Pk; /**< type of primordial spectrum (simple analytic from, integration of inflationary perturbations, etc.) */

  /* - parameters describing the case primordial_spec_type = analytic_Pk : amplitudes, tilts, runnings, cross-correlations, ... */

  double A_s    = 2.215e-9; /**< usual scalar amplitude = curvature power spectrum at pivot scale */
  double sigma8 = 0.;       /**< Mass dispersion at the scale 8 h  Mpc^-1*/
  double n_s = 0.9619; /**< usual scalar tilt = [curvature power spectrum tilt at pivot scale -1] */
  double alpha_s = 0.; /**< usual scalar running */

  double r_v     = 1.; /**< vector to scalar ratio of power spectra, \f$ r_v=A_V/A_S \f$ */
  double n_v     = 0.; /**< vector tilt (0: scale invariant) */
  double alpha_v = 0.; /**< vector running */

  double r = 1.; /**< usual tensor to scalar ratio of power spectra, \f$ r=A_T/A_S=P_h/P_R \f$*/
  double n_t =
      -r / 8. *
      (2. - r / 8. -
       n_s); /**< usual tensor tilt; default from single-field consistency (order 2 in slow-roll) */
  double alpha_t = r / 8. *
                   (r / 8. + n_s -
                    1.); /**< usual tensor running; default from single-field consistency */

  double f_bi     = 1.; /**< baryon isocurvature (BI) entropy-to-curvature ratio \f$ S_{bi}/R \f$*/
  double n_bi     = 1.; /**< BI tilt */
  double alpha_bi = 0.; /**< BI running */

  double f_cdi     = 1.; /**< CDM isocurvature (CDI) entropy-to-curvature ratio \f$ S_{cdi}/R \f$*/
  double n_cdi     = 1.; /**< CDI tilt */
  double alpha_cdi = 0.; /**< CDI running */

  double f_nid =
      1.; /**< neutrino density isocurvature (NID) entropy-to-curvature ratio \f$ S_{nid}/R \f$*/
  double n_nid     = 1.; /**< NID tilt */
  double alpha_nid = 0.; /**< NID running */

  double f_niv =
      1.; /**< neutrino velocity isocurvature (NIV) entropy-to-curvature ratio \f$ S_{niv}/R \f$*/
  double n_niv     = 1.; /**< NIV tilt */
  double alpha_niv = 0.; /**< NIV running */

  double c_ad_bi     = 0.; /**< ADxBI cross-correlation at pivot scale, from -1 to 1 */
  double n_ad_bi     = 0.; /**< ADxBI cross-correlation tilt */
  double alpha_ad_bi = 0.; /**< ADxBI cross-correlation running */

  double c_ad_cdi     = 0.; /**< ADxCDI cross-correlation at pivot scale, from -1 to 1 */
  double n_ad_cdi     = 0.; /**< ADxCDI cross-correlation tilt */
  double alpha_ad_cdi = 0.; /**< ADxCDI cross-correlation running */

  double c_ad_nid     = 0.; /**< ADxNID cross-correlation at pivot scale, from -1 to 1 */
  double n_ad_nid     = 0.; /**< ADxNID cross-correlation tilt */
  double alpha_ad_nid = 0.; /**< ADxNID cross-correlation running */

  double c_ad_niv     = 0.; /**< ADxNIV cross-correlation at pivot scale, from -1 to 1 */
  double n_ad_niv     = 0.; /**< ADxNIV cross-correlation tilt */
  double alpha_ad_niv = 0.; /**< ADxNIV cross-correlation running */

  double c_bi_cdi     = 0.; /**< BIxCDI cross-correlation at pivot scale, from -1 to 1 */
  double n_bi_cdi     = 0.; /**< BIxCDI cross-correlation tilt */
  double alpha_bi_cdi = 0.; /**< BIxCDI cross-correlation running */

  double c_bi_nid     = 0.; /**< BIxNIV cross-correlation at pivot scale, from -1 to 1 */
  double n_bi_nid     = 0.; /**< BIxNIV cross-correlation tilt */
  double alpha_bi_nid = 0.; /**< BIxNIV cross-correlation running */

  double c_bi_niv     = 0.; /**< BIxNIV cross-correlation at pivot scale, from -1 to 1 */
  double n_bi_niv     = 0.; /**< BIxNIV cross-correlation tilt */
  double alpha_bi_niv = 0.; /**< BIxNIV cross-correlation running */

  double c_cdi_nid     = 0.; /**< CDIxNID cross-correlation at pivot scale, from -1 to 1 */
  double n_cdi_nid     = 0.; /**< CDIxNID cross-correlation tilt */
  double alpha_cdi_nid = 0.; /**< CDIxNID cross-correlation running */

  double c_cdi_niv     = 0.; /**< CDIxNIV cross-correlation at pivot scale, from -1 to 1 */
  double n_cdi_niv     = 0.; /**< CDIxNIV cross-correlation tilt */
  double alpha_cdi_niv = 0.; /**< CDIxNIV cross-correlation running */

  double c_nid_niv     = 0.; /**< NIDxNIV cross-correlation at pivot scale, from -1 to 1 */
  double n_nid_niv     = 0.; /**< NIDxNIV cross-correlation tilt */
  double alpha_nid_niv = 0.; /**< NIDxNIV cross-correlation running */

  /** parameters describing the case primordial_spec_type = inflation_V */

  enum potential_shape potential = polynomial;

  double V0 = 1.25e-13;  /**< one parameter of the function V(phi) */
  double V1 = -1.12e-14; /**< one parameter of the function V(phi) */
  double V2 = -6.95e-14; /**< one parameter of the function V(phi) */
  double V3 = 0.;        /**< one parameter of the function V(phi) */
  double V4 = 0.;        /**< one parameter of the function V(phi) */

  /* parameters describing the case primordial_spec_type = inflation_H */

  double H0 = 3.69e-6;  /**< one parameter of the function H(phi) */
  double H1 = -5.84e-7; /**< one parameter of the function H(phi) */
  double H2 = 0.;       /**< one parameter of the function H(phi) */
  double H3 = 0.;       /**< one parameter of the function H(phi) */
  double H4 = 0.;       /**< one parameter of the function H(phi) */

  /* parameters describing inflation_V_end */

  double phi_end = 0.; /**< value of inflaton at the end of inflation */
  enum phi_pivot_methods phi_pivot_method =
      N_star; /**< flag for method used to define and find the pivot scale */
  double phi_pivot_target =
      60; /**< For each of the above methods, critical value to be reached between pivot and end of inflation (N_star, [aH]ratio, etc.) */

  /* behavior of the inflation module */
  enum inflation_module_behavior behavior =
      numerical; /**< Specifies if the inflation module computes the primordial spectrum numerically (default) or analytically*/

  /** 'external_Pk' mode: command generating the table of Pk and custom parameters to be passed to it */

  std::string command;  /**< string with the command for calling 'external_Pk' */
  double custom1  = 0.; /**< one parameter of the primordial computed in 'external_Pk' */
  double custom2  = 0.; /**< one parameter of the primordial computed in 'external_Pk' */
  double custom3  = 0.; /**< one parameter of the primordial computed in 'external_Pk' */
  double custom4  = 0.; /**< one parameter of the primordial computed in 'external_Pk' */
  double custom5  = 0.; /**< one parameter of the primordial computed in 'external_Pk' */
  double custom6  = 0.; /**< one parameter of the primordial computed in 'external_Pk' */
  double custom7  = 0.; /**< one parameter of the primordial computed in 'external_Pk' */
  double custom8  = 0.; /**< one parameter of the primordial computed in 'external_Pk' */
  double custom9  = 0.; /**< one parameter of the primordial computed in 'external_Pk' */
  double custom10 = 0.; /**< one parameter of the primordial computed in 'external_Pk' */

  //@}

  /** @name - technical parameters */

  //@{

  short primordial_verbose =
      0; /**< flag regulating the amount of information sent to standard output (none if set to zero) */

  //@}
};

struct primordial_inflation_parameters_and_workspace {
  double N  = 0.0;
  double a2 = 0.0;

  double V   = 0.0;
  double dV  = 0.0;
  double ddV = 0.0;
  double aH  = 0.0;

  double H    = 0.0;
  double dH   = 0.0;
  double ddH  = 0.0;
  double dddH = 0.0;

  double zpp_over_z = 0.0;
  double app_over_a = 0.0;

  double k = 0.0;

  integration_direction integrate{};
  time_definition time{};
};

/**
 * @name Some limits imposed on parameter values:
 */

//@{

#define _K_PER_DECADE_PRIMORDIAL_MIN_ 1.

//@}

#endif
