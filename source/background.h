/** @file background.h Input data and shared types for background evolution. */

#ifndef __BACKGROUND__
#define __BACKGROUND__

#include <memory>
#include <vector>

#include "arrays.h"
#include "common.h"
#include "parser.h"
#include "quadrature.h"

class NonColdDarkMatter;
class DarkRadiation;

/** list of possible parametrisations of the DE equation of state */

enum equation_of_state { CLP, EDE, PhenoAxion, PEDE };

/**
 * Input parameters for the background calculation.
 *
 * Computed background tables belong to BackgroundModule; this structure holds
 * the shared configuration read by InputModule.
 */

/** Which of {Lambda, Fluid, ScalarField, InteractingDarkEnergy} (if any) is the
 *  budget-closure species — inferred during input parsing from which corresponding
 *  Omega parameter was left unspecified (Omega_Lambda or Omega_fld) or set to the
 *  negative-sentinel value (Omega_scf < 0), and consumed by
 *  InputModule::ConstructSpecies after all non-closure species are built.
 *  InteractingDarkEnergy, the dark energy of the IDM_IDE sector, closes whenever
 *  the sector is present (Omega_idm_eff or omega_idm_eff given), and ThawingGravity,
 *  whose potential V0 replaces Lambda, whenever lambda_tg is given. */
enum class ClosureSpecies {
  None,
  Lambda,
  Fluid,
  ScalarField,
  InteractingDarkEnergy,
  ThawingGravity
};

struct background {
  /** @name - input parameters initialized by user in input module
   *  (all other quantities are computed in this module, given these parameters
   *   and the content of the 'precision' structure)
   *
   * The background cosmological parameters listed here form a parameter
   * basis which is directly usable by the background module. Nothing
   * prevents from defining the input cosmological parameters
   * differently, and to pre-process them into this format, using the input
   * module (this might require iterative calls of background_init()
   * e.g. for dark energy or decaying dark matter). */

  //@{

  double T_cmb = 2.7255; /**< \f$ T_{cmb} \f$: current CMB temperature in Kelvins */

  double h = 0.67556; /**< reduced Hubble parameter */

  double H0 =
      h * 1.e5 /
      _c_; /**< \f$ H_0 \f$ (in fact [\f$H_0/c\f$]) in \f$ Mpc^{-1} \f$; default derived from h */

  double Omega0_g =
      Omega0gFromTcmb(T_cmb,
                      h); /**< \f$ \Omega_{0 \gamma} \f$: photons; default derived from T_cmb, h */

  double Omega0_b = 0.022032 /
                    (h * h); /**< \f$ \Omega_{0 b} \f$: baryons; default \f$ \omega_b/h^2 \f$ */

  // Per-species Omega0_* fields removed: each species owns its density
  // through its constructor (queryable via species->GetOmega0()).  Only
  // photons (Omega0_g), baryons (Omega0_b), and curvature (Omega0_k) live
  // on pba.

  // Fluid physics params (fluid_equation_of_state, w0_fld, wa_fld, cs2_fld,
  // Omega_EDE) live on FluidSpecies; PPF-only params (use_ppf, c_gamma_over_c_fld)
  // live on PpfFluid — see FluidSpecies::CreateAll for the parser and
  // species/fluid.h / species/ppf_fluid.h for the accessors.

  // DCDM physics params (Gamma_dcdm, Omega_ini_dcdm) live on DCDMSpecies — see
  // DCDM_DR_Species::CreateAll for the parser and species/dcdm.h for the
  // accessors used by cross-module readers.
  // IDR physics params (T_idr, l_max_idr) live on IDRSpecies — see
  // IDM_DR_IDR_Species::CreateAll for the parser and species/idr.h for the
  // accessors used by cross-module readers.

  double Omega0_k = 0.; /**< \f$ \Omega_{0_k} \f$: curvature contribution */

  /** Shift of N_eff when the electron mass differs from its laboratory value while
   *  the neutrinos decouple (varying_me): the pairs then annihilate at another
   *  temperature, and the neutrinos take another share of their entropy. Computed by
   *  InputModule with the solved decoupling of tools/bbn_solver.h, relative to
   *  m_e = 1, and added to the massless neutrinos. Design:
   *  docs/superpowers/specs/2026-11-28-electron-mass-bbn-design.md */
  double delta_neff_electron_mass = 0.;

  /** The three Standard-Model neutrinos are the density matrices' ('bbn_neutrinos =
   *  density_matrix'): species/bbn_neutrino_sector.h builds them, and N_ur defaults to 0, so
   *  that a given N_ur is radiation beside them. Set from the input before the species. */
  bool bbn_neutrino_sector = false;

  /** @name - related parameters */

  //@{

  double K = 0.; /**< \f$ K \f$: Curvature parameter \f$ K=-\Omega0_k*H_0^2\f$; */
  int sgnK = 0;  /**< K/|K|: -1, 0 or 1 */

  //@}

  ClosureSpecies closure_species = ClosureSpecies::None;

  /**
   *@name - some flags needed for calling background functions
   */

  //@{

  short short_info  = 0; /**< flag for calling background_at_eta and return little information */
  short normal_info = 0; /**< flag for calling background_at_eta and return medium information */
  short long_info   = 0; /**< flag for calling background_at_eta and return all information */

  short inter_normal =
      0; /**< flag for calling background_at_eta and find position in interpolation table normally */
  short inter_closeby =
      0; /**< flag for calling background_at_eta and find position in interpolation table starting from previous position in previous call */

  //@}

  /** @name - technical parameters */

  //@{

  unsigned int number_of_threads = 0U;

  short background_verbose =
      0; /**< flag regulating the amount of information sent to standard output (none if set to zero) */

  //@}
};

/**
 * @name Some limits on possible background parameters
 */

//@{

#define _h_BIG_ 1.5          /**< maximal \f$ h \f$ */
#define _h_SMALL_ 0.3        /**< minimal \f$ h \f$ */
#define _omegab_BIG_ 0.039   /**< maximal \f$ omega_b \f$ */
#define _omegab_SMALL_ 0.005 /**< minimal \f$ omega_b \f$ */

//@}

/**
 * @name Some limits imposed in other parts of the module:
 */

//@{

#define _SCALE_BACK_ \
  0.1 /**< logarithmic step used when searching
			     for an initial scale factor at which ncdm
			     are still relativistic */

//@}

#endif
