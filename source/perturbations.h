/** @file perturbations.h Input data and shared types for perturbations. */

#ifndef __PERTURBATIONS__
#define __PERTURBATIONS__

#include <memory>
#include <vector>

#include "../species/base_species.h"
#include "evolver_ndf15.h"
#include "evolver_options.h"
#include "free_streaming.h"
#include "thermodynamics.h"

#define _scalars_ (ppt->has_scalars && (index_md == index_md_scalars_))
#define _vectors_ (ppt->has_vectors && (index_md == index_md_vectors_))
#define _tensors_ (ppt->has_tensors && (index_md == index_md_tensors_))

//TODO: Remove those when possible!
#define _scalarsEXT_ (ppt->has_scalars && (index_md == perturbations_module_->index_md_scalars_))
#define _vectorsEXT_ (ppt->has_vectors && (index_md == perturbations_module_->index_md_vectors_))
#define _tensorsEXT_ (ppt->has_tensors && (index_md == perturbations_module_->index_md_tensors_))

#define _set_source_(index)                                   \
  sources_[index_md][index_ic * tp_size_[index_md] + (index)] \
          [index_tau * k_size_[index_md] + index_k]

/**
 * flags for various approximation schemes
 * (tca = tight-coupling approximation,
 *  rsa = radiation streaming approximation,
 *  ufa = massless neutrinos / ultra-relativistic relics fluid approximation)
 *
 * CAUTION: must be listed below in chronological order, and cannot be
 * reversible. When integrating equations for a given mode, it is only
 * possible to switch from left to right in the lists below.
 */

//@{

enum tca_flags { tca_on, tca_off };
enum rsa_flags { rsa_off, rsa_on };
enum tca_idm_dr_flags { tca_idm_dr_on, tca_idm_dr_off };
enum rsa_idr_flags { rsa_idr_off, rsa_idr_on };
enum ufa_flags { ufa_off, ufa_on };
enum ncdmfa_flags { ncdmfa_off, ncdmfa_on };

//@}

/**
 * labels for the way in which each approximation scheme is implemented
 */

//@{

enum idr_method { idr_free_streaming, idr_fluid }; /* for the idm-idr case */
enum tensor_methods { tm_photons_only, tm_massless_approximation, tm_exact };
enum vector_methods { vm_massless_approximation, vm_exact };

//@}

/**
 * List of coded gauges. More gauges can in principle be defined.
 */

//@{

enum class possible_gauges {
  newtonian,  /**< newtonian (or longitudinal) gauge */
  synchronous /**< synchronous gauge with \f$ \theta_{cdm} = 0 \f$ by convention */
};

//@}

//@{

/**
 * maximum number and types of selection function (for bins of matter density or cosmic shear)
 */
#define _SELECTION_NUM_MAX_ 100
enum selection_type { gaussian, tophat, dirac, tabulated };

//@}

//@{

/**
 * maximum number of k-values for perturbation output
 */
#define _MAX_NUMBER_OF_K_FILES_ 30

//@}

/**
 * Input parameters for the perturbation calculation.
 *
 * Computed perturbations and source tables belong to PerturbationsModule; this
 * structure holds the shared configuration read by InputModule.
 */

struct perturbs {
  /** @name - input parameters initialized by user in input module
   *  (all other quantities are computed in this module, given these
   *  parameters and the content of the 'precision', 'background' and
   *  'thermodynamics' structures) */

  //@{

  bool has_perturbations = false; /**< do we need to compute perturbations at all ? */

  bool has_cls =
      false; /**< do we need any harmonic space spectrum \f$ C_l \f$ (and hence Bessel functions, transfer functions, ...)? */

  bool has_scalars = true;  /**< do we need scalars? */
  bool has_vectors = false; /**< do we need vectors? */
  bool has_tensors = false; /**< do we need tensors? */

  bool has_ad  = true;  /**< do we need adiabatic mode? */
  bool has_bi  = false; /**< do we need isocurvature bi mode? */
  bool has_cdi = false; /**< do we need isocurvature cdi mode? */
  bool has_nid = false; /**< do we need isocurvature nid mode? */
  bool has_niv = false; /**< do we need isocurvature niv mode? */

  /* vector-mode initial conditions, 2410.03612 section 3 (`ic_v`) */
  bool has_iso_v = true;  /**< neutrino-photon velocity isocurvature (iso), the default */
  bool has_oct_v = false; /**< neutrino octupole (oct) */

  /* perturbed recombination */
  /** Do we want to consider perturbed temperature and ionization fraction? */
  bool has_perturbed_recombination = false;
  /** Neutrino contribution to tensors */
  enum tensor_methods tensor_method =
      tm_massless_approximation; /**< way to treat neutrinos in tensor perturbations(neglect, approximate as massless, take exact equations) */
  /** Neutrino contribution to vectors: ncdm as massless ur in one hierarchy, or its own */
  enum vector_methods vector_method = vm_massless_approximation;

  bool has_cl_cmb_temperature  = false; /**< do we need \f$ C_l \f$'s for CMB temperature? */
  bool has_cl_cmb_polarization = false; /**< do we need \f$ C_l \f$'s for CMB polarization? */
  bool has_cl_cmb_lensing_potential =
      false; /**< do we need \f$ C_l \f$'s for CMB lensing potential? */
  bool want_lcmb_full_limber =
      true; /**< use the separate full-Limber CMB lensing scheme above l_switch_limber */
  double k_max_lensing_extrapolated =
      0.; /**< k (1/Mpc) up to which the full-Limber CMB lensing source is continued past the last mode; 0 if it is not computed */
  bool has_cl_lensing_potential =
      false;                        /**< do we need \f$ C_l \f$'s for galaxy lensing potential? */
  bool has_cl_number_count = false; /**< do we need \f$ C_l \f$'s for density number count? */
  bool has_pk_matter       = false; /**< do we need matter Fourier spectrum? */
  bool has_density_transfers =
      false; /**< do we need to output individual matter density transfer functions? */
  bool has_vector_velocity_transfers =
      false; /**< do we need the vector-mode velocities and V (output `wTk`, w for vorticity)? */
  bool has_velocity_transfers =
      false; /**< do we need to output individual matter velocity transfer functions? */
  bool has_metricpotential_transfers =
      false; /**< do we need to output individual transfer functions for scalar metric perturbations? */
  bool has_Nbody_gauge_transfers =
      false; /**< should we convert density and velocity transfer functions to Nbody gauge? */

  bool has_nl_corrections_based_on_delta_m =
      false; /**< do we want to compute non-linear corrections with an algorithm relying on delta_m (like halofit)? */

  bool has_nc_density = false; /**< in dCl, do we want density terms ? */
  bool has_nc_rsd     = false; /**< in dCl, do we want redshift space distortion terms ? */
  bool has_nc_lens    = false; /**< in dCl, do we want lensing terms ? */
  bool has_nc_gr      = false; /**< in dCl, do we want gravity terms ? */

  int l_scalar_max = 2500; /**< maximum l value for CMB scalars \f$ C_l \f$'s */
  int l_scalar_max_lensing_margin =
      0; /**< the part of l_scalar_max that only feeds the lensing convolution (delta_l_max when lensed \f$ C_l \f$'s are asked for) */
  int l_vector_max = 500; /**< maximum l value for CMB vectors \f$ C_l \f$'s */
  int l_tensor_max = 500; /**< maximum l value for CMB tensors \f$ C_l \f$'s */
  int l_lss_max =
      300; /**< maximum l value for LSS \f$ C_l \f$'s (density and lensing potential in  bins) */
  double k_max_for_pk =
      1.; /**< maximum value of k in 1/Mpc in P(k) (if \f$ C_l \f$'s also requested, overseeded by value kmax inferred from l_scalar_max if it is bigger) */

  int selection_num                          = 1;        /**< number of selection functions
                                                   (i.e. bins) for matter density \f$ C_l \f$'s */
  enum selection_type selection              = gaussian; /**< type of selection functions */
  double selection_mean[_SELECTION_NUM_MAX_] = {
      1.}; /**< centers of selection functions; element [0] default 1 */
  double selection_width[_SELECTION_NUM_MAX_] = {
      0.1}; /**< widths of selection functions; element [0] default 0.1 */

  int switch_sw =
      1; /**< in temperature calculation, do we want to include the intrinsic temperature + Sachs Wolfe term? */
  int switch_eisw =
      1; /**< in temperature calculation, do we want to include the early integrated Sachs Wolfe term? */
  int switch_lisw =
      1; /**< in temperature calculation, do we want to include the late integrated Sachs Wolfe term? */
  int switch_dop = 1; /**< in temperature calculation, do we want to include the Doppler term? */
  int switch_pol =
      1; /**< in temperature calculation, do we want to include the polarization-related term? */
  double eisw_lisw_split_z =
      120; /**< at which redshift do we define the cut between eisw and lisw ?*/

  bool store_perturbations = false; /**< Do we want to store perturbations? */
  int k_output_values_num  = 0;     /**< Number of perturbation outputs (default=0) */
  double k_output_values
      [_MAX_NUMBER_OF_K_FILES_]{}; /**< List of k values where perturbation output is requested. */

  double three_ceff2_ur =
      1.; /**< 3 x effective squared sound speed for the ultrarelativistic perturbations */
  double three_cvis2_ur =
      1.; /**< 3 x effective viscosity parameter for the ultrarelativistic perturbations */
  double G_eff_ur = 0.;

  double z_max_pk =
      0.; /**< when we compute only the matter spectrum / transfer functions, but not the CMB, we are sometimes interested to sample source functions at very high redshift, way before recombination. This z_max_pk will then fix the initial sampling time of the sources. */

  //@}

  /** @name - gauge in which to perform the calculation */

  //@{

  possible_gauges gauge =
      possible_gauges::synchronous; /**< gauge in which to perform this calculation */

  //@}

  /** @name - list of conformal time values in the source table
      (common to all modes and types) */

  //@{

  double selection_min_of_tau_min =
      0.0; /**< used in presence of selection functions (for matter density, cosmic shear...) */
  double selection_max_of_tau_max =
      0.0; /**< used in presence of selection functions (for matter density, cosmic shear...) */

  double selection_delta_tau =
      0.0; /**< used in presence of selection functions (for matter density, cosmic shear...) */

  double* selection_tau_min =
      nullptr; /**< value of conformal time below which W(tau) is considered to vanish for each bin */
  double* selection_tau_max =
      nullptr; /**< value of conformal time above which W(tau) is considered to vanish for each bin */
  double* selection_tau = nullptr; /**< value of conformal time at the center of each bin */
  double* selection_function =
      nullptr; /**< selection function W(tau), normalized to \f$ \int W(tau) dtau=1 \f$, stored in selection_function[bin*tau_size_+index_tau] */

  //@}

  /** @name - technical parameters */

  //@{

  short perturbations_verbose =
      0; /**< flag regulating the amount of information sent to standard output (none if set to zero) */

  //@}
};

/**
 * Structure containing the indices and the values of the perturbation
 * variables which are integrated over time (as well as their
 * time-derivatives). For a given wavenumber, the size of these
 * vectors changes when the approximation scheme changes.
 */

struct perturb_vector {
  // Per-species perturbation layouts, parallel to all_species_ (lex-key order).
  // Each thread allocates its own pv, so this storage is per-thread.
  std::vector<std::unique_ptr<BaseSpecies::PerturbLayout>> species_layouts;

  // Non-owning view into species_layouts: the species that registered ≥1
  // perturbation variable in THIS pv's mode (no-ops like Lambda excluded).
  // Scalar-mode construction keeps scalar fields last so their Newtonian
  // stress-energy evaluation sees the complete shear accumulated from other
  // species. Consumed by the scalar/vector/tensor RHS dispatch loops.
  struct ActiveSpecies {
    const BaseSpecies* species;
    const BaseSpecies::PerturbLayout* layout;
  };
  std::vector<ActiveSpecies> active_species;

  // Non-owning view into species_layouts: the species that emit a per-species
  // transfer source (delta_g, delta_cdm, delta_ncdm, ...), in lex-key order.
  // Source-column membership is k-independent (fixed in
  // perturb_indices_of_perturbs); this list materialises it per pv so
  // perturb_sources dispatches FillSources by pointer. Empty in runs
  // without dTk/mTk/k_output, so that per-sample loop is skipped entirely.
  struct SourceSpecies {
    const BaseSpecies* species;
    const BaseSpecies::PerturbLayout* layout;
  };
  std::vector<SourceSpecies> source_species;

  // Always-present species, resolved once per pv (non-owning, into
  // species_layouts). Base-typed because perturbations.h cannot see the nested
  // PhotonsSpecies/BaryonsSpecies::PerturbLayout types (photons.h/baryons.h
  // include perturbations.h). Read sites static_cast to the concrete type.
  BaseSpecies::PerturbLayout* photon_layout = nullptr;
  BaseSpecies::PerturbLayout* baryon_layout = nullptr;
  BaseSpecies::PerturbLayout* cdm_layout    = nullptr;

  /* Photons bare fields removed — use pv->species_layouts[g_i] (PhotonsSpecies::PerturbLayout). */
  /* Baryons bare fields removed — use pv->species_layouts[b_i] (BaryonsSpecies::PerturbLayout). */
  /* CDM bare fields removed — use pv->species_layouts[cdm_i] (CDMSpecies::PerturbLayout). */
  /* IDM_DR bare fields removed — use
     IDM_DR_IDR_Species::idm_dr_layout(*pv->species_layouts[idm_dr_idr_i]). */
  /* IDM_DRMD bare fields removed — use
     IDM_DRMD_IDR_DRMD_Species::idm_drmd_layout(*pv->species_layouts[idm_drmd_idr_drmd_i]). */
  /* DCDM bare fields removed — use DCDM_DR_Species::dcdm_layout(*pv->species_layouts[dcdm_dr_i]). */
  /* UR bare fields removed — use pv->species_layouts[ur_i] (UltraRelativisticSpecies::PerturbLayout). */
  /* IDR bare fields removed — use
     IDM_DR_IDR_Species::idr_layout(*pv->species_layouts[idm_dr_idr_i]). */
  /* IDR_DRMD bare fields removed — use
     IDM_DRMD_IDR_DRMD_Species::idr_drmd_layout(*pv->species_layouts[idm_drmd_idr_drmd_i]). */

  /* perturbed recombination */
  int index_pt_perturbed_recombination_delta_temp = -1; /**< Gas temperature perturbation */
  int index_pt_perturbed_recombination_delta_chi  = -1; /**< Inionization fraction perturbation */

  int index_pt_eta = -1; /**< synchronous gauge metric perturbation eta*/
  int index_pt_phi = -1; /**< newtonian gauge metric perturbation phi */
  int index_pt_V   = -1; /**< vector metric perturbation V (eqs. 12-14 of astro-ph/9709066), in both
                           gauges: the synchronous gauge only shifts the velocities, v = v_newt - V */

  int index_pt_gw    = -1; /**< tensor metric perturbation h (gravitational waves) */
  int index_pt_gwdot = -1; /**< its time-derivative */

  /** Tensor "relativistic neutrino" Boltzmann hierarchy. Unlike the scalar/vector
      hierarchies this is NOT owned by a species: it is a single hierarchy sourced
      by the gravitational waves (index_pt_gwdot) and exists whenever
      evolve_tensor_ur_ is set — i.e. when any massless relativistic species
      contributes, be it the ultra-relativistic neutrinos or massive ncdm under the
      massless approximation. The perturb_vector owns it and the perturbations
      module registers/evolves it directly (formerly the bare index_pt_*_ur fields). */
  struct TensorRelativisticLayout {
    int idx_delta = -1; /**< was index_pt_delta_ur */
    int idx_theta = -1; /**< was index_pt_theta_ur */
    int idx_shear = -1; /**< was index_pt_shear_ur */
    int idx_l3    = -1; /**< was index_pt_l3_ur (only registered when l_max >= 3) */
    int l_max     = -1; /**< was l_max_ur */
  } tensor_ur_layout;

  /** Vector "relativistic neutrino" Boltzmann hierarchy, like the tensor one: ur, and ncdm
      in the massless approximation, in one hierarchy owned by the perturb_vector, written in
      the photons' basis (PhotonsSpecies::VectorFreeStreamingDerivs). Not evolved while
      radiation streaming is on (class_public v3.4.0). */
  struct VectorRelativisticLayout {
    int idx  = -1; /**< first slot */
    int size = -1; /**< number of slots */
  } vector_ur_layout;

  int pt_size = 0; /**< size of perturbation vector */

  std::vector<double> y;  /**< vector of perturbations to be integrated */
  std::vector<double> dy; /**< time-derivative of the same vector */

  std::vector<int> used_in_sources; /**< boolean array specifying which
                           perturbations enter in the calculation of
                           source functions */
};

/**
 * Workspace containing, among other things, the value at a given time
 * of all background/perturbed quantities, as well as their indices.
 * There will be one such structure created for each mode
 * (scalar/.../tensor) and each thread (in case of parallel computing)
 */

struct perturb_workspace {
  /** @name - all possible useful indices for those metric
      perturbations which are not integrated over time, but just
      inferred from Einstein equations. "_mt_" stands for "metric".*/

  //@{

  int index_mt_psi           = -1; /**< psi in longitudinal gauge */
  int index_mt_phi_prime     = -1; /**< (d phi/d conf.time) in longitudinal gauge */
  int index_mt_h_prime       = -1; /**< h' (wrt conf. time) in synchronous gauge */
  int index_mt_h_prime_prime = -1; /**< h'' (wrt conf. time) in synchronous gauge */
  int index_mt_eta_prime     = -1; /**< eta' (wrt conf. time) in synchronous gauge */
  int index_mt_alpha = -1; /**< \f$ \alpha = (h' + 6 \eta') / (2 k^2) \f$ in synchronous gauge */
  int index_mt_alpha_prime = -1; /**< \f$ \alpha'\f$ wrt conf. time) in synchronous gauge */
  int index_mt_gw_prime_prime =
      -1; /**< second derivative wrt conformal time of gravitational wave field, often called h */
  int index_mt_V_prime = -1; /**< V', the derivative of the vector metric perturbation */
  int mt_size          = 0;  /**< size of metric perturbation vector */

  //@}

  /** @name - value at a given time of all background/perturbed
      quantities
  */

  //@{

  std::vector<double> pvecback;   /**< background quantities */
  std::vector<double> pvecthermo; /**< thermodynamics quantities */
  std::vector<double> pvecmetric; /**< metric quantities */
  /* Single owner of the perturb_vector; species methods receive a
     non-owning raw pointer via pv.get() (used transiently while the
     workspace is alive, never stored or shared). */
  std::unique_ptr<perturb_vector> pv; /**< owning pointer to vector of
                                 integrated perturbations and their
                                 time-derivatives */

  /** Per-species per-k working memory, parallel to all_species_ (same indexing as
   *  pv->species_layouts, so a species reaches its own with collection_index_).
   *  Entries are null for species that need none. Filled once in
   *  perturb_workspace_init; unlike the layouts it is NOT rebuilt at approximation
   *  switches. See BaseSpecies::PerturbScratch for why hot-path scratch belongs
   *  here rather than on the species. */
  std::vector<std::unique_ptr<BaseSpecies::PerturbScratch>> species_scratch;
  /** Parallel to all_species_: each species' first slot in approx, or -1 (scalars
   *  only). See BaseSpecies::ApproximationCount. */
  std::vector<int> species_approx_index;

  double delta_rho        = 0.0; /**< total density perturbation (gives delta Too) */
  double rho_plus_p_theta = 0.0; /**< total (rho+p)*theta perturbation (gives delta Toi) */
  double rho_plus_p_shear = 0.0; /**< total (rho+p)*shear (gives delta Tij) */
  double delta_p          = 0.0; /**< total pressure perturbation (gives Tii) */

  double rho_plus_p_tot = 0.0; /**< total (rho+p) (used to infer theta_tot from rho_plus_p_theta) */

  double gw_source =
      0.0; /**< stress-energy source term in Einstein's tensor equations (gives Tij[tensor]) */
  double vector_source_pi =
      0.0; /**< the anisotropic stress in the equation of V: a^2 p pi^(1), summed over species */

  /* Module-owned approximation closures. Computed by the perturbations module
     (perturb_tca_slip_and_shear and perturb_rsa_* / perturb_rsa_idr_*, the
     latter run inside perturb_einstein after the metric solve because they
     depend on h'/phi') and then read — read-only — by the relevant species
     (photons, ultra-relativistic, IDM_DR). These are not per-species private
     state despite the species-suffixed names: they live here because the module
     owns the approximation machinery and several consumers cross species. */
  double tca_shear_g = 0.0; /**< photon shear in tight-coupling approximation */
  double tca_slip    = 0.0; /**< photon-baryon slip in tight-coupling approximation */
  double tca_T2_vector =
      0.0; /**< vector modes: the photon quadrupole Theta_2^(1) under tight coupling */
  double tca_slip_vector =
      0.0; /**< vector modes: the slip v_b - v_g under tight coupling (eq. 2.36 of 2410.03612) */
  double rsa_delta_g  = 0.0; /**< photon density in radiation streaming approximation */
  double rsa_theta_g  = 0.0; /**< photon velocity in radiation streaming approximation */
  double rsa_delta_ur = 0.0; /**< photon density in radiation streaming approximation */
  double rsa_theta_ur = 0.0; /**< photon velocity in radiation streaming approximation */
  double rsa_delta_idr =
      0.0; /**< interacting dark radiation density in dark radiation streaming approximation */
  double rsa_theta_idr =
      0.0; /**< interacting dark radiation velocity in dark radiation streaming approximation */

  /** Stress-energy of the cold and of the other species that cluster as matter, from
   *  perturb_total_stress_energy(). perturb_matter_sources() makes delta_m, theta_m, delta_cb and
   *  theta_cb of it, for the sources only. */
  BaseSpecies::StressEnergyContribution matter_cold;
  BaseSpecies::StressEnergyContribution matter_warm;

  double delta_m = 0.0; /**< relative density perturbation of all non-relativistic species */
  double theta_m = 0.0; /**< velocity divergence theta of all non-relativistic species */

  double delta_cb = 0.0; /**< relative density perturbation of only cdm and baryon */
  double theta_cb = 0.0; /**< velocity divergence theta of only cdm and baryon */

  /** 1 + w of the species summed in delta_m and delta_cb, sum(rho+p)/sum(rho). theta_m and
   *  theta_cb are (rho+p)-weighted, so the comoving densities need this factor (#497). */
  double one_plus_w_m  = 1.0;
  double one_plus_w_cb = 1.0;

  /* Module-owned PPF closure. Written by PpfComponent::ComputePpf during
     stress-energy assembly (it depends on the totals of every other species),
     then read back by the module totals and by the component's own
     derivs/sources. PPF is defined relative to the global stress-energy, so
     this is genuine module-level coupling state, not component-private scratch.
     (The S quantity of eq. 15 in 0808.3125 is a closure-internal temporary.) */
  double delta_rho_ppf        = 0.0; /**< density perturbation of the PPF component */
  double delta_p_ppf          = 0.0; /**< its pressure perturbation */
  double rho_plus_p_theta_ppf = 0.0; /**< its (rho + p) theta */
  double Gamma_prime_ppf      = 0.0; /**< Gamma' of the PPF scheme (eq. 14 in 0808.3125) */

  FILE* perturb_output_file = nullptr; /**< filepointer to output file*/
  int index_ikout           = -1; /**< index for output k value (when k_output_values is set) */

  //@}

  /** @name - pre-computed scalar perturbation context, populated by
   *  perturb_derivs() before calling species::PerturbDerivs(). */
  //@{
  PerturbScalarContext scalar_ctx;
  //@}

  /** @name - indices useful for searching background/thermo quantities in tables */

  //@{

  short inter_mode =
      0; /**< flag defining the method used for interpolation background/thermo quantities tables */

  int last_index_back =
      0; /**< the background interpolation function background_at_tau() keeps memory of the last point called through this index */
  double tau_tables =
      -1.; /**< time at which perturb_tables_at_tau() filled pvecback and pvecthermo, -1 for none: valid during a run of the evolver, whose callbacks fill them in no other way */
  int last_index_thermo =
      0; /**< the thermodynamics interpolation function thermodynamics_at_z() keeps memory of the last point called through this index */

  //@}

  /** @name - approximations used at a given time */

  //@{

  int index_ap_tca        = -1; /**< index for tight-coupling approximation */
  int index_ap_rsa        = -1; /**< index for radiation streaming approximation */
  int index_ap_tca_idm_dr = -1; /**< index for dark tight-coupling approximation (idm-idr) */
  int index_ap_rsa_idr    = -1; /**< index for dark radiation streaming approximation */
  int index_ap_ufa        = -1; /**< index for ur fluid approximation */
  int index_ap_ncdmfa     = -1; /**< index for ncdm fluid approximation */
  int ap_size             = 0;  /**< number of relevant approximations for a given mode */

  std::vector<int>
      approx; /**< array of approximation flags holding at a given time: approx[index_ap] */

  //@}

  /** @name - approximations used at a given time */

  //@{

  int max_l_max = 0; /**< maximum l_max for any multipole */
  std::vector<double>
      s_l; /**< array of freestreaming coefficients \f$ s_l = \sqrt{1-K*(l^2-1)/k^2} \f$*/
  FreeStreaming streaming; /**< the couplings of neighbouring multipoles that follow from s_l */
  double cotKgen =
      0.0; /**< generalised cot(sqrt(|K|)*tau)/k, for closing free-streaming hierarchies; valid for all modes */

  //@}
};

#endif
