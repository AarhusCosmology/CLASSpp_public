#ifndef PERTURBATIONS_MODULE_H
#define PERTURBATIONS_MODULE_H

#include <array>
#include <memory>
#include <mutex>
#include <vector>

#include "base_module.h"
#include "distortion_hierarchy.h"
#include "evolver_options.h"
#include "input_module.h"
#include "modes_module.h"

class PpfComponent;
class ModifiedGravity;
class IDM_DR_IDR_Species;
class FluidSpecies;
class PhotonsSpecies;

/* Resolved-once views into PerturbationsModule's frozen all_species_ collection.
   The module owns several numerical approximation schemes (TCA/RSA/UFA/ncdmfa),
   the Einstein/metric equations, and output conventions that legitimately
   reference specific named species; these handles give that module-owned logic
   O(1) access to the relevant species' data, replacing per-step/per-sample/per-k
   O(n) string-keyed scans of all_species_ (frozen after construction) and the
   per-step downcasts that accompanied them. Resolved by ResolveSpecies() in the
   ctor. */
struct ResolvedSpecies {
  const IDM_DR_IDR_Species* idm_dr_idr = nullptr;                 // TCA-idm_dr, RSA-idr
  std::size_t idm_dr_idr_index   = static_cast<std::size_t>(-1);  // its species_layouts[] index
  const PpfComponent* ppf        = nullptr;                       // the PPF-closed component
  const ModifiedGravity* gravity = nullptr;                       // replaces GR's Einstein eqs
  const BaseSpecies* lambda      = nullptr;             // excluded from rho_tot (delta_tot)
  int idr_nature                 = idr_free_streaming;  // absorbs idr_nature_
  std::size_t cdm_index          = static_cast<std::size_t>(-1);  // h source (sync gauge)
  const BaseSpecies* cdm         = nullptr;  // sync gauge, isocurvature fractions
  const FluidSpecies* fluid      = nullptr;  // the w_fld checks of perturb_init
  /* The photons, whichever basis their hierarchy uses: tight coupling, radiation streaming,
     the CMB sources and the gravitational-wave source go through PhotonsSpecies' hooks. */
  const PhotonsSpecies* photons = nullptr;

  std::vector<const BaseSpecies*> ur;  // UR and its subclasses: UFA, RSA-ur, tensor rho
};

class PerturbationsModule : public BaseModule, public ModeGrid {
 public:
  // The single PPF component (the fluid with use_ppf = yes, or the sign-switching
  // Lambda), or nullptr. PPF is a closure defined relative to the whole universe,
  // so the module calls it once the other species have tallied. Resolved once in
  // the ctor.
  const PpfComponent* ppf() const {
    return resolved_.ppf;
  }
  /** The species that modifies gravity, or nullptr. */
  const ModifiedGravity* gravity() const {
    return resolved_.gravity;
  }

  PerturbationsModule(InputModulePtr input_module,
                      BackgroundModulePtr background_module,
                      ThermodynamicsModulePtr thermodynamics_module,
                      const ModeGrid& modes,
                      const DistortionsModulePtr& distortions_module);
  ~PerturbationsModule();
  /** The name of a scalar initial condition, or with index_md = index_md_vectors_ of a vector
      one, for file names and headers. */
  void perturb_output_firstline_and_ic_suffix(int index_ic,
                                              std::string& first_line,
                                              std::string& ic_suffix,
                                              int index_md = -1) const;
  /** The transfer functions at redshift z, as named columns: one table per initial
      condition, in the order of index_ic. Nothing is checked at initialisation: a repeated
      column name (two species instances named alike) fails here. */
  std::vector<OutputTable> GetTransferTables(file_format output_format, double z) const;
  /** As GetTransferTables, at a node of the late-time (ln_tau) sampling instead of an
      interpolation to a redshift. Exact, cheaper, and the only way to reach the topmost node,
      whose round trip through z lands just outside the tabulation range.
      Design: docs/superpowers/specs/2026-09-16-classy-lss-methods-design.md */
  std::vector<OutputTable> GetTransferTablesAtIndexTau(file_format output_format,
                                                       int index_tau) const;
  /** The vector-mode transfer functions at z (output 'wTk'): V and the velocities (vorticities)
      of photons, baryons and ur, one table per vector initial condition. */
  std::vector<OutputTable> GetVectorTransferTables(double z) const;
  /** The evolution of the perturbations of mode index_md at each of the k_output_values,
      as in the perturbations_k*.dat files: one table per k, in the order of the input. With
      several initial conditions, the rows of each follow those of the one before, in the
      order of index_ic. */
  std::vector<OutputTable> GetPerturbationTables(int index_md) const;
  /** The monopoles of the distortion at the k_output_values (sd_anisotropies = yes), in ascending
      order: the amplitudes of FrequencyHierarchy, beside the temperature, until the photons stream freely. */
  const std::vector<OutputTable>& GetDistortionTables() const {
    return distortion_tables_;
  }
  /** The redshifts of the late-time sampling ln_tau_, on which P(k,z) and the transfer
      functions are tabulated, decreasing to today. */
  std::vector<double> GetLateTimeRedshifts() const;
  /** The k axis of the scalar transfer grids (classy's get_transfer_and_k_and_z). Refuses
   *  (severe) without dTk or vTk in the output, without scalar modes, and with more than one
   *  initial condition, which the grids have no axis for. */
  std::vector<double> GetScalarTransferK() const;

  /** Accessors that expose protected BaseModule pointers to species code. */
  const background* GetBackground() const noexcept {
    return pba;
  }
  const perturbs* GetPerturbs() const noexcept {
    return ppt;
  }
  const precision* GetPrecision() const noexcept {
    return ppr;
  }
  /* Return by const reference: these are called from the perturbation RHS, and
     returning the shared_ptr by value made every call a pair of atomic refcount
     RMWs on one control block shared by all worker threads. That cache line
     ping-ponged across cores (catastrophically across the P/E cluster boundary)
     and cost up to 5.5x on the Perturbations stage at 11 threads. */
  const BackgroundModulePtr& GetBackgroundModule() const {
    return background_module_;
  }
  const ThermodynamicsModulePtr& GetThermodynamicsModule() const {
    return thermodynamics_module_;
  }

  /** Write a value into the source table at (mode, ic, type, tau, k). */
  void SetSourceValue(
      int index_md, int index_ic, int index_tp, int index_tau, int index_k, double value) {
    sources_[index_md][index_ic * tp_size_[index_md] + index_tp]
            [index_tau * k_size_[index_md] + index_k] = value;
  }

  /** @name - flags and indices running on types (temperature, polarization, lensing, ...) */

  //@{

  /* remember that the temperature source function includes three
     terms that we call 0,1,2 (since the strategy in class v > 1.7 is
     to avoid the integration by part that would reduce the source to
     a single term) */
  int index_tp_t0_              = -1; /**< index value for temperature (j=0 term) */
  int index_tp_t1_              = -1; /**< index value for temperature (j=1 term), scalars */
  int index_tp_vector_t1_       = -1; /**< temperature (j=1 term), vectors: a separate index, since
                                     the sources of each mode are numbered from the common ones */
  int index_tp_V_               = -1; /**< vectors: the metric perturbation V (wTk) */
  int index_tp_vector_theta_g_  = -1; /**< vectors: photon velocity (wTk) */
  int index_tp_vector_theta_b_  = -1; /**< vectors: baryon velocity (wTk) */
  int index_tp_vector_theta_ur_ = -1; /**< vectors: ur velocity (wTk) */
  int index_tp_t2_              = -1; /**< index value for temperature (j=2 term) */
  int index_tp_p_               = -1; /**< index value for polarization */
  /** anisotropies of the distortions: three sources as for the temperature, of mu and then of y */
  int index_tp_sd_mu_     = -1;
  int index_tp_sd_y_      = -1;
  int index_tp_delta_tot_ = -1; /**< index value for total density fluctuation */

  int index_tp_theta_m_   = -1; /**< index value for matter velocity fluctuation */
  int index_tp_theta_cb_  = -1; /**< index value for theta cb */
  int index_tp_theta_tot_ = -1; /**< index value for total velocity fluctuation */

  int index_tp_phi_          = -1; /**< index value for metric fluctuation phi */
  int index_tp_phi_prime_    = -1; /**< index value for metric fluctuation phi' */
  int index_tp_phi_plus_psi_ = -1; /**< index value for metric fluctuation phi+psi */
  int index_tp_psi_          = -1; /**< index value for metric fluctuation psi */
  int index_tp_h_            = -1; /**< index value for metric fluctuation h */
  int index_tp_h_prime_      = -1; /**< index value for metric fluctuation h' */
  int index_tp_eta_          = -1; /**< index value for metric fluctuation eta */
  int index_tp_eta_prime_    = -1; /**< index value for metric fluctuation eta' */
  int index_tp_H_T_Nb_prime_ = -1; /**< index value for metric fluctuation H_T_Nb' */
  int index_tp_k2gamma_Nb_ =
      -1; /**< index value for metric fluctuation gamma times k^2 in Nbody gauge */

  int index_tp_delta_m_  = -1; /**< index value for matter density fluctuation */
  int index_tp_delta_cb_ = -1; /**< index value for delta cb */
  std::vector<int>
      tp_size_; /**< number of types tp_size[index_md] included in computation for each mode */

  // Resolved-once views into the frozen all_species_ collection (ResolvedSpecies
  // is defined at file scope above). Resolved by ResolveSpecies() in the ctor.
  ResolvedSpecies resolved_;

  void ResolveSpecies(); /**< resolve `resolved_` once; called from the ctor */

  /**< Per-species flag, parallel to all_species_: does this species emit a
       per-species transfer source (delta_g, delta_cdm, delta_ncdm, ...)? Set
       once in perturb_indices_of_perturbs() from the same index_type advancement
       that drives RegisterTransferSourceIndices; k-independent. Each
       perturb_vector materialises the flagged species into pv->source_species
       (pointer + layout) for per-sample FillSources dispatch. All-false when no
       dTk/mTk/k_output is requested. */
  std::vector<char> species_emits_source_;

  bool has_source_t_       = false; /**< do we need source for CMB temperature? */
  bool has_source_p_       = false; /**< do we need source for CMB polarization? */
  bool has_source_sd_      = false; /**< do we need sources for mu and y? */
  bool has_source_delta_m_ = false; /**< do we need source for delta of total matter? */
  bool has_source_delta_cb_ =
      false; /**< do we ALSO need source for delta of ONLY cdm and baryon? */
  bool has_source_delta_tot_ = false; /**< do we need source for delta total? */
  bool has_source_theta_m_   = false; /**< do we need source for theta of total matter? */
  bool has_source_theta_cb_ =
      false; /**< do we ALSO need source for theta of ONLY cdm and baryon? */
  bool has_source_theta_tot_    = false; /**< do we need source for theta total? */
  bool has_source_phi_          = false; /**< do we need source for metric fluctuation phi? */
  bool has_source_phi_prime_    = false; /**< do we need source for metric fluctuation phi'? */
  bool has_source_phi_plus_psi_ = false; /**< do we need source for metric fluctuation (phi+psi)? */
  bool has_source_psi_          = false; /**< do we need source for metric fluctuation psi? */
  bool has_source_h_            = false; /**< do we need source for metric fluctuation h? */
  bool has_source_h_prime_      = false; /**< do we need source for metric fluctuation h'? */
  bool has_source_eta_          = false; /**< do we need source for metric fluctuation eta? */
  bool has_source_eta_prime_    = false; /**< do we need source for metric fluctuation eta'? */
  bool has_source_H_T_Nb_prime_ = false; /**< do we need source for metric fluctuation H_T_Nb'? */
  bool has_source_k2gamma_Nb_ =
      false; /**< do we need source for metric fluctuation gamma in Nbody gauge? */

  /** @name - arrays storing the evolution of all sources for given k values, passed as k_output_values */
  //@{

  std::vector<std::vector<std::vector<OutputTable>>>
      k_output_tables_; /**< The perturbations at k_output_values, k_output_tables_[index_md][index_ic][index_ikout],
                             one row per output time. Each table is filled by the one task that integrates its mode,
                             initial condition and wavenumber. */
  //@}

  /** @name - source functions interpolation table */

  //@{

  std::vector<std::vector<std::vector<double>>> sources_; /**< Source interpolation table
                         sources[index_md]
                         [index_ic * perturbations_module_->tp_size_[index_md] + index_tp]
                         [index_tau * perturbations_module_->k_size_ + index_k] */

  //@}
  /** @name - arrays related to the interpolation table for sources at late times, corresponding to z < z_max_pk (used for Fourier transfer function and spectra output) */
  //@{

  std::vector<double>
      ln_tau_; /**< log of the arrau tau_sampling, covering only the final time range required for the output of
                            Fourier transfer functions (used for interpolations) */
  int ln_tau_size_ = 0; /**< number of values in this array */

  //@}

  std::vector<double> tau_sampling_; /**< array of tau values */
  std::vector<double> tau_breaks_;   /**< the species' PerturbationBreaks, ascending in tau */

  /** Evolver step statistics, summed over every wavenumber and every thread.
   *
   *  These used to be process-wide atomics inside the explicit-RK evolver,
   *  incremented once per STEP across threads. They are now per-call counters
   *  that each task accumulates here once, under the mutex below -- thousands of
   *  times fewer synchronisations, and no global state. Filled unconditionally,
   *  because a plain increment per step is free; the histograms beside them are
   *  not, and are collected only when ppr->evolver_histograms asks. */
  EvolverStats evolver_stats_;
  ErkHistograms erk_histograms_;
  std::mutex evolver_stats_mutex_; /**< guards the two above; taken once per task */
  int tau_size_ = 0;               /**< number of values in this array */

 private:
  std::vector<double> perturb_transfers_of_row(int index_tau, int index_md) const;
  std::vector<double> perturb_transfers_at_z(double z, int index_md) const;
  std::vector<double> perturb_transfers_at_index_tau(int index_tau, int index_md) const;
  std::vector<OutputTable> TransferTables(file_format output_format,
                                          const std::vector<double>& tkfull,
                                          int index_md) const;
  void perturb_sources_at_tau(
      int index_md, int index_ic, int index_tp, double tau, double* psource) const;
  void perturb_init();
  void perturb_indices_of_perturbs();
  void perturb_timesampling_for_sources();
  void perturb_workspace_init(int index_md, perturb_workspace* ppw);
  void perturb_solve(int index_md, int index_ic, int index_k, perturb_workspace* ppw);
  void perturb_prepare_k_output();
  int perturb_find_approximation_number(int index_md,
                                        double k,
                                        perturb_workspace* ppw,
                                        double tau_ini,
                                        double tau_end,
                                        std::vector<int>& interval_number_of);
  void perturb_find_approximation_switches(int index_md,
                                           double k,
                                           perturb_workspace* ppw,
                                           double tau_ini,
                                           double tau_end,
                                           double precision,
                                           const std::vector<int>& interval_number_of,
                                           std::vector<double>& interval_limit,
                                           std::vector<std::vector<int>>& interval_approx);
  /** Moves phi by @p phi_step at an approximation switch, and every species with it: an impulse of
   *  phi' (PerturbSwitchContext::phi_step). */
  void StepNewtonianPhi(double tau, double phi_step, perturb_workspace* ppw);
  void perturb_vector_init(
      int index_md, int index_ic, double k, double tau, perturb_workspace* ppw, const int* pa_old);
  /** 8piG/3 times the matter, radiation and free-streaming radiation densities at an early time, every species
      counted as matter or radiation (a non-cold, non-relativistic one split by its pressure). */
  struct EarlyDensities {
    double rho_m;
    double rho_r;
    double rho_nu;
  };
  EarlyDensities early_densities(const double* pvecback) const;
  /** 8piG/3 times the density of the species on the tensor or vector hierarchy of relativistic
      neutrinos: ur, and ncdm (3 p) when the mode's method is the massless approximation. */
  double relativistic_hierarchy_rho(const double* pvecback, bool with_massless_ncdm) const;
  /** Vector modes: the photons (in the TAM variables), their polarisation source P^(1) and the
      baryon velocity, under any approximation, all in the frame of the gauge, from y and the
      background and thermodynamics in ppw (which must be those of the time of y). */
  struct VectorPhotonBaryonState {
    double theta_g  = 0.; /**< photon dipole Theta_1^(1) */
    double theta2_g = 0.; /**< photon quadrupole Theta_2^(1) */
    double P        = 0.; /**< P^(1) */
    double theta_b  = 0.; /**< baryon velocity */
  };
  VectorPhotonBaryonState vector_photon_baryon_state(const double* y,
                                                     double k,
                                                     const perturb_workspace* ppw) const;
  /** Vector modes under tight coupling: the photon quadrupole Theta_2^(1) (eq. 3.32 of
      2410.03612) and the slip v_b - v_g (eq. 2.36), from y and the background and
      thermodynamics in ppw. Computed where they are needed rather than stored: the evolver
      calls perturb_sources and perturb_print_variables at interpolated times, without
      perturb_derivs. */
  struct VectorTca {
    double T2   = 0.;
    double slip = 0.;
  };
  VectorTca vector_tight_coupling(const double* y, double k, const perturb_workspace* ppw) const;
  void perturb_initial_conditions(
      int index_md, int index_ic, double k, double tau, perturb_workspace* ppw);
  void perturb_approximations(int index_md, double k, double tau, perturb_workspace* ppw);
  void perturb_einstein(int index_md, double k, double tau, double* y, perturb_workspace* ppw);
  void perturb_total_stress_energy(int index_md, double k, double* y, perturb_workspace* ppw);
  void perturb_sources(
      double tau, double* y, double* dy, int index_tau, perturb_parameters_and_workspace* pppaw);
  void perturb_print_variables(double tau,
                               double* y,
                               double* dy,
                               perturb_parameters_and_workspace* pppaw);
  void perturb_derivs(double tau, double* y, double* dy, perturb_parameters_and_workspace* pppaw);
  void perturb_tables_at_tau(double tau, perturb_workspace* ppw) const;
  void perturb_matter_sources(double k, perturb_workspace* ppw) const;

  void perturb_derivs_diagonal(double tau,
                               double* y,
                               double* diag,
                               perturb_parameters_and_workspace* pppaw);
  void perturb_tca_slip_and_shear(const double* y, perturb_parameters_and_workspace* pppaw);
  void perturb_rsa_delta_and_theta(double k,
                                   const double* y,
                                   double a_prime_over_a,
                                   perturb_workspace* ppw);
  void perturb_rsa_idr_delta_and_theta(double k,
                                       const double* y,
                                       double a_prime_over_a,
                                       perturb_workspace* ppw) const;
  struct FreeStreamingResponse {
    double delta = 0.;
    double theta = 0.;
  };
  FreeStreamingResponse free_streaming_response(double k,
                                                const double* y,
                                                double a_prime_over_a,
                                                const perturb_workspace* ppw) const;

  /** What the distortions respond to, at one time of the scalar modes. */
  DistortionHierarchy::Driver DistortionDriver(double tau,
                                               double* y,
                                               std::vector<double>& dy,
                                               perturb_parameters_and_workspace* pppaw);
  /** The times at which the distortions of wavenumber k need their drivers, from tau_start to
      tau_end, and all of tau_sampling_. */
  std::vector<double> DistortionSampling(double k, double tau_start, double tau_end) const;
  void StoreDistortions(int index_ikout,
                        const std::vector<DistortionHierarchy::Driver>& drivers,
                        const std::vector<DistortionHierarchy::Multipoles>& distortions,
                        double tau_streaming);

  /** The sources of mu and y at one wavenumber, from those of the temperature and what is left. */
  void DistortionSources(int index_ic,
                         int index_k,
                         const std::vector<DistortionHierarchy::Driver>& drivers,
                         const std::vector<DistortionHierarchy::Multipoles>& distortions);

  std::unique_ptr<const DistortionHierarchy> distortion_hierarchy_; /**< if sd_anisotropies */
  /** mu or y in the channels: the share of each amplitude, and the response to a shift in
   *  temperature after the heat */
  struct DistortionObservable {
    std::vector<double> share;
    double response = 0.;
  };
  std::array<DistortionObservable, 2> distortion_observables_; /**< mu, y */
  std::vector<OutputTable> distortion_tables_;

  BackgroundModulePtr background_module_;
  ThermodynamicsModulePtr thermodynamics_module_;
  bool evolve_tensor_ur_ =
      false; /**< will we evolve ur tensor perturbations (either because we have ur species, or we have ncdm species with massless approximation) ? */
  bool evolve_tensor_ncdm_ =
      false; /**< will we evolve ncdm tensor perturbations (if we have ncdm species and we use the exact method) ? */
  bool evolve_vector_ur_ =
      false; /**< the vector ur hierarchy: ur, or ncdm in the massless approximation */

  /** @name - useful flags  */

  //@{

  bool has_cmb_ = false; /**< do we need CMB-related sources (temperature, polarization) ? */
  bool has_lss_ = false; /**< do we need LSS-related sources (lensing potential, ...) ? */

  //@}

  std::vector<std::vector<double*>> late_sources_; /**< Pointer into the source interpolation table
                                late_sources[index_md]
                                            [index_ic * perturbations_module_->tp_size_[index_md] + index_tp]
                                Note: these are non-owning pointers into sources_ memory (alias) */

  std::vector<std::vector<std::vector<double>>>
      ddlate_sources_; /**< Splined source interpolation table with second derivatives with respect to time
                              ddlate_sources[index_md]
                                            [index_ic * perturbations_module_->tp_size_[index_md] + index_tp]
                                            [index_tau * perturbations_module_->k_size_ + index_k] */

  //@}
};

/**
 * Structure pointing towards all what the function that perturb_derivs
 * needs to know: fixed input parameters and indices contained in the
 * various structures, workspace, etc.
 */

struct perturb_parameters_and_workspace {
  perturb_parameters_and_workspace(PerturbationsModule* p_m) : perturbations_module(p_m) {}
  PerturbationsModule* const perturbations_module;
  int index_md           = -1;  /**< index of mode (scalar/.../vector/tensor) */
  int index_ic           = -1;  /**< index of initial condition (adiabatic/isocurvature(s)/...) */
  int index_k            = -1;  /**< index of wavenumber */
  double k               = 0.0; /**< current value of wavenumber in 1/Mpc */
  perturb_workspace* ppw = nullptr; /**< workspace defined above */
};

#endif  //PERTURBATIONS_MODULE_H
