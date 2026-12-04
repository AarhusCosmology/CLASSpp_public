#ifndef BACKGROUND_MODULE_H
#define BACKGROUND_MODULE_H

#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "base_module.h"
#include "input_module.h"

class ModifiedGravity;
class FluidSpecies;
class DCDM_DR_Species;
class IDM_DRMD_IDR_DRMD_Species;
struct background_parameters_and_workspace;

class BackgroundModule : public BaseModule {
 public:
  /** Look up a species by key (CDM, Lambda, Fluid, ScalarField, UR, IDM_DR_IDR,
   *  IDM_DRMD_IDR_DRMD, DCDM_DR, NCDM, DNCDM_DR, ...) and return its present-day
   *  Omega0; returns 0 if the species is absent. A key that is no species is
   *  looked up among the children of the composites (IDR inside IDM_DR_IDR). */
  double GetOmega0Species(const std::string& key) const;
  BackgroundModule(InputModulePtr input_module);
  ~BackgroundModule();
  void background_at_tau(
      double tau, short return_format, short inter_mode, int* last_index, double* pvecback) const;
  void background_tau_of_z(double z, double* tau) const;
  /** The background table (background.dat), with the species' notes on their columns. */
  OutputTable GetOutputTable() const;
  /** The background vector at redshift z in the long format; index it with index_bg_*. */
  std::vector<double> GetBackgroundAtZ(double z) const;
  /** The redshift at conformal time tau. */
  double GetZOfTau(double tau) const;
  /** Angular diameter distance of an object at z2 as seen by an observer at z1,
   *  sin_K((chi2 - chi1) sqrt|K|)/sqrt|K|/(1 + z2). Zero if z1 >= z2. */
  double GetAngularDistanceFromTo(double z1, double z2) const;

  /** The named derived parameters this module answers (see DerivedParameterTable). */
  static const DerivedParameterTable<BackgroundModule>& DerivedParameters();
  /** Every species that answers `name` through GetParam, as (instance key, value), in
   *  all_species_ order. A composite answers for its children. */
  std::vector<std::pair<std::string, double>> SpeciesAnswers(const std::string& name) const;
  /** Where rho/rho_crit of one species is largest, and how large: f, and the scale
   *  factor a. The maximum of the interpolated table, so it moves smoothly with the
   *  parameters (see PeakEnergyFraction). std::nullopt if the species has no density
   *  anywhere in the table. */
  struct EnergyFractionPeak {
    double f = 0.;
    double a = 0.;
  };
  std::optional<EnergyFractionPeak> PeakOfEnergyFraction(const BaseSpecies& species) const;
  /** `field` of the species instance `instance` alone: its GetParam, else the peak of its
   *  energy fraction (f_peak, a_peak, z_peak). Severe if there is no such instance, or if
   *  it does not answer. `name` is the whole request, for the message. */
  double GetInstanceParameter(const std::string& name,
                              const std::string& instance,
                              const std::string& field) const;
  void background_w_fld(double a,
                        double* w_fld,
                        double* dw_over_da_fld,
                        double* integral_fld) const;

  /** Sum of GetOmega0() across all NCDM-family species (NCDM, NCDMInteracting,
   *  and the DNCDMSpecies child of every DNCDM_DR_Species composite). */
  double GetOmega0NcdmTot() const;

  /** @name - all indices for the vector of background (=bg) quantities stored in table */

  //@{

  int index_bg_a_       = -1; /**< scale factor */
  int index_bg_H_       = -1; /**< Hubble parameter in \f$Mpc^{-1}\f$ */
  int index_bg_H_prime_ = -1; /**< its derivative w.r.t. conformal time */

  /* end of vector in short format, now quantities in normal format */

  int index_bg_rho_tot_     = -1; /**< Total density */
  int index_bg_p_tot_       = -1; /**< Total pressure */
  int index_bg_p_tot_prime_ = -1; /**< Conf. time derivative of total pressure */

  int index_bg_Omega_r_ =
      -1; /**< relativistic density fraction (\f$ \Omega_{\gamma} + \Omega_{\nu r} \f$) */

  /* end of vector in normal format, now quantities in long format */

  int index_bg_rho_crit_ = -1; /**< critical density */
  int index_bg_Omega_m_ =
      -1; /**< non-relativistic density fraction (\f$ \Omega_b + \Omega_cdm + \Omega_{\nu nr} \f$) */
  int index_bg_Omega_de_ = -1; /**< dark energy density fraction: the species of type DarkEnergy,
                                    and any other species while its pressure is negative */
  int index_bg_w_de_     = -1; /**< equation of state of that dark energy, sum p / sum rho (-1
                                    when there is none) */
  int index_bg_conf_distance_ = -1; /**< conformal distance (from us) in Mpc */
  int index_bg_ang_distance_  = -1; /**< angular diameter distance in Mpc */
  int index_bg_lum_distance_  = -1; /**< luminosity distance in Mpc */
  int index_bg_time_          = -1; /**< proper (cosmological) time in Mpc */
  int index_bg_rs_            = -1; /**< comoving sound horizon in Mpc */

  int index_bg_D_ = -1; /**< scale independent growth factor D(a) for CDM perturbations */
  int index_bg_f_ = -1; /**< corresponding velocity growth factor [dlnD]/[dln a] */

  int bg_size_short_  = 0; /**< size of background vector in the "short format" */
  int bg_size_normal_ = 0; /**< size of background vector in the "normal format" */
  int bg_size_        = 0; /**< size of background vector in the "long format" */

  //@}
  int bt_size_ = 0; /**< number of lines (i.e. time-steps) in the array */
  std::vector<double>
      tau_table_; /**< vector tau_table[index_tau] with values of \f$ \tau \f$ (conformal time) */
  std::vector<double>
      background_table_; /**< table background_table[index_tau*bg_size_+pba->index_bg] with all other quantities (array of size bg_size*bt_size) **/

  double conformal_age_ = 0.0; /**< conformal age in Mpc */
  double Neff_ =
      0.0; /**< so-called "effective neutrino number", computed at earliest time in interpolation table */
  double a_eq_     = 0.0; /**< scale factor at radiation/matter equality */
  double H_eq_     = 0.0; /**< Hubble rate at radiation/matter equality [Mpc^-1] */
  double Omega0_m_ = 0.0; /**< total non-relativistic matter today */
  double Omega0_de_ =
      0.0; /**< total dark energy density today, currently defined as 1 - Omega0_m - Omega0_r - Omega0_k */

  double age_         = 0.0; /**< age in Gyears */
  double Omega0_r_    = 0.0; /**< total ultra-relativistic radiation today */
  double z_eq_        = 0.0; /**< redshift at radiation/matter equality */
  double tau_eq_      = 0.0; /**< conformal time at radiation/matter equality [Mpc] */
  double Omega0_dcdm_ = 0.0; /**< \f$ \Omega_{0 dcdm} \f$: decaying cold dark matter */
  double Omega0_dr_   = 0.0; /**< \f$ \Omega_{0 dr} \f$: decay radiation */

  double Omega0_idr_drmd_ = 0.0;
  double Omega0_idm_drmd_ = 0.0;
  double Omega0_idm_      = 0.0;

  /** True while background_functions is filling a STORED row of background_table_
   *  (return_format == long_info), false during the trial evaluations the evolver
   *  makes for derivatives, initial conditions and rejected steps.
   *
   *  A species self-check must consult this before reporting anything. Trial states
   *  are allowed to be unphysical -- the evolver's whole job is to propose a step,
   *  measure it and throw it away -- so a check that fires on them reports failures
   *  that never reached the solution. That is not hypothetical: the first version of
   *  DNCDMSpecies's floor guard did exactly that, and its false positives said the
   *  lasing regime was broken when the accepted solution never came within 75
   *  decades of the floor.
   *
   *  Safe as plain state because the background is solved on ONE thread; the
   *  perturbation modules read the finished table through background_at_tau and
   *  never re-enter background_functions. */
  bool StoringBackgroundTable() const {
    return storing_background_table_;
  }

 private:
  /* Species this module has a dedicated step for, named once in the constructor (each is
     nullptr when absent): the fluid's w(a), the decaying dark matter's Omega0 today and its
     verbose budget, and the initial DRMD state. */
  const FluidSpecies* fluid_       = nullptr;
  const DCDM_DR_Species* dcdm_dr_  = nullptr;
  IDM_DRMD_IDR_DRMD_Species* drmd_ = nullptr;

  /** Parameters that follow from the solved background table alone, so any
   *  species can answer them without writing code: "f_peak" is the maximum of
   *  rho/rho_crit(a) over the table, "a_peak"/"z_peak" say where that maximum
   *  sits.  For an early-dark-energy species this is f_EDE and its peak
   *  location, the headline derived parameter of published EDE analyses
   *  (Poulin et al. 1811.04083) -- and it reads the same way for the pheno-axion
   *  fluid and for an exact Klein-Gordon axion field, which is what makes the
   *  two comparable.  std::nullopt for any other param name. */
  std::optional<double> PeakEnergyFraction(const BaseSpecies& species,
                                           const std::string& param) const;

  void background_functions(double* pvecback_B, short return_format, double* pvecback);
  bool storing_background_table_ = false;

  /** The species that modifies gravity, if any: it closes the Friedmann equations in
   *  background_functions. Resolved once in background_indices. */
  const ModifiedGravity* gravity_ = nullptr;

  void background_init();
  void background_indices();
  void background_solve_evolver();
  void background_initial_conditions(double* pvecback, double* pvecback_integration);
  void background_find_equality();
  void background_derivs(double tau,
                         double* y,
                         double* dy,
                         background_parameters_and_workspace* pbpaw);
  void background_derivs_loga(double loga,
                              double* y,
                              double* dy,
                              background_parameters_and_workspace* pbpaw);
  /** d(dy_i)/d(y_i) of the loga RHS, for the exponential evolver. Same shape and
   *  units as background_derivs_loga, including the 1/(a H) conversion. */
  void background_derivs_diagonal_loga(double loga,
                                       double* y,
                                       double* diag,
                                       background_parameters_and_workspace* pbpaw);
  void background_add_line_to_bg_table(double loga, double* y, double* dy, int index_loga);
  void background_output_budget();
  void background_print_variables(double loga,
                                  double* y,
                                  double* dy,
                                  background_parameters_and_workspace* pbpaw);

  /** @name - all indices for the vector of background quantities to be integrated (=bi)
   *
   * Most background quantities can be immediately inferred from the
   * scale factor. Only few of them require an integration with
   * respect to conformal time (in the minimal case, only one quantity needs to
   * be integrated with time: the scale factor, using the Friedmann
   * equation). These indices refer to the vector of
   * quantities to be integrated with time.
   * {B} quantities are needed by background_functions() while {C} quantities are not.
   */

  //@{

  int index_bi_a_ = -1; /**< {B} scale factor */

  int index_bi_time_ = -1; /**< {C} proper (cosmological) time in Mpc */
  int index_bi_rs_   = -1; /**< {C} sound horizon */
  int index_bi_tau_  = -1; /**< {C} conformal time in Mpc */
  int index_bi_D_    = -1; /**< {C} scale independent growth factor D(a) for CDM perturbations. */
  int index_bi_D_prime_ =
      -1; /**< {C} D satisfies \f$ [D''(\tau)=-aHD'(\tau)+3/2 a^2 \rho_M D(\tau) \f$ */

  int bi_B_size_ = 0; /**< Number of {B} parameters */
  int bi_size_   = 0; /**< Number of {B}+{C} parameters */

  //@}

  /** @name - background interpolation tables */

  //@{

  std::vector<double>
      z_table_; /**< vector z_table[index_tau] with values of \f$ z \f$ (redshift) */

  //@}

  /** @name - table of their second derivatives, used for spline interpolation */

  //@{

  std::vector<double>
      d2tau_dz2_table_; /**< vector d2tau_dz2_table[index_tau] with values of \f$ d^2 \tau / dz^2 \f$ (conformal time) */
  std::vector<double>
      d2background_dtau2_table_; /**< table d2background_dtau2_table[index_tau*bg_size_+pba->index_bg] with values of \f$ d^2 b_i / d\tau^2 \f$ (conformal time) */

  //@}
};

/**
 * temporary parameters and workspace passed to the background_derivs_loga / background_derivs evolver functions
 */

struct background_parameters_and_workspace {
  double* pvecback = nullptr;
};

#endif  //BACKGROUND_MODULE_H
