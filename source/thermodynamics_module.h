#ifndef THERMODYNAMICS_MODULE_H
#define THERMODYNAMICS_MODULE_H

#include <array>
#include <vector>

#include "base_module.h"
#include "input_module.h"
#include "recombination_model.h"

/** One zone of the three-zone baryon-clumping model. */
struct BaryonClumpingZone {
  double f_V;   /**< volume fraction */
  double Delta; /**< baryon density over the mean */
};

/**
 * The zones of the three-zone model (H0 Olympics 2107.10291 sec. 2.4.1; Jedamzik &
 * Pogosian arXiv:2004.09487) given b, f_V^2, Delta_1 and Delta_2: the other three
 * numbers follow from sum f_V = 1, sum f_V Delta = 1 and sum f_V Delta^2 = 1 + b.
 */
std::array<BaryonClumpingZone, 3> BaryonClumpingZones(double b,
                                                      double f_V_2,
                                                      double Delta_1,
                                                      double Delta_2);

struct thermodynamics_parameters_and_workspace;
class IDM_DR_IDR_Species;

class ThermodynamicsModule : public BaseModule {
 public:
  ThermodynamicsModule(InputModulePtr input_module, BackgroundModulePtr background_module);
  ~ThermodynamicsModule();
  /** The thermodynamics table (thermodynamics.dat). */
  OutputTable GetOutputTable() const;
  /** The history of the solved BBN network (bbn.dat); refused unless `YHe = network`. */
  OutputTable GetBbnOutputTable() const;
  /** The density-matrix neutrinos ('bbn_neutrinos = density_matrix'): their history, one row
   *  per sample of the stage, and their spectra at its end, one row per momentum. */
  OutputTable GetBbnNeutrinosOutputTable() const;
  OutputTable GetBbnNeutrinoSpectraOutputTable() const;
  /** The thermodynamics vector at redshift z; index it with index_th_*. */
  std::vector<double> GetThermodynamicsAtZ(double z) const;
  /** The named derived parameters this module answers (see DerivedParameterTable). */
  static const DerivedParameterTable<ThermodynamicsModule>& DerivedParameters();
  void thermodynamics_at_z(double z,
                           short inter_mode,
                           int* last_index,
                           const double* pvecback,
                           double* pvecthermo) const;
  double thermodynamics_onthespot_energy_injection(double z) const;
  /** Its two parts, from the annihilation and from the decay of dark matter. */
  double AnnihilationInjection(double z) const;
  double DecayInjection(double z) const;
  /** Energy density in J/m^3 of the cold matter other than the baryons. */
  double DarkMatterEnergyToday() const;

  double tau_ini_ =
      0.0; /**< initial conformal time at which thermodynamical variables have been be integrated */
  double YHe_ = 0.0;
  /** Today's density fraction of the dark matter that annihilates or decays into the
   *  plasma (pth->annihilation, pth->decay): every cold species but the baryons. */
  double Omega0_dm_ = 0.0;

  /** Primordial abundances from the solved BBN network (`YHe = network`).
   *
   *  Ratios by number to hydrogen, as the observational literature quotes them.
   *  He3 includes tritium and Li7 includes Be7, both of which decay to them long
   *  after BBN. Left at zero when YHe comes from the interpolation table or is
   *  fixed by hand, since neither can produce them -- `bbn_network_ran_` says
   *  which. They are the derived parameters D_H, He3_H, Li7_H and Li6_H; Yp_nucleon_ is
   *  helium's nucleon-number fraction 4 n_He4 / n_b, the convention the observed primordial Y_p
   *  is quoted in (YHe_ is the mass fraction), derived parameter Yp_nucleon. */
  double DoverH_        = 0.;
  double Yp_nucleon_    = 0.;
  double He3overH_      = 0.;
  double Li7overH_      = 0.;
  double Li6overH_      = 0.;
  double bbn_eta10_     = 0.;
  bool bbn_network_ran_ = false;
  /** The network's history: z, t, T_g, T_nu/T_g, eta and the nine Y_i. Empty unless
   *  bbn_network_ran_ (docs/superpowers/specs/2026-12-04-bbn-history-output-design.md). */
  OutputTable bbn_history_{"BBN"};
  /**
   *@name - some flags needed for thermodynamics functions
   */
  //@{
  short inter_normal_ =
      0; /**< flag for calling thermodynamics_at_z and find position in interpolation table normally */
  short inter_closeby_ =
      1; /**< flag for calling thermodynamics_at_z and find position in interpolation table starting from previous position in previous call */
  //@}

  int tt_size_ = 0; /**< number of lines (redshift steps) in the tables */
  double z_rec_ =
      0.0;          /**< z at which the visibility reaches its maximum (= recombination redshift) */
  int th_size_ = 0; /**< size of thermodynamics vector */
  double tau_rec_ =
      0.0; /**< conformal time at which the visibility reaches its maximum (= recombination time) */
  double angular_rescaling_ =
      0.0; /**< [ratio ra_rec / (tau0-tau_rec)]: gives CMB rescaling in angular space relative to flat model (=1 for curvature K=0) */
  double tau_free_streaming_ =
      0.0; /**< minimum value of tau at which free-streaming approximation can be switched on */
  double tau_idr_free_streaming_ =
      0.0; /**< trigger for dark radiation free streaming approximation (idm-idr) */
  double tau_cut_ =
      0.0; /**< at at which the visibility goes below a fixed fraction of the maximum visibility, used for an approximation in perturbation module */

  double tau_reionization_ = 0.0;
  double z_reionization_   = 0.0;
  double n_e_              = 0.0; /**< total number density of electrons today (free or not) */

  /** @name - characteristic quantities like redshift, conformal time and sound horizon at recombination */

  //@{

  double ds_rec_ = 0.0; /**< physical sound horizon at recombination */
  double da_rec_ = 0.0; /**< physical angular diameter distance to recombination */
  double rd_rec_ = 0.0; /**< comoving photon damping scale at recombination */
  double rs_rec_ = 0.0; /**< comoving sound horizon at recombination */
  double ra_rec_ = 0.0; /**< conformal angular diameter distance to recombination */

  double rs_star_  = 0.0; /**< comoving sound horizon at z_star */
  double ra_star_  = 0.0; /**< conformal angular diameter distance to z_star */
  double z_star_   = 0.0; /**< redshift at which photon optical depth crosses one */
  double tau_star_ = 0.0; /**< conformal time at which photon optical depth crosses one */
  double ds_star_  = 0.0; /**< physical sound horizon at z_star */
  double da_star_  = 0.0; /**< physical angular diameter distance to z_star */
  double rd_star_  = 0.0; /**< comoving photon damping scale at z_star */

  double z_d_   = 0.0; /**< baryon drag redshift */
  double tau_d_ = 0.0; /**< baryon drag time */
  double rs_d_  = 0.0; /**< comoving sound horizon at baryon drag */
  double ds_d_  = 0.0; /**< physical sound horizon at baryon drag */

  //@}

  /** @name - all indices for the vector of thermodynamical (=th) quantities stored in table */

  //@{

  int index_th_xe_ = -1; /**< ionization fraction \f$ x_e \f$ */
  int index_th_rate_ =
      -1; /**< maximum variation rate of \f$ exp^{-\kappa}\f$, g and \f$ (d g / d \tau) \f$, used for computing integration step in perturbation module */
  int index_th_tau_d_   = -1; /**< Baryon drag optical depth */
  int index_th_dkappa_  = -1; /**< Thomson scattering rate \f$ d \kappa / d \tau\f$ (units 1/Mpc) */
  int index_th_ddkappa_ = -1; /**< scattering rate derivative \f$ d^2 \kappa / d \tau^2 \f$ */
  int index_th_dddkappa_ =
      -1; /**< scattering rate second derivative \f$ d^3 \kappa / d \tau^3 \f$ */
  int index_th_exp_m_kappa_ = -1; /**< \f$ exp^{-\kappa} \f$ */
  int index_th_g_  = -1; /**< visibility function \f$ g = (d \kappa / d \tau) * exp^{-\kappa} \f$ */
  int index_th_dg_ = -1; /**< visibility function derivative \f$ (d g / d \tau) \f$ */
  int index_th_ddg_ = -1; /**< visibility function second derivative \f$ (d^2 g / d \tau^2) \f$ */
  int index_th_dmu_idm_dr_ =
      -1; /**< scattering rate of idr with idm_dr (i.e. idr opacity to idm_dr scattering) (units 1/Mpc) */
  int index_th_ddmu_idm_dr_  = -1; /**< derivative of this scattering rate */
  int index_th_dddmu_idm_dr_ = -1; /**< second derivative of this scattering rate */
  int index_th_dmu_idr_      = -1; /**< idr self-interaction rate */
  int index_th_tau_idm_dr_   = -1; /**< optical depth of idm_dr (due to interactions with idr) */
  int index_th_tau_idr_      = -1; /**< optical depth of idr (due to self-interactions) */
  int index_th_g_idm_dr_     = -1; /**< visibility function of idm_idr */
  int index_th_cidm_dr2_ = -1; /**< interacting dark matter squared sound speed \f$ c_{dm}^2 \f$ */
  int index_th_Tidm_dr_  = -1; /**< temperature of DM interacting with DR \f$ T_{idm_dr} \f$ */
  int index_th_Tb_       = -1; /**< baryon temperature \f$ T_b \f$ */
  int index_th_wb_  = -1; /**< baryon equation of state parameter \f$ w_b = k_B T_b / \mu \f$ */
  int index_th_cb2_ = -1; /**< squared baryon adiabatic sound speed \f$ c_b^2 \f$ */
  int index_th_dcb2_ =
      -1; /**< derivative wrt conformal time of squared baryon sound speed \f$ d [c_b^2] / d \tau \f$ (only computed if some non-minimal tight-coupling schemes is requested) */
  int index_th_ddcb2_ =
      -1; /**< second derivative wrt conformal time of squared baryon sound speed  \f$ d^2 [c_b^2] / d \tau^2 \f$ (only computed if some non0-minimal tight-coupling schemes is requested) */
  int index_th_r_d_ = -1; /**< simple analytic approximation to the photon comoving damping scale */

  //@}

 private:
  /* The interacting dark matter + dark radiation composite, or nullptr. Its dark plasma has
     its own opacity, optical depths, visibility and temperature here (a second photon-baryon
     plasma), so the module names it once, in the constructor, and uses this handle. */
  const IDM_DR_IDR_Species* idm_dr_idr_ = nullptr;

  void thermodynamics_init();
  void thermodynamics_indices(recombination* preco, reionization* preio);
  double thermodynamics_delta_neff_at_bbn();
  void thermodynamics_helium_from_bbn();
  void thermodynamics_helium_from_bbn_network();
  double thermodynamics_energy_injection(double z) const;
  double thermodynamics_reionization_function(double z, const reionization* preio) const;
  void thermodynamics_reionization(recombination* preco, reionization* preio, double* pvecback);
  void thermodynamics_reionization_sample(recombination* preco,
                                          reionization* preio,
                                          double* pvecback);
  double thermodynamics_get_xe_before_reionization(const recombination* preco, double z) const;
  void thermodynamics_recombination(recombination* preco, double* pvecback);
  void thermodynamics_recombination_clumpy(recombination* preco, double* pvecback);
  /** The four-parameter recombination history (modrec_*): rewrites the solved table.
   *  Spec: docs/superpowers/specs/2026-11-28-four-parameter-recombination-design.md */
  void ModifyRecombinationHistory(recombination* preco) const;
  /** density_factor: the baryon density recombining, over the mean (a clumping zone). */
  void thermodynamics_recombination_integrate(recombination* prec,
                                              double* pvecback,
                                              double density_factor);
  double thermodynamics_recfast_hydrogen_saha_xH(const recombination* preco, double z) const;
  double thermodynamics_recfast_helium_first_saha_xe(const recombination* preco, double z) const;
  double thermodynamics_recfast_helium_second_saha_xe(const recombination* preco, double z) const;
  /** alpha and m_e at z, relative to today (Hart & Chluba, arXiv:1705.03925). */
  FundamentalConstants FundamentalConstantsAt(double z) const;
  double RedshiftOfBbn() const;
  double SahaRhs(const recombination* preco, double z, double CB) const;
  void thermodynamics_recfast_store_row(
      recombination* preco, int sample_index, double z, double xe, double Tb, double dTbdz) const;
  void thermodynamics_recombination_derivs(double z,
                                           const double* y,
                                           double* dy,
                                           thermodynamics_parameters_and_workspace* ptpaw);
  void thermodynamics_recfast_derivs(double minus_z,
                                     double* y,
                                     double* dy,
                                     thermodynamics_parameters_and_workspace* ws);
  void thermodynamics_recfast_output(double minus_z,
                                     const double* y,
                                     const double* dy,
                                     int index_x,
                                     const thermodynamics_parameters_and_workspace* ws);
  void thermodynamics_merge_reco_and_reio(recombination* preco, reionization* preio);

  BackgroundModulePtr background_module_;

  /** @name - thermodynamics interpolation tables */

  //@{
  std::vector<double>
      z_table_; /**< vector z_table[index_z] with values of redshift (vector of size tt_size) */
  std::vector<double>
      thermodynamics_table_; /**< table thermodynamics_table[index_z*tt_size_+pba->index_th] with all other quantities (array of size th_size*tt_size) */
  std::vector<double>
      d2thermodynamics_dz2_table_; /**< table d2thermodynamics_dz2_table[index_z*tt_size_+pba->index_th] with values of \f$ d^2 t_i / dz^2 \f$ (array of size th_size*tt_size) */
  //@}
};

enum class RecombinationPhase { analytic, helium, full };

/**
 * temporary  parameters and workspace passed to the thermodynamics_derivs function
 */

struct thermodynamics_parameters_and_workspace {
  /* structures containing fixed input parameters (indices, ...) */
  recombination* preco = nullptr;

  /* which atomic physics supplies dx_H/dz and dx_He/dz */
  const RecombinationModel* recombination_model = nullptr;

  /* workspace */
  double* pvecback                       = nullptr;
  int recfast_output_index_offset        = 0;
  RecombinationPhase recombination_phase = RecombinationPhase::full;
};

#endif  //THERMODYNAMICS_MODULE_H
