#pragma once
#include <memory>
#include <string>
#include <vector>

#include "../species/base_species.h"
#include "background.h"
#include "parser.h"
#include "quadrature.h"

class BackgroundModule;

#ifndef _zeta3_
#define _zeta3_ \
  1.2020569031595942853997381615114499907649862923404988817922 /**< for quadrature test function */
#endif
#ifndef _zeta5_
#define _zeta5_ \
  1.0369277551433699263313654864570341680570809195019128119741 /**< for quadrature test function */
#endif
#ifndef _PSD_DERIVATIVE_EXP_MIN_
#define _PSD_DERIVATIVE_EXP_MIN_ (-30) /**< for ncdm, for accurate computation of dlnf0/dlnq */
#endif
#ifndef _PSD_DERIVATIVE_EXP_MAX_
#define _PSD_DERIVATIVE_EXP_MAX_ 2 /**< for ncdm, for accurate computation of dlnf0/dlnq */
#endif

struct NcdmSettings {
  double h               = 0.;
  double T_cmb           = 0.;
  double tol_ncdm        = 0.;
  double tol_ncdm_bg     = 0.;
  double tol_M_ncdm      = 0.;
  bool normalise_drivers = true;  ///< precision::ncdm_driver_normalisation
};

/**
 * Abstract base for all NCDM flavors. Owns per-species quadrature,
 * distribution function, and thermodynamic parameters. Subclasses
 * implement the perturbation interface.
 */
class NCDMBaseSpecies : public BaseSpecies {
 public:
  /** Every NCDM-family hierarchy (ncdm, dncdm, dr_psd, wdm daughters) runs to its own
   *  LMax, in every mode. */
  int MaxMultipole(const precision* ppr, PerturbMode /*mode*/) const override {
    return LMax(ppr);
  }

  /** This species' hierarchy l_max (#137): its instance key (`<name>.l_max`, or
   *  `<parent>.l_max_dr` for a decay daughter), else the precision default l_max_ncdm. */
  int LMax(const precision* ppr) const {
    return l_max_input_ > 0 ? l_max_input_ : ppr->l_max_ncdm;
  }
  /** For a composite that builds this species as a daughter: -1 restores l_max_ncdm. */
  void SetLMaxInput(int l_max) {
    l_max_input_ = l_max;
  }

  /** Every NCDM species is, by definition, a momentum-resolved hierarchy. */
  bool HasNcdm() const override {
    return true;
  }

  // ── PerturbLayout ─────────────────────────────────────────────────────────
  /**
   * Per-pv layout for all NCDM-family species.
   * Holds l_max, q_size, and per-q index offsets into pv->y.
   * Owned by perturb_vector::species_layouts (one per pv per species).
   */
  struct PerturbLayout : BaseSpecies::PerturbLayout {
    int l_max  = -1;
    int q_size = -1;
    std::vector<int> index_per_q;  // absolute offsets into pv->y, one per momentum bin

    /** Reserves l_max + 1 slots for each of q_size bins, from index_pt on. */
    void Assign(int l_max_in, int q_size_in, int& index_pt);
  };

  std::unique_ptr<BaseSpecies::PerturbLayout> CreatePerturbLayout() const override {
    return std::make_unique<PerturbLayout>();
  }

  // ── Public accessors ──────────────────────────────────────────────────────
  double GetOmega0() const override;
  double GetNeff(double z) const;
  double GetMassInElectronvolt() const {
    return m_in_eV_;
  }
  double GetDeg() const {
    return deg_;
  }
  /** T_ncdm / T_cmb (#385: the kernel boundary pins the daughters' T to this). */
  double GetT() const {
    return T_;
  }
  /** mu / T_ncdm (#385: nonzero on the parent has no single bare-occupation
   *  reading at the kernel boundary — guarded at DNCDMInvSpecies::Create). */
  double GetKsi() const {
    return ksi_;
  }
  /** True iff use_psd_file=1 (#385: a file-based parent PSD has no single bare-
   *  occupation reading at the kernel boundary — guarded at DNCDMInvSpecies::Create). */
  bool UsesPsdFile() const {
    return got_file_;
  }
  /** One-standard-massless-neutrino reference density (#385 test anchor):
   *  GetNeff()/PrintNeffInfo() normalize against this. Stefan-Boltzmann-type
   *  closed form for g=2, T_nu = (4/11)^(1/3) T_cmb, a pure function of T_cmb_
   *  alone — assigned ONCE in the NCDMBaseSpecies constructor (both overloads,
   *  see RhoNuRelFromTcmb in the .cpp), before ReadParametersByInstance /
   *  BuildQuadratureAndMass run, so it is valid even for DeferInit subclasses
   *  that build their own grid and never call InitQuadrature (DrPsdSpecies,
   *  WdmDecayProductSpecies) — those used to read this back as the 0. default,
   *  which made GetNeff() divide by zero. */
  double rho_nu_rel() const {
    return rho_nu_rel_;
  }
  /**
   * NCDM (and DNCDM) are "warm" matter — they participate in delta_m but
   * NOT in the delta_cb cold-matter tally. EnergyType::Other → both base
   * defaults would return false, so both explicit overrides are needed.
   */
  bool ClustersAsMatter() const override {
    return true;
  }
  bool IsColdMatterSpecies() const override {
    return false;
  }

  double GetIni(double a, double tol_ncdm_initial_w) const;

  /** NCDM may need to start integration earlier so it is relativistic at a_ini. */
  double BackgroundAIni(double a_proposed, double tol) const override {
    return GetIni(a_proposed, tol);
  }

  double GetRescalingFactor(const double* lnf_array) const;

  // Called from NCDMSpecies/DNCDMSpecies background methods
  void ComputeMomenta(
      double z, double* n, double* rho, double* p, double* drho_dM, double* pseudo_p) const;

  /** From the momentum quadrature: a relic still relativistic at a is not matter. */
  double BackgroundDensityOverH0Sq(double a, double H0) const override;

  int q_size() const {
    return static_cast<int>(q_.size());
  }
  int q_size_bg() const {
    return static_cast<int>(q_bg_.size());
  }

  // Public accessors for quadrature/distribution data (used by module code)
  const std::vector<double>& q() const {
    return q_;
  }
  const std::vector<double>& w() const {
    return w_;
  }
  const std::vector<double>& dlnf0_dlnq() const {
    return dlnf0_dlnq_;
  }
  double M() const {
    return M_;
  }
  double factor() const {
    return factor_;
  }

  void PrintNeffInfo() const override;
  void PrintMassInfo() const override;

  double NeutrinoOmega0() const override {
    return GetOmega0();
  }
  double NeffContribution(double z) const override {
    return GetNeff(z);
  }
  double MasslessRelativisticRho(const double* pvecback) const override {
    return 3. * P(pvecback);
  }
  double DeviationFromRadiation(const double* pvecback) const override {
    return fabs(P(pvecback) / Rho(pvecback) - 1. / 3.);
  }
  void WarnIfNonlinearUnreliable(double m_ev_threshold) const override;
  std::vector<double> FreeStreamingWavenumbers() const override;

  void SetDeg_from_Omega_ini(double z_ini, double H0, double Omega_ini);

  // ── Background ────────────────────────────────────────────────────────────
  /** Number density, density, pressure and pseudo-pressure, from the background grid. A species
   *  whose distribution evolves registers more after these, and sets w_bg_ before calling
   *  ComputeBackground. */
  void RegisterBackgroundIndices(int& index_bg) override;
  void ComputeBackground(double a, const double* pvecback_B, double* pvecback) override;

  double P(const double* pvecback) const override {
    return pvecback[index_bg_p_];
  }
  double PPrime(double a,
                double H,
                const double* /*pvecback_B*/,
                const double* pvecback) const override {
    return a * H * (pvecback[index_bg_pseudo_p_] - 5. * pvecback[index_bg_p_]);
  }
  int bg_number_index() const {
    return index_bg_number_;
  }

  void SetBackgroundModule(const BackgroundModule* bgm) override {
    bgm_ = bgm;
  }
  void SetPerturbs(const perturbs* ppt) override {
    ppt_ = ppt;
  }

  void RegisterTransferSourceIndices(int& index_tp, const SourceRequestContext& ctx) override;
  /** delta and theta, with the N-body gauge corrections, from this species' StressEnergy. */
  void FillSources(const BaseSpecies::PerturbLayout& layout,
                   const double* y,
                   const double* dy,
                   PerturbSourceContext& ctx) const override;

  /** The full hierarchy: LMax multipoles in each momentum bin. */
  void RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                   perturb_vector* pv,
                                   const precision* ppr,
                                   int& index_pt,
                                   const perturb_workspace* ppw,
                                   int gauge) override;

  // ── Layout-based tensor register (shared by NCDM and DNCDM) ──────────────
  void RegisterTensorPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                         perturb_vector* pv,
                                         const precision* ppr,
                                         int& index_pt,
                                         const perturb_workspace* ppw,
                                         int gauge) override;

  // ── Layout-based tensor Boltzmann hierarchy ───────────────────────────────
  /** Tensor-mode Boltzmann hierarchy for NCDM species. */
  void PerturbTensorDerivs(const BaseSpecies::PerturbLayout& base,
                           double tau,
                           const double* y,
                           double* dy,
                           const perturb_parameters_and_workspace& ppaw) const override;

  /** Psi_0(q) = -1/4 dlnf0/dlnq F_0 in each momentum bin, when the tensor hierarchy is evolved
   *  (tensor_method = exact). */
  void ApplyTensorInitialConditions(const BaseSpecies::PerturbLayout& base,
                                    double* y,
                                    double f0,
                                    const double* pvecback) const override;

  // ── Tensor GW source contribution ────────────────────────────────────────
  /** Contributes this species' anisotropic-stress integral to ppw->gw_source.
   *  Uses the species's per-pv NCDMBaseSpecies::PerturbLayout slot. */
  void ContributeTensorGwSource(const BaseSpecies::PerturbLayout& base,
                                double a,
                                const double* y,
                                perturb_workspace* ppw) const override;

  // ── Vector modes (vector_method = exact) ─────────────────────────────────
  /** The same slots as for tensors, Psi_0^(1) .. Psi_l_max^(1) per momentum bin. */
  void RegisterVectorPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                         perturb_vector* pv,
                                         const precision* ppr,
                                         int& index_pt,
                                         const perturb_workspace* ppw,
                                         int gauge) override;
  /** The massless vector hierarchy (2.35 of 1305.3261, m = 1) at speed q/epsilon. */
  void PerturbVectorDerivs(const BaseSpecies::PerturbLayout& base,
                           double tau,
                           const double* y,
                           double* dy,
                           const perturb_parameters_and_workspace& ppaw) const override;
  /** Psi_l(q) = -1/4 dlnf0/dlnq F_l, l = 0 .. 3, while the species is relativistic; in the
   *  Newtonian gauge Psi_0 then moves by the boost, weighted by epsilon/q as in
   *  PerturbVectorDerivs. */
  void ApplyVectorInitialConditions(const BaseSpecies::PerturbLayout& base,
                                    double* y,
                                    const double* F,
                                    double V_newtonian,
                                    const double* pvecback) const override;
  void ContributeVectorStress(const BaseSpecies::PerturbLayout& base,
                              double a,
                              double ssqrt3,
                              const double* y,
                              perturb_workspace* ppw) const override;

  // ── MarkUsedInSources ────────────────────────────────────────────────────
  /** NCDM multipoles l > 2 do not enter source functions. */
  void MarkUsedInSources(const BaseSpecies::PerturbLayout& base,
                         const perturb_workspace* ppw,
                         int* used_in_sources) const override;

  /** Psi_l, l = 0 .. 3, of one momentum bin for the density contrast delta and velocity
   *  divergence theta of the massless free-streaming species (shear and l = 3 do not depend on
   *  the gauge). `driver` is d ln f0/d ln q, or its counterpart where the state is not
   *  Psi_l; y points to the bin's l = 0. */
  static void SeedMassless(double q,
                           double epsilon,
                           double driver,
                           double delta,
                           double theta,
                           const PerturbIcContext& ctx,
                           double* y);

  void PerturbSynchronousToNewtonian(const BaseSpecies::PerturbLayout& base,
                                     double* y,
                                     const PerturbIcContext& ctx) override;

  // ── CopyPerturbationsAcrossSwitch ─────────────────────────────────────────
  /** Layout-shape-preserving slot-by-slot copy across a vector reallocation.
   *  Default for NCDM-family species with no approximation switches of their
   *  own: the vector is still reallocated (zero-initialized) whenever any OTHER
   *  species' approximation flips (TCA/RSA/...), so every species must migrate
   *  its slots or lose its hierarchy mid-integration (#372). Subclasses whose
   *  layout shape can change across a switch must override (NCDMSpecies'
   *  fluid-approximation collapse). */
  void CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                     const BaseSpecies::PerturbLayout& new_base,
                                     const double* old_y,
                                     double* new_y,
                                     const PerturbSwitchContext& ctx) const override;

 protected:
  /** `<name>.l_max`, or what a composite set; -1 runs the hierarchy to l_max_ncdm (see LMax). */
  int l_max_input_ = -1;

  int index_bg_number_   = -1;
  int index_bg_pseudo_p_ = -1;

  int index_tp_delta_ = -1;  // #309 transfer-source slot (this ncdm flavor)
  int index_tp_theta_ = -1;

  /** d ln f_0 / d ln q for momentum bin iq: the static table, unless the distribution evolves
   *  (DNCDMSpecies and DrPsdSpecies read pvecback). */
  virtual double GetDlnf0Dlnq(int iq, const double* /*pvecback*/) const {
    return dlnf0_dlnq_[iq];
  }

  /** Analytic PSD f0(q) for the non-file case. Base: Fermi-Dirac with chemical
   *  potential ksi_. GreyBodyNCDMSpecies overrides this. */
  virtual double EvaluatePsdAnalytic(double q) const;

  /** Populate grey-body quadrature parameters. Base: leaves p.active == false. */
  virtual void FillQuadratureParams(GBQuadParams& /*p*/) const {}

  // Constructor: reads parameters per-instance via SpeciesInput (dot-syntax).
  NCDMBaseSpecies(std::string name,
                  EnergyType energy_type,
                  FileContent* pfc,
                  const std::string& instance_name,
                  const NcdmSettings& settings);

  /** Tag type selecting the deferred-init constructor: reads parameters but
   *  does NOT build quadrature or mass, so a subclass can set up an overridden
   *  PSD first and then call BuildQuadratureAndMass itself. */
  struct DeferInit {};

  NCDMBaseSpecies(std::string name,
                  EnergyType energy_type,
                  FileContent* pfc,
                  const std::string& instance_name,
                  const NcdmSettings& settings,
                  DeferInit defer);

  /** Build perturbation/background quadrature and the dimensionless mass M_.
   *  Calls InitQuadrature (which dispatches the virtual PSD) then computes M_
   *  from m_in_eV_. Call once, after the object is fully constructed. */
  void BuildQuadratureAndMass(const NcdmSettings& settings);

  void InitQuadrature(const NcdmSettings& settings);

  void SetOmega0(double Omega0, double h);
  void SetDegAndFactor(double deg);

  // Infer M from Omega:
  double MFromOmega(double H0, double Omega0, double tol_M_ncdm) const;

  // Compute dq[i] = w_bg_[i] / f0(q_bg_[i]) for decay_dr species.
  // Must be called after InitQuadrature (i.e., at end of subclass constructor).
  std::vector<double> ComputeDq() const;

  // ── Quadrature — perturbation sampling ───────────────────────────────────
  std::vector<double> q_;
  std::vector<double> w_;
  std::vector<double> dlnf0_dlnq_;
  /** The extra d ln f / d ln q of the last node of a grid that stops at a finite q_max
   *  (qm_trapz), -q_max/dq_last; zero for the grids that run to infinity. Such a grid
   *  integrates f0(q) Theta(q_max - q), whose derivative carries -f0(q_max) delta(q - q_max).
   *  Without that term, the q-sums of the metric sources lose the boundary term
   *  q_max^3 eps f0(q_max) of the integration by parts that makes them -3(rho+p): at
   *  q_max = 15 the species does not conserve energy and momentum to 7e-4, which the
   *  cancellation in the comoving density of Newtonian gauge turns into percent errors
   *  (#496). Already included in dlnf0_dlnq_; species that compute d ln f / d ln q
   *  themselves (DNCDMSpecies) add it to their last node. */
  double dlnf0_dlnq_cut_ = 0.;
  /** precision::ncdm_driver_normalisation: scale the metric drivers of the hierarchy so
   *  that their q-sum is the rho+p of the background grid (NCDMSpecies::PerturbDerivs,
   *  DNCDMSpecies::PerturbDerivs). */
  bool normalise_drivers_ = true;

  // ── Quadrature — background sampling ─────────────────────────────────────
  std::vector<double> q_bg_;
  std::vector<double> w_bg_;

  double factor_ = 0.;

  // ── Species thermodynamic parameters ─────────────────────────────────────
  double m_in_eV_ = 0.;
  double M_       = 0.;  // dimensionless mass: m / (k_B * T_ncdm)
  double deg_     = 1.;
  double T_       = 0.71611;  // T_ncdm / T_cmb
  double ksi_     = 0.;       // mu / T_ncdm

  const BackgroundModule* bgm_ = nullptr;
  double T_cmb_                = 0.;
  double h_                    = 0.;

 private:
  const perturbs* ppt_ = nullptr;

  struct DistributionParams {
    const NCDMBaseSpecies* sp = nullptr;
    // For file-based PSD interpolation:
    int tablesize = 0;
    std::vector<double> q, f0, d2f0;
    int last_index = 0;
  };

  void ReadParametersByInstance(FileContent* pfc,
                                const std::string& instance_name,
                                const NcdmSettings& settings);

  void ComputeMomentaMass(double M,
                          double z,
                          double* n,
                          double* rho,
                          double* p,
                          double* drho_dM,
                          double* pseudo_p) const;

  static void DistributionFunction(DistributionParams* p, double q, double* f0);
  static double TableDecay(const DistributionParams& p);
  static std::vector<double> TableKnots(const DistributionParams& p);

 protected:
  /* The quadrature from the instance's keys; a DeferInit subclass may give its own defaults
     before BuildQuadratureAndMass (GreyBodyNCDMSpecies, BbnNeutrinoEigenstate). */
  int quadrature_strategy_ = 0;
  int input_q_size_        = 5;
  int input_q_size_bg_     = 5;

 private:
  double qmax_   = 15.;
  bool got_file_ = false;
  std::string psd_file_;

  double rho_nu_rel_ = 0.;
  double Omega0_     = 0.;
  double omega0_     = 0.;
};
