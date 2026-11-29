#pragma once

#include <string_view>

#include "base_species.h"
#include "composite_species.h"
#include "species_build_context.h"

struct background;
class BackgroundModule;

/**
 * Dark matter (idm) and dark energy (ide) that exchange energy along the dark-matter velocity,
 * Q = xi H rho_ide, with H the conformal Hubble rate: the iDM-DE model of the H0 World Cup
 * (arXiv:2607.13283, sec. "Dark Matter-Dark Energy Interactions"), which implements sec. II of
 * Di Valentino, Melchiorri, Mena and Vagnozzi (arXiv:1910.09853). xi < 0 moves energy from the
 * dark matter to the dark energy.
 *
 *   rho_idm' + 3 H rho_idm = xi H rho_ide,   rho_ide' + 3 H (1 + w) rho_ide = -xi H rho_ide.
 *
 * See docs/superpowers/specs/2026-11-28-interacting-dark-matter-dark-energy-design.md.
 */

/** The background in closed form (1910.09853 eqs. 3-4), with n = -3w - xi:
 *    rho_ide(a) = rho_ide,0 a^(n - 3),   rho_idm(a) = [rho_idm,0 + xi rho_ide,0 (a^n - 1)/n] / a^3.
 *  Densities in CLASS units (3c^2/8piG), Omega_idm and Omega_ide today. */
struct IdmIdeBackground {
  double Omega_idm = 0.;
  double Omega_ide = 0.;
  double xi        = 0.;
  double w         = -0.999;
  double H0        = 0.;

  /** rho_ide a^3 grows as a^n. */
  double N() const {
    return -3. * w - xi;
  }
  double RhoIde(double a) const;
  double RhoIdm(double a) const;
  /** The dark matter the early universe sees, Omega_idm + xi Omega_ide / (3w + xi): the limit of
   *  rho_idm a^3 / rho_crit,0 as a -> 0. The World Cup samples it in place of Omega_cdm. */
  double OmegaIdmEff() const {
    return Omega_idm - xi * Omega_ide / N();
  }
  /** Splits the sector's density today, S = Omega_idm + Omega_ide (what closes the budget), at
   *  given Omega_idm,eff: Omega_ide = (S - Omega_idm,eff) n / (-3w). */
  static IdmIdeBackground FromClosure(
      double S, double Omega_idm_eff, double xi, double w, double H0);
};

/** The radiation-era attractor of the coupled dark-energy perturbations, at leading order in
 *  k tau (synchronous gauge, c_s^2 = 1, h = C (k tau)^2):
 *    delta_ide = A C (k tau)^2,   theta_ide = B C k (k tau)^3,
 *    A = -(1 + w + xi/3)(1 + w - 2 xi)/D,   B = -(1 + w + xi/3)/D,   D = 14 + 2w - 12w^2 - 7xi + 3w xi.
 *  It is the initial condition 1910.09853 prints (from Gavela et al. 1005.0295), and CLASS's fluid
 *  initial condition at xi = 0. */
void IdeAttractorCoefficients(double w, double xi, double& A, double& B);

/** The dark matter: dust whose background takes the exchange. Its perturbations are those of CDM
 *  (delta, and theta in Newtonian gauge); IDM_IDE_Species adds the transfer. Synchronous gauge is
 *  comoving with it: the transfer is along its velocity, so theta_idm' = -H theta_idm there too. */
class InteractingDarkMatterSpecies : public BaseSpecies {
 public:
  struct PerturbLayout : BaseSpecies::PerturbLayout {
    int idx_delta = -1;
    int idx_theta = -1;  // Newtonian gauge only
  };

  InteractingDarkMatterSpecies(const IdmIdeBackground& bg)
      : BaseSpecies("IDM", EnergyType::Matter), bg_(bg) {}

  std::unique_ptr<BaseSpecies::PerturbLayout> CreatePerturbLayout() const override {
    return std::make_unique<PerturbLayout>();
  }
  /** As CDM. */
  bool SupportsExplicitPerturbationEvolver() const override {
    return true;
  }
  double GetOmega0() const override {
    return bg_.Omega_idm;
  }
  std::optional<double> GetParam(const std::string& name) const override {
    if (name == "Omega0_idm") {
      return GetOmega0();
    }
    return std::nullopt;
  }

  void SetBackgroundModule(const BackgroundModule* bgm) override {
    bgm_ = bgm;
  }
  void RegisterBackgroundIndices(int& index_bg) override;
  void ComputeBackground(double a, const double* pvecback_B, double* pvecback) override;
  double Rho(const double* pvecback) const override {
    return pvecback[index_bg_rho_];
  }
  double P(const double* /*pvecback*/) const override {
    return 0.;
  }
  /** rho_idm'/rho_idm = aH (-3 + xi rho_ide/rho_idm). */
  double RhoPrimeOverRho(const double* pvecback, double a_prime_over_a) const override;
  void AddBackgroundOutput(OutputTable& row, const double* pvecback) const override;

  void RegisterTransferSourceIndices(int& index_tp, const SourceRequestContext& ctx) override;
  void RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                   perturb_vector* pv,
                                   const precision* ppr,
                                   int& index_pt,
                                   const perturb_workspace* ppw,
                                   int gauge) override;
  void PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                     double tau,
                     const double* y,
                     double* dy,
                     const perturb_parameters_and_workspace& ppaw) const override;
  StressEnergyContribution StressEnergy(const BaseSpecies::PerturbLayout& base,
                                        const perturb_vector* pv,
                                        const double* y,
                                        const double* pvecback,
                                        const perturb_workspace* ppw) const override;
  void ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                              double* y,
                              const PerturbIcContext& ctx) override;
  void PerturbSynchronousToNewtonian(const BaseSpecies::PerturbLayout& base,
                                     double* y,
                                     const PerturbIcContext& ctx) override;
  void CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                     const BaseSpecies::PerturbLayout& new_base,
                                     const double* old_y,
                                     double* new_y,
                                     const PerturbSwitchContext& ctx) const override;
  void FillSources(const BaseSpecies::PerturbLayout& base,
                   const double* y,
                   const double* dy,
                   PerturbSourceContext& ctx) const override;
  void AddTransferOutput(OutputTable& row,
                         const double* tk,
                         const PerturbationsModule& mod,
                         file_format fmt,
                         TransferColumnSection section = TransferColumnSection::all) const override;
  void AddPerturbationOutput(OutputTable& row,
                             const BaseSpecies::PerturbLayout& base,
                             double tau,
                             const double* y,
                             const PerturbationsModule& mod,
                             const perturb_workspace* ppw) const override;

 private:
  IdmIdeBackground bg_;
  const BackgroundModule* bgm_ = nullptr;
  int index_tp_delta_          = -1;
  int index_tp_theta_          = -1;  // Newtonian gauge only
};

/** The dark energy: a fluid of constant w and rest-frame sound speed c_s^2 = 1 whose background
 *  takes the exchange, rho'/rho = R = -(3(1+w) + xi) aH. Its own equations are those of a fluid with
 *  that background (R enters its non-adiabatic pressure); IDM_IDE_Species adds the transfer. */
class InteractingDarkEnergySpecies : public BaseSpecies {
 public:
  struct PerturbLayout : BaseSpecies::PerturbLayout {
    int idx_delta = -1;
    int idx_theta = -1;
  };

  InteractingDarkEnergySpecies(const IdmIdeBackground& bg)
      : BaseSpecies("IDE", EnergyType::DarkEnergy), bg_(bg) {}

  std::unique_ptr<BaseSpecies::PerturbLayout> CreatePerturbLayout() const override {
    return std::make_unique<PerturbLayout>();
  }
  /** theta_ide is damped at the rate 2 |xi| aH/(1 + w), ~1000 aH at xi = -0.5 and w = -0.999: stiff
   *  for an explicit method unless xi = 0, where this is the fluid with constant w. */
  bool SupportsExplicitPerturbationEvolver() const override {
    return bg_.xi == 0.;
  }
  /** The damping is the diagonal of the theta equation, which etd integrates exactly. */
  bool PrefersExponentialPerturbationEvolver() const override {
    return bg_.xi != 0.;
  }
  void PerturbDerivsDiagonal(const BaseSpecies::PerturbLayout& base,
                             double tau,
                             const double* y,
                             double* diag,
                             const perturb_parameters_and_workspace& ppaw) const override;
  double GetOmega0() const override {
    return bg_.Omega_ide;
  }
  std::optional<double> GetParam(const std::string& name) const override {
    if (name == "Omega0_ide") {
      return GetOmega0();
    }
    return std::nullopt;
  }

  void SetBackgroundModule(const BackgroundModule* bgm) override {
    bgm_ = bgm;
  }
  void RegisterBackgroundIndices(int& index_bg) override;
  void ComputeBackground(double a, const double* pvecback_B, double* pvecback) override;
  double Rho(const double* pvecback) const override {
    return pvecback[index_bg_rho_];
  }
  double P(const double* pvecback) const override {
    return bg_.w * pvecback[index_bg_rho_];
  }
  /** p' = w rho' = w R rho. */
  double PPrime(double a,
                double H,
                const double* pvecback_B,
                const double* pvecback) const override;
  double RhoPrimeOverRho(const double* /*pvecback*/, double a_prime_over_a) const override {
    return -(3. * (1. + bg_.w) + bg_.xi) * a_prime_over_a;
  }
  void AddBackgroundOutput(OutputTable& row, const double* pvecback) const override;

  void RegisterTransferSourceIndices(int& index_tp, const SourceRequestContext& ctx) override;
  void RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                   perturb_vector* pv,
                                   const precision* ppr,
                                   int& index_pt,
                                   const perturb_workspace* ppw,
                                   int gauge) override;
  void PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                     double tau,
                     const double* y,
                     double* dy,
                     const perturb_parameters_and_workspace& ppaw) const override;
  StressEnergyContribution StressEnergy(const BaseSpecies::PerturbLayout& base,
                                        const perturb_vector* pv,
                                        const double* y,
                                        const double* pvecback,
                                        const perturb_workspace* ppw) const override;
  /** The attractor of IdeAttractorCoefficients. */
  void ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                              double* y,
                              const PerturbIcContext& ctx) override;
  void PerturbSynchronousToNewtonian(const BaseSpecies::PerturbLayout& base,
                                     double* y,
                                     const PerturbIcContext& ctx) override;
  void CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                     const BaseSpecies::PerturbLayout& new_base,
                                     const double* old_y,
                                     double* new_y,
                                     const PerturbSwitchContext& ctx) const override;
  void FillSources(const BaseSpecies::PerturbLayout& base,
                   const double* y,
                   const double* dy,
                   PerturbSourceContext& ctx) const override;
  void AddTransferOutput(OutputTable& row,
                         const double* tk,
                         const PerturbationsModule& mod,
                         file_format fmt,
                         TransferColumnSection section = TransferColumnSection::all) const override;
  void AddPerturbationOutput(OutputTable& row,
                             const BaseSpecies::PerturbLayout& base,
                             double tau,
                             const double* y,
                             const PerturbationsModule& mod,
                             const perturb_workspace* ppw) const override;

 private:
  IdmIdeBackground bg_;
  const BackgroundModule* bgm_ = nullptr;
  int index_tp_delta_          = -1;
  int index_tp_theta_          = -1;
};

/**
 * The sector: one all_species_ entry that owns the two children and adds what the transfer does
 * to their perturbations (AddCouplingDerivs). With dH = (theta_T + metric_continuity)/3 the
 * perturbation of the expansion rate in Q (theta_T over everything, Gavela et al. 1005.0295):
 *
 *   delta_idm' += xi (rho_ide/rho_idm) [H (delta_ide - delta_idm) + dH]
 *   delta_ide' += -xi dH
 *   theta_ide' += -xi H theta_idm / (1 + w)          (theta_idm = 0 in synchronous gauge)
 *
 * which with the children's own equations are 1910.09853 eqs. 6-9 in synchronous gauge, and their
 * Newtonian-gauge form. The sector's dark energy closes the budget
 * (ClosureSpecies::InteractingDarkEnergy); input Omega_idm_eff or omega_idm_eff, xi_ide, w_ide.
 */
class IDM_IDE_Species : public CompositeSpecies {
 public:
  static constexpr std::string_view kTypeName = "idm_ide";
  /** The World Cup's (and 1908.04281's) w: w = -1 has a gravitational instability. */
  static constexpr double kDefaultW = -0.999;

  enum ChildIndex { kIdm = 0, kIde = 1 };  // children_ order, set in the ctor

  explicit IDM_IDE_Species(const IdmIdeBackground& bg);

  /** The initial conditions are coded for the adiabatic mode. */
  bool SupportsIsocurvatureInitialConditions() const override {
    return false;
  }

  void AddBackgroundOutput(OutputTable& row, const double* pvecback) const override;

  static std::vector<Named> CreateAll(const SpeciesBuildContext& ctx);

 protected:
  void AddCouplingDerivs(double tau,
                         const double* y,
                         double* dy,
                         const perturb_parameters_and_workspace& ppaw) const override;

 private:
  IdmIdeBackground bg_;
  InteractingDarkMatterSpecies* idm_ = nullptr;  // non-owning, into children_
  InteractingDarkEnergySpecies* ide_ = nullptr;  // non-owning, into children_
};
