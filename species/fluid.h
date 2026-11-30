#pragma once

#include <string_view>

#include "background.h"
#include "base_species.h"
#include "species_build_context.h"

class BackgroundModule;

/**
 * Dark energy fluid species with evolving equation of state w(a).
 *
 * Background:
 *   rho_fld is not integrated: ComputeBackground evaluates rho_fld,0 exp(integral_fld) from
 *   the closed-form integral ComputeWFld returns, so the background closes exactly at a = 1.
 *
 * Perturbations (true fluid):
 *   dy[delta_fld] = -(1+w)(theta_fld + metric_continuity)
 *   dy[theta_fld] = -(1-3*cs2)*H'*theta_fld + cs2*k^2/(1+w)*delta_fld + metric_euler
 */
class FluidSpecies : public BaseSpecies {
 public:
  /** Benchmarked against ndf15 on 2026-10-22 and 2026-10-27: CPL w0wa with and without PPF,
   *  constant w with cs2 = 1, 0.01 and 1e-6, (G)PEDE, the pheno-axion fluid, and the newtonian
   *  gauge. At the default tolerance rkdp45 is as close to ndf15 at 1e-5 as ndf15 at the default
   *  tolerance (TT, EE, TE <= 1e-5 of their peak, P(k) <= 8e-5) and 35-60% faster. See
   *  BaseSpecies::SupportsExplicitPerturbationEvolver(). */
  bool SupportsExplicitPerturbationEvolver() const override {
    return true;
  }
  static constexpr std::string_view kTypeName = "fluid";

  struct PerturbLayout : BaseSpecies::PerturbLayout {
    int idx_delta = -1;
    int idx_theta = -1;
  };

  std::unique_ptr<BaseSpecies::PerturbLayout> CreatePerturbLayout() const override {
    return std::make_unique<PerturbLayout>();
  }

  FluidSpecies(const background& pba,
               double omega0_fld,
               equation_of_state fluid_eos,
               double w0_fld,
               double wa_fld,
               double cs2_fld,
               double Omega_EDE,
               double Delta_pede);

  double GetOmega0() const override {
    return Omega0_fld_;
  }

  /** Derived parameters (Cosmology::GetDerivedParameter): Omega0_fld. */
  std::optional<double> GetParam(const std::string& name) const override {
    if (name == "Omega0_fld") {
      return GetOmega0();
    }
    return std::nullopt;
  }

  equation_of_state fluid_eos() const {
    return fluid_eos_;
  }
  double w0_fld() const {
    return w0_fld_;
  }
  double wa_fld() const {
    return wa_fld_;
  }
  double cs2_fld() const {
    return cs2_fld_;
  }
  double Omega_EDE() const {
    return Omega_EDE_;
  }
  // ── Background ─────────────────────────────────────────────────────────────
  void SetBackgroundModule(const BackgroundModule* bgm) override {
    bgm_ = bgm;
  }
  void RegisterBackgroundIndices(int& index_bg) override;
  void ComputeBackground(double a, const double* pvecback_B, double* pvecback) override;
  double Rho(const double* pvecback) const override;
  double P(const double* pvecback) const override;
  double PPrime(double a,
                double H,
                const double* pvecback_B,
                const double* pvecback) const override;

  void AddBackgroundOutput(OutputTable& row, const double* pvecback) const override;

  /** Returns w_fld from pvecback. Used by perturbations to read the cached value. */
  double W(const double* pvecback) const {
    return pvecback[index_bg_w_fld_];
  }

  /**
   * Fluid equation-of-state evaluation. Owns w_fld(a), dw_fld/da(a), and the
   * analytic integral used by background initial conditions. Implementation
   * moved here from BackgroundModule::background_w_fld because this is pure
   * fluid physics.
   */
  virtual void ComputeWFld(double a,
                           double* w_fld,
                           double* dw_over_da_fld,
                           double* integral_fld) const;

  /** Effective sound speed in the fluid rest frame, cs2(k^2, a). The base fluid
   *  uses the constant input cs2_fld; AxionEDEFluid overrides with the
   *  k- and a-dependent GDM formula. Takes k^2 to avoid a sqrt in PerturbDerivs. */
  virtual double Cs2(double /*k2*/, double /*a*/) const {
    return cs2_fld_;
  }

  /** 1 + w at a, and the adiabatic sound speed c_a^2 = w - w'/(3 aH (1 + w)), from the w and
   *  dw/da the background holds. The true-fluid equations divide by 1 + w; an equation of
   *  state that approaches -1 (AxionEDEFluid before a_c, where -1 + 1e-17 is -1) overrides
   *  both with forms that do not cancel. */
  virtual double OnePlusW(double /*a*/, double w_fld) const {
    return 1. + w_fld;
  }
  virtual double Ca2(double a, double a_prime_over_a, double w_fld, double dw_over_da_fld) const {
    const double w_prime_fld = dw_over_da_fld * a_prime_over_a * a;
    return w_fld - w_prime_fld / 3. / (1. + w_fld) / a_prime_over_a;
  }

  /** True iff w(a) reaches or crosses -1 between the infinite past and today, which
   *  would make the true-fluid delta/theta equations divide by 1+w. The base fluid
   *  answers with the historical endpoint test (w at a=0 and a=1, product of (1+w)
   *  factors <= 0 — this includes exact contact at -1, which for CLP-style w(a) does
   *  reach the divide). AxionEDEFluid overrides: its sigmoid satisfies w > -1 strictly
   *  for every a > 0, so the a=0 asymptote at exactly -1 is not a crossing. */
  virtual bool ReachesPhantomDivide() const;

  // ── Perturbations ──────────────────────────────────────────────────────────

  void RegisterTransferSourceIndices(int& index_tp, const SourceRequestContext& ctx) override;

  // Layout-based signatures: do the real work.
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
  void FillSources(const BaseSpecies::PerturbLayout& base,
                   const double* y,
                   const double* dy,
                   PerturbSourceContext& ctx) const override;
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

  static std::vector<Named> CreateAll(const SpeciesBuildContext& ctx);

  // Factory branch for fluid_equation_of_state = pheno_axion (AxiCLASS EDE fluid).
  static std::vector<Named> CreatePhenoAxion(const SpeciesBuildContext& ctx);

  StressEnergyContribution StressEnergy(const BaseSpecies::PerturbLayout& base,
                                        const perturb_vector* pv,
                                        const double* y,
                                        const double* pvecback,
                                        const perturb_workspace* ppw) const override;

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

 protected:
  const BackgroundModule* bgm_ = nullptr;
  int index_bg_rho_fld_        = -1;
  int index_bg_w_fld_          = -1;
  int index_bg_dw_over_da_fld_ = -1;
  double cs2_fld_              = 1.;

  int index_tp_delta_ = -1;  // #309 transfer-source slot
  int index_tp_theta_ = -1;

 private:
  const background& pba_;
  double Omega0_fld_;

  equation_of_state fluid_eos_ = CLP;
  double w0_fld_               = -1.;
  double wa_fld_               = 0.;
  double Omega_EDE_            = 0.;
  double Delta_pede_           = 1.;
};
