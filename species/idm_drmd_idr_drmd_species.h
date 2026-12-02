#pragma once
#include <string_view>

#include "background.h"
#include "composite_species.h"
#include "idm_drmd.h"
#include "idr_drmd.h"
#include "species_build_context.h"

class IDM_DRMD_IDR_DRMD_Species : public CompositeSpecies {
 public:
  static constexpr std::string_view kTypeName = "idm_drmd_idr_drmd";

  // Uses the generic CompositeSpecies::PerturbLayout (one owning sub-layout per
  // child in children_ order): the base-class child loops — including the
  // TallyStressEnergy/DelegateTally hot path — index child_layouts, so every
  // composite layout must carry it (#358). Typed views below.
  enum ChildIndex { kIdmDrmd = 0, kIdrDrmd = 1 };  // children_ order, set in the ctor
  static const IDM_DRMDSpecies::PerturbLayout& idm_drmd_layout(
      const BaseSpecies::PerturbLayout& my) {
    return static_cast<const IDM_DRMDSpecies::PerturbLayout&>(
        *static_cast<const CompositeSpecies::PerturbLayout&>(my).child_layouts[kIdmDrmd]);
  }
  static const IDR_DRMDSpecies::PerturbLayout& idr_drmd_layout(
      const BaseSpecies::PerturbLayout& my) {
    return static_cast<const IDR_DRMDSpecies::PerturbLayout&>(
        *static_cast<const CompositeSpecies::PerturbLayout&>(my).child_layouts[kIdrDrmd]);
  }

  IDM_DRMD_IDR_DRMD_Species(const background& pba,
                            double omega0_idm_drmd,
                            double omega0_idr_drmd,
                            double f_idm_drmd,
                            double G_over_aH_drmd,
                            double delta_Neff_drmd,
                            double z_stop,
                            double tca_trigger_G_over_aH);

  double f_idm_drmd() const {
    return f_idm_drmd_;
  }
  double G_over_aH_drmd() const {
    return G_over_aH_drmd_;
  }
  double delta_Neff_drmd() const {
    return delta_Neff_drmd_;
  }
  double z_stop() const {
    return z_stop_;
  }

  IDM_DRMDSpecies& idm_drmd() {
    return *idm_drmd_;
  }
  IDR_DRMDSpecies& idr_drmd() {
    return *idr_drmd_;
  }
  const IDM_DRMDSpecies& idm_drmd() const {
    return *idm_drmd_;
  }
  const IDR_DRMDSpecies& idr_drmd() const {
    return *idr_drmd_;
  }

  /** Per-sub-species presence, captured at construction (== pba->has_* at build
   *  time). The composite is created on has_idm_drmd || has_idr_drmd, so callers
   *  needing the individual flags must use these rather than count(...). */
  bool has_idm_drmd() const {
    return has_idm_drmd_;
  }
  bool has_idr_drmd() const {
    return has_idr_drmd_;
  }

  double f_idr_drmd() const {
    return f_idr_drmd_;
  }

  /** Derived parameters (Cosmology::GetDerivedParameter): f_idr_drmd and z_dec_drmd, then
   *  whatever the parts answer. */
  std::optional<double> GetParam(const std::string& name) const override {
    if (name == "f_idr_drmd") {
      return f_idr_drmd_;
    }
    if (name == "z_dec_drmd") {
      return z_dec_drmd_;
    }
    return CompositeSpecies::GetParam(name);
  }
  double Gamma0_drmd_ic() const {
    return Gamma0_drmd_ic_;
  }
  double z_dec_drmd() const {
    return z_dec_drmd_;
  }

  void RegisterBackgroundIndices(int& index_bg) override;
  void ComputeIdmDrmd(
      double a, double rho_idm_over_rho_idr, double* Rint, double* csp2, double* Gint) const;
  void InitializeDrmdBackground(double rho_tot, double H, double a, const double* pvecback);
  void FinalizeBackground(double a, double H, const double* pvecback_B, double* pvecback) override;
  void ProcessBackgroundTable(const double* background_table,
                              int n_rows,
                              int row_stride,
                              const double* z_table) override;

  void AddBackgroundOutput(OutputTable& row, const double* pvecback) const override;

  void RegisterTransferSourceIndices(int& index_tp, const SourceRequestContext& ctx) override;

  // ── Perturbations ──────────────────────────────────────────────────────────
  // Registration, derivs (children + AddCouplingDerivs), stress-energy and
  // sync->Newtonian use the generic CompositeSpecies child loops. Only
  // composite-specific logic is overridden.

  /** The DRMD coupling is coded in synchronous gauge, and for adiabatic modes only. */
  bool SupportsNewtonianGauge() const override {
    return false;
  }
  bool SupportsIsocurvatureInitialConditions() const override {
    return false;
  }

  /** The tight coupling of idm_drmd to idr_drmd holds while the interaction rate Gint exceeds
   *  tca_trigger_G_over_aH times aH (kTightlyCoupled). The exact equations then run in one regime
   *  per decade of Gint/(aH), from kDecoupled down to kRestartFloorGOverAH, and in a last one
   *  below it: each switch restarts the evolver with a fresh Jacobian while Gint dies as
   *  exp(-(1 + z_stop)/(1 + z)) (see ApproximationRegimeAt). The regimes depend on the
   *  background alone, not on k. */
  enum Regime { kTightlyCoupled = 0, kDecoupled = 1 };  // kDecoupled: the first decoupled regime
  static constexpr double kRestartFloorGOverAH = 1e-2;
  int ApproximationCount() const override {
    return 1;
  }
  int ApproximationRegimeAt(int which, double k, const double* pvecback) const override;
  /** Where the tight coupling ends, the dark matter velocity is matched to the dark
   *  radiation; every other switch carries the variables across unchanged. */
  void CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                     const BaseSpecies::PerturbLayout& new_base,
                                     const double* old_y,
                                     double* new_y,
                                     const PerturbSwitchContext& ctx) const override;
  void ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                              double* y,
                              const PerturbIcContext& ctx) override;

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

  static std::vector<Named> CreateAll(const SpeciesBuildContext& ctx);

 protected:
  void AddCouplingDerivs(double tau,
                         const double* y,
                         double* dy,
                         const perturb_parameters_and_workspace& ppaw) const override;

  void SetBackgroundModule(const BackgroundModule* bgm) override {
    bgm_ = bgm;
    CompositeSpecies::SetBackgroundModule(bgm);
  }

 private:
  IDM_DRMDSpecies* idm_drmd_ = nullptr;
  IDR_DRMDSpecies* idr_drmd_ = nullptr;
  const background& pba_;
  const BackgroundModule* bgm_  = nullptr;
  bool has_idm_drmd_            = false;
  bool has_idr_drmd_            = false;
  double f_idm_drmd_            = 0.;
  double G_over_aH_drmd_        = 0.;
  double delta_Neff_drmd_       = 0.;
  double z_stop_                = 0.;
  double tca_trigger_G_over_aH_ = 0.;
  int restart_decades_          = 0;  // decades of Gint/(aH) from the trigger to the floor

  int index_tp_delta_idm_drmd_ = -1;  // #309 transfer-source slots (composite-owned)
  int index_tp_theta_idm_drmd_ = -1;
  int index_tp_delta_idr_drmd_ = -1;
  int index_tp_theta_idr_drmd_ = -1;

  int index_bg_G_over_aH_drmd_ = -1;    // bg-table slot (this species owns it)
  double Gamma0_drmd_ic_       = 0.;    // interaction rate today, computed at IC time
  double f_idr_drmd_           = 0.;    // idr/rho_tot fraction at IC (verbose diagnostic)
  double z_dec_drmd_           = -1.0;  // decoupling redshift (G_over_aH closest to 1); -1 = none
  double G_over_aH_tmp_        = 1e20;  // running |G_over_aH - 1| scan tracker
};
