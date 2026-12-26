#pragma once
#include <memory>
#include <string>

#include "../species/base_species.h"
#include "background.h"
#include "perturbations.h"

class BackgroundModule;

/**
 * Dark Radiation: a single, self-contained free-streaming decay-radiation channel.
 *
 * One instance == one decay channel. A composite that emits N decay-radiation
 * products simply owns N instances (DR is not shared between channels). The decay
 * *source* is injected by the parent composite (in BackgroundDerivs / AddCouplingDerivs);
 * this species only carries dilution + the free-streaming Boltzmann hierarchy.
 */
class DarkRadiationSpecies : public BaseSpecies {
 public:
  // ── PerturbLayout ──────────────────────────────────────────────────────────
  struct PerturbLayout : BaseSpecies::PerturbLayout {
    int idx_F0 = -1;  ///< base offset for the DR multipole hierarchy in pv->y
    int l_max  = -1;  ///< max multipole (LMax)
    double closure_L =
        0.;  ///< Limber order of the l_max truncation, = limber_closure::Order(l_max)
  };

  std::unique_ptr<BaseSpecies::PerturbLayout> CreatePerturbLayout() const override {
    return std::make_unique<PerturbLayout>();
  }

  DarkRadiationSpecies(const std::string& name, const background* pba, const BackgroundModule* bgm)
      : BaseSpecies(name, EnergyType::Radiation), pba_(pba), bgm_(bgm) {}

  /** Decay product: no direct Omega0 input, starts at zero. */
  double GetOmega0() const override {
    return 0.0;
  }

  bool IsFreestreaming() const override {
    return true;
  }

  /** Scalars only: DR carries no vector or tensor hierarchy. */
  int MaxMultipole(const precision* ppr, PerturbMode mode) const override {
    return mode == PerturbMode::scalar ? LMax(ppr) : 0;
  }

  /** The hierarchy's l_max (#137): what the composite set from `<parent>.l_max_dr`, else
   *  the precision default l_max_dr. */
  int LMax(const precision* ppr) const {
    return l_max_input_ > 0 ? l_max_input_ : ppr->l_max_dr;
  }
  void SetLMaxInput(int l_max) {
    l_max_input_ = l_max;
  }

  // ── Background ──────────────────────────────────────────────────────────────
  void SetBackgroundModule(const BackgroundModule* bgm) override {
    bgm_ = bgm;
  }
  void RegisterBackgroundIndices(int& index_bg) override;
  void RegisterIntegrationIndices(int& index_bi) override;
  void ComputeBackground(double a, const double* pvecback_B, double* pvecback) override;
  void BackgroundDerivs(double tau, const double* y, double* dy, const double* pvecback) override;

  double P(const double* pvecback) const override {
    return pvecback[index_bg_rho_] / 3.;
  }
  double PPrime(double a,
                double H,
                const double* /*pvecback_B*/,
                const double* pvecback) const override {
    return RhoPrimeOverRho(pvecback, a * H) * pvecback[index_bg_rho_] / 3.;
  }
  double RhoPrimeOverRho(const double* pvecback, double a_prime_over_a) const override {
    const double rho = pvecback[index_bg_rho_];
    return -4. * a_prime_over_a + ((rho > 0.) ? pvecback[index_bg_injection_] / rho : 0.);
  }
  /** The energy the decays give this species per conformal time, rho' + 4 aH rho. The owning
   *  composite sets it at the end of its ComputeBackground; it is 0 otherwise. */
  void SetInjection(double* pvecback, double injection) const {
    pvecback[index_bg_injection_] = injection;
  }

  // ── Perturbations ────────────────────────────────────────────────────────────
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

  /** Re-seed the DR multipole hierarchy from the gauge-shifted IC. */
  void PerturbSynchronousToNewtonian(const BaseSpecies::PerturbLayout& base,
                                     double* y,
                                     const PerturbIcContext& ctx) override;

  void CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                     const BaseSpecies::PerturbLayout& new_base,
                                     const double* old_y,
                                     double* new_y,
                                     const PerturbSwitchContext& ctx) const override;

  int bi_rho_index() const {
    return index_bi_rho_;
  }
  double DarkRadiationRhoToday(const double* pvecback_integration) const override {
    return pvecback_integration[index_bi_rho_];
  }

  void RegisterTransferSourceIndices(int& index_tp, const SourceRequestContext& ctx) override;

  /** Own transfer columns, named `d_<name>` / `t_<name>`. Owning composites do
   *  NOT reimplement these: CompositeSpecies chains both hooks, so a channel is
   *  named wherever it is allocated. The proxy DNCDM daughters are constructed as
   *  `dr_<instance>_l` / `_phi`, which makes these column names identical to the
   *  ones DrPsdSpecies emits under `dr_representation = psd`. */
  void FillSources(const BaseSpecies::PerturbLayout& base,
                   const double* y,
                   const double* dy,
                   PerturbSourceContext& ctx) const override;
  void AddTransferOutput(OutputTable& row,
                         const double* tk,
                         const PerturbationsModule& mod,
                         file_format fmt,
                         TransferColumnSection section = TransferColumnSection::all) const override;

 private:
  /** F_l = r_dr times the massless free-streaming species' multipoles, l = 0 .. 3, for its
   *  density contrast delta and velocity divergence theta. */
  void SeedMassless(const PerturbLayout& layout,
                    double* y,
                    const PerturbIcContext& ctx,
                    double delta,
                    double theta) const;

  const background* pba_;
  const BackgroundModule* bgm_;

  int l_max_input_        = -1;  ///< see LMax
  int index_bg_injection_ = -1;
  int index_bi_rho_       = -1;
  int index_tp_delta_     = -1;  // #309 transfer-source slot
  int index_tp_theta_     = -1;
};
