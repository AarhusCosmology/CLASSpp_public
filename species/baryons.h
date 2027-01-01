#pragma once
#include <string_view>

#include "background.h"
#include "delta_theta_species.h"
#include "perturbations.h"
#include "species_build_context.h"

/** Baryons: rho ~ a^{-3}. Two perturbation variables: delta_b, theta_b. */
class BaryonsSpecies : public DeltaThetaSpecies {
 public:
  /** Benchmarked against ndf15 across the standard parameter range; see
   *  BaseSpecies::SupportsExplicitPerturbationEvolver(). */
  bool SupportsExplicitPerturbationEvolver() const override {
    return true;
  }
  static constexpr std::string_view kTypeName = "baryons";

  explicit BaryonsSpecies(const background& pba)
      : DeltaThetaSpecies("Baryons", EnergyType::Matter, "b"), pba_(pba) {}

  static std::vector<Named> CreateAll(const SpeciesBuildContext& ctx);

  double GetOmega0() const override {
    return pba_.Omega0_b;
  }

  void RegisterBackgroundIndices(int& index_bg) override {
    index_bg_rho_ = index_bg++;
  }

  void ComputeBackground(double a, const double* /*pvecback_B*/, double* pvecback) override {
    pvecback[index_bg_rho_] = pba_.Omega0_b * pba_.H0 * pba_.H0 / (a * a * a);
  }

  double P(const double* /*pvecback*/) const override {
    return 0.;
  }

  void AddBackgroundOutput(OutputTable& row, const double* pvecback) const override {
    row.Set("(.)rho_b", pvecback[index_bg_rho_]);
  }

  // ── Perturbation index registration ────────────────────────────────────────

  void RegisterVectorPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                         perturb_vector* pv,
                                         const precision* ppr,
                                         int& index_pt,
                                         const perturb_workspace* ppw,
                                         possible_gauges gauge) override;

  // ── PerturbDerivs ──────────────────────────────────────────────────────────

  void PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                     double tau,
                     const double* y,
                     double* dy,
                     const perturb_parameters_and_workspace& ppaw) const override;

  // ── Source filling and initial conditions ──────────────────────────────────

  void ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                              double* y,
                              const PerturbIcContext& ctx) override;

  // ── Stress-energy observables ───────────────────────────────────────────────

  StressEnergyContribution StressEnergy(const BaseSpecies::PerturbLayout& base,
                                        const perturb_vector* pv,
                                        const double* y,
                                        const double* pvecback,
                                        const perturb_workspace* ppw) const override;

  void SetThermodynamicsModule(const ThermodynamicsModule* thm) override {
    thm_ = thm;
  }
  void SetPerturbs(const perturbs* ppt) override {
    ppt_ = ppt;
  }

 private:
  const background& pba_;
  const ThermodynamicsModule* thm_ = nullptr;
  const perturbs* ppt_             = nullptr;
};
