#pragma once

#include <string_view>

#include "delta_theta_species.h"
#include "species_build_context.h"

struct background;

/**
 * Cold Dark Matter (CDM) species.
 *
 * Background:  rho_cdm = Omega0_cdm * H0^2 / a^3,  p = 0
 * Perturbations: pressureless fluid, no anisotropic stress.
 *   Newtonian gauge: evolves delta_cdm and theta_cdm.
 *   Synchronous gauge: evolves delta_cdm only (theta = 0 by gauge choice).
 */
class CDMSpecies : public DeltaThetaSpecies {
 public:
  /** Benchmarked against ndf15 across the standard parameter range; see
   *  BaseSpecies::SupportsExplicitPerturbationEvolver(). */
  bool SupportsExplicitPerturbationEvolver() const override {
    return true;
  }
  static constexpr std::string_view kTypeName = "cdm";

  explicit CDMSpecies(const background& pba, double omega0_cdm, bool coupled = false);

  double GetOmega0() const override {
    return Omega0_cdm_;
  }

  /** Derived parameters (Cosmology::GetDerivedParameter): Omega0_cdm. */
  std::optional<double> GetParam(const std::string& name) const override {
    if (name == "Omega0_cdm") {
      return GetOmega0();
    }
    return std::nullopt;
  }

  // ── Background ─────────────────────────────────────────────────────────────
  void RegisterBackgroundIndices(int& index_bg) override;
  void AddBackgroundOutput(OutputTable& row, const double* pvecback) const override;
  void ComputeBackground(double a, const double* pvecback_B, double* pvecback) override;
  double P(const double* pvecback) const override;

  // ── Perturbations ──────────────────────────────────────────────────────────
  void RegisterTransferSourceIndices(int& index_tp, const SourceRequestContext& ctx) override;
  void RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                   perturb_vector* pv,
                                   const precision* ppr,
                                   int& index_pt,
                                   const perturb_workspace* ppw,
                                   possible_gauges gauge) override;
  void PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                     double tau,
                     const double* y,
                     double* dy,
                     const perturb_parameters_and_workspace& ppaw) const override;
  void AddTransferOutput(OutputTable& row,
                         const double* tk,
                         const PerturbationsModule& mod,
                         file_format fmt,
                         TransferColumnSection section = TransferColumnSection::all) const override;
  StressEnergyContribution StressEnergy(const BaseSpecies::PerturbLayout& base,
                                        const perturb_vector* pv,
                                        const double* y,
                                        const double* pvecback,
                                        const perturb_workspace* ppw) const override;
  void ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                              double* y,
                              const PerturbIcContext& ctx) override;

  static std::vector<Named> CreateAll(const SpeciesBuildContext& ctx);

 private:
  double Omega0_cdm_;
  double H0_;
  bool coupled_ = false;
};
