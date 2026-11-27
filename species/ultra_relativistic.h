#pragma once

#include <string>
#include <string_view>

#include "base_species.h"
#include "species_build_context.h"

struct background;

/**
 * Ultra-relativistic neutrinos / relics (UR) species.
 *
 * Background:  rho_ur = Omega0_ur * H0^2 / a^4,
 *              p_ur   = rho_ur / 3,
 *              dp/dloga = -4/3 * rho_ur.
 * Perturbations: full Boltzmann hierarchy in l (delta, theta, shear, l3..l_max).
 *   Supports UFA (fluid approximation) and RSA (radiation streaming).
 *   Non-standard ceff2_ur and cvis2_ur terms from ppt->three_ceff2_ur etc.
 */
class UltraRelativisticSpecies : public BaseSpecies {
 public:
  /** Benchmarked against ndf15 across the standard parameter range; see
   *  BaseSpecies::SupportsExplicitPerturbationEvolver(). */
  bool SupportsExplicitPerturbationEvolver() const override {
    return true;
  }
  static constexpr std::string_view kTypeName = "ur";

  UltraRelativisticSpecies(const background& pba, double omega0_ur);

  /** Every mode: l_max_ur. The tensor and vector hierarchies are the module's, which sizes them
   *  itself (l_max_ur for tensors, l_max_ur_vec for vectors); over-reporting is safe. */
  int MaxMultipole(const precision* ppr, PerturbMode /*mode*/) const override {
    return ppr->l_max_ur;
  }

  double GetOmega0() const override {
    return Omega0_ur_;
  }

  /** UR is radiation: its Omega0 seeds the early-time radiation density. */
  double GetRadiationOmega0() const override {
    return Omega0_ur_;
  }

  // ── Background ─────────────────────────────────────────────────────────────
  void RegisterBackgroundIndices(int& index_bg) override;
  void ComputeBackground(double a, const double* pvecback_B, double* pvecback) override;
  double Rho(const double* pvecback) const override;
  double P(const double* pvecback) const override;
  double PPrime(double a,
                double H,
                const double* pvecback_B,
                const double* pvecback) const override;

  bool IsFreestreaming() const override {
    return true;
  }
  void AddBackgroundOutput(OutputTable& row, const double* pvecback) const override;

  // ── Perturbations ──────────────────────────────────────────────────────────

  void RegisterTransferSourceIndices(int& index_tp, const SourceRequestContext& ctx) override;

  /** Per-species layout holding perturbation slot indices for UR. */
  struct PerturbLayout : BaseSpecies::PerturbLayout {
    int idx_delta = -1;  ///< index_pt_delta_ur
    int idx_theta = -1;  ///< index_pt_theta_ur
    int idx_shear = -1;  ///< index_pt_shear_ur
    int idx_l3    = -1;  ///< index_pt_l3_ur (only when ufa_off and l_max>=3)
    int l_max     = -1;  ///< 2 when ufa_on, else ppr->l_max_ur
  };

  std::unique_ptr<BaseSpecies::PerturbLayout> CreatePerturbLayout() const override {
    return std::make_unique<PerturbLayout>();
  }

  /** Registers delta_ur, theta_ur, shear_ur, and (when UFA is off) l3..l_max_ur. */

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

  /** Scalar mode: UR l>=3 multipoles not needed in sources when both rsa and ufa are off. */
  void MarkUsedInSources(const BaseSpecies::PerturbLayout& base,
                         const perturb_workspace* ppw,
                         int* used_in_sources) const override;

  /** Copy UR perturbations across an approximation switch (UFA on/off transition). */
  void CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                     const BaseSpecies::PerturbLayout& new_base,
                                     const double* old_y,
                                     double* new_y,
                                     const PerturbSwitchContext& ctx) const override;

  // ── Tensor mode ────────────────────────────────────────────────────────────
  //
  // The tensor "relativistic neutrino" hierarchy is NOT a UR-species concern: it
  // is a single hierarchy sourced by the gravitational waves and shared by ur and
  // massless-approximated ncdm. perturb_vector owns it (pv->tensor_ur_layout) and
  // the perturbations module registers/evolves it directly, so URSpecies has no
  // tensor index-registration or tensor-derivs overrides.

  static std::vector<Named> CreateAll(const SpeciesBuildContext& ctx);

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
  /** For a massless species that follows UR's equations, named `name` and writing its
   *  output columns as rho_<label>, d_<label>, delta_<label>, ... */
  UltraRelativisticSpecies(const background& pba,
                           double omega0_ur,
                           const std::string& name,
                           std::string label);

 private:
  double Omega0_ur_;
  double H0_;
  std::string label_;

  int index_tp_delta_ = -1;  // #309 transfer-source slot
  int index_tp_theta_ = -1;
};
