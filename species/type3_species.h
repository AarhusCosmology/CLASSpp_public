#pragma once
#include <string_view>
#include <vector>

#include "background.h"
#include "cdm.h"
#include "composite_species.h"
#include "scalar_field.h"
#include "species_build_context.h"

// ── Type 3 momentum transfer (arXiv:1604.04222), as pure functions ───────────
//
// Both hold in the synchronous and in the Newtonian gauge. phi_dot is the field's perturbed
// derivative along proper time, delta_phi' - phi'_bg psi (ScalarFieldSpecies::DeltaPhiDot); the
// lapse enters nowhere else, and the metric terms are the children's own. Every term is
// proportional to beta, so both are exactly 0 at beta = 0.
//
// With the field's (rho+p)theta = [k^2 phi'_bg delta_phi - 2 beta phi'_bg^2 theta_cdm]/(3 a^2), the
// CDM source is what conserves the total momentum of CDM and field:
//
//   2 beta {W (k^2 delta_phi - 2 phi'_bg theta_cdm) - k^2 phi'_bg phi_dot - 3 aH phi'_bg^2 theta_cdm}
//     / (3 a^2 rho_cdm - 2 beta phi'_bg^2),     W = a^2 V'/(1 - 2 beta).
//
// It is eq. (dP_type3_pert) of the paper plus the terms in theta_cdm, which the printed equation
// leaves out. Derivation:
// docs/superpowers/specs/2026-12-26-newtonian-gauge-remaining-species-design.md

/** Klein-Gordon source, added to the derivative of the field's velocity state. */
double Type3CouplingDeltaPhiPrime(double beta, double phi_prime_bg, double theta_cdm);

/** CDM Euler source, added to theta_cdm'. */
double Type3CouplingDeltaThetaCdm(double beta,
                                  double k2,
                                  double a_prime_over_a,
                                  double rho_cdm,
                                  double a2,
                                  double dV,
                                  double phi,
                                  double phi_dot,
                                  double phi_prime_bg,
                                  double theta_cdm);

/**
 * Type3Species: composite for the Pourtsidou-Tram Type 3 pure momentum transfer between cold dark
 * matter and a quintessence scalar field (arXiv:1604.04222). The children handle free streaming;
 * AddCouplingDerivs adds the momentum exchange, and the field's StressEnergy the -(2 beta/3) Zbar^2 theta_cdm
 * cross-term, Zbar = -phi'_bg/a.
 */
class Type3Species : public CompositeSpecies {
 public:
  static constexpr std::string_view kTypeName = "cdm_scf_momentum";

  enum ChildIndex { kCdm = 0, kScf = 1 };  // children_ order, set in the ctor
  static const CDMSpecies::PerturbLayout& cdm_layout(const CompositeSpecies::PerturbLayout& my) {
    return static_cast<const CDMSpecies::PerturbLayout&>(*my.child_layouts[kCdm]);
  }
  static const ScalarFieldSpecies::PerturbLayout& scf_layout(
      const CompositeSpecies::PerturbLayout& my) {
    return static_cast<const ScalarFieldSpecies::PerturbLayout&>(*my.child_layouts[kScf]);
  }

  Type3Species(const background& pba, double omega0_cdm, std::unique_ptr<ScalarFieldSpecies> scf);

  double beta() const {
    return scf_->beta();
  }

  void AddBackgroundOutput(OutputTable& row, const double* pvecback) const override;

  std::vector<ShootingTarget> GetShootingTargets() const override {
    return scf_->GetShootingTargets();
  }
  void ComputeShootingGuess(const SpeciesBuildContext& ctx,
                            std::vector<double>& guess,
                            std::vector<double>& dxdy) const override {
    scf_->ComputeShootingGuess(ctx, guess, dxdy);
  }
  double ComputeShootingResidual(const ShootingResidualContext& ctx,
                                 const ShootingTarget& target) const override {
    return scf_->ComputeShootingResidual(ctx, target);
  }

  static std::vector<Named> CreateAll(const SpeciesBuildContext& ctx);

  /** The children's; the field's momentum -2 beta phi'_bg^2 theta_cdm/(3 a^2) needs the dark matter's
   *  velocity (ScalarFieldSpecies::PerturbLayout::idx_theta_coupled). */
  void RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                   perturb_vector* pv,
                                   const precision* ppr,
                                   int& index_pt,
                                   const perturb_workspace* ppw,
                                   possible_gauges gauge) override;

 protected:
  void AddCouplingDerivs(double tau,
                         const double* y,
                         double* dy,
                         const perturb_parameters_and_workspace& ppaw) const override;

 private:
  CDMSpecies* cdm_         = nullptr;
  ScalarFieldSpecies* scf_ = nullptr;
};
