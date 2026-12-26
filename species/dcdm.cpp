#include "dcdm.h"

#include "background.h"
#include "background_module.h"
#include "perturbations.h"
#include "perturbations_module.h"

DCDMSpecies::DCDMSpecies(const background& pba,
                         double omega0_dcdmdr,
                         double Gamma_dcdm,
                         double Omega_ini_dcdm)
    : DeltaThetaSpecies("DCDM", EnergyType::Matter, "dcdm"), pba_(pba),
      Omega0_dcdmdr_(omega0_dcdmdr), Gamma_dcdm_(Gamma_dcdm), Omega_ini_dcdm_(Omega_ini_dcdm) {}

void DCDMSpecies::RegisterBackgroundIndices(int& index_bg) {
  class_define_index(index_bg_rho_, true, index_bg, 1);
}

void DCDMSpecies::RegisterIntegrationIndices(int& index_bi) {
  class_define_index(index_bi_rho_dcdm_, true, index_bi, 1);
}

void DCDMSpecies::SetBackgroundInitialConditions(const BackgroundICContext& ctx) {
  ctx.pvecback_integration[index_bi_rho_dcdm_] = Omega_ini_dcdm_ * std::pow(pba_.H0, 2) *
                                                 std::pow(1.0 / ctx.a_ini, 3);
}

void DCDMSpecies::ComputeBackground(double /*a*/, const double* pvecback_B, double* pvecback) {
  pvecback[index_bg_rho_] = pvecback_B[index_bi_rho_dcdm_];
}

void DCDMSpecies::BackgroundDerivs(double /*tau*/,
                                   const double* y,
                                   double* dy,
                                   const double* pvecback) {
  const double a   = pvecback[bgm_->index_bg_a_];
  const double H   = pvecback[bgm_->index_bg_H_];
  const double rho = y[index_bi_rho_dcdm_];
  /** rho' = -a*(3H + Gamma) * rho */
  dy[index_bi_rho_dcdm_] = -a * (3. * H + Gamma_dcdm_) * rho;
}

double DCDMSpecies::P(const double* /*pvecback*/) const {
  return 0.;
}

double DCDMSpecies::RhoPrimeOverRho(const double* pvecback, double a_prime_over_a) const {
  // ρ̇/ρ = -a(3H + Γ) = -3ℋ - aΓ  (same physics as BackgroundDerivs).
  const double a = pvecback[bgm_->index_bg_a_];
  return -3. * a_prime_over_a - a * Gamma_dcdm_;
}

void DCDMSpecies::PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                                double /*tau*/,
                                const double* y,
                                double* dy,
                                const perturb_parameters_and_workspace& ppaw) const {
  const auto& layout              = static_cast<const PerturbLayout&>(base);
  const perturb_workspace* ppw    = ppaw.ppw;
  const PerturbScalarContext& ctx = ppw->scalar_ctx;

  dy[layout.idx_delta] = -(y[layout.idx_theta] + ctx.metric_continuity) -
                         ctx.a * Gamma_dcdm_ / ctx.k2 * ctx.metric_euler;
  dy[layout.idx_theta] = -ctx.a_prime_over_a * y[layout.idx_theta] + ctx.metric_euler;
}

BaseSpecies::StressEnergyContribution DCDMSpecies::StressEnergy(
    const BaseSpecies::PerturbLayout& base,
    const perturb_vector* /*pv*/,
    const double* y,
    const double* pvecback,
    const perturb_workspace* ppw) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  StressEnergyContribution se;
  se.rho              = pvecback[index_bg_rho_];
  se.p                = 0.;
  se.delta_rho        = pvecback[index_bg_rho_] * y[layout.idx_delta];
  se.rho_plus_p_theta = pvecback[index_bg_rho_] * y[layout.idx_theta];
  se.delta_p          = 0.;
  se.rho_plus_p_shear = 0.;
  se.rho_prime_excess = -ppw->scalar_ctx.a * Gamma_dcdm_ * se.rho;
  return se;
}

void DCDMSpecies::ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                                         double* y,
                                         const PerturbIcContext& ctx) {
  if (ctx.index_ic != ctx.p_mod->index_ic_ad_) {
    return;
  }
  const auto& layout = static_cast<const PerturbLayout&>(base);
  if (layout.idx_delta >= 0) {
    y[layout.idx_delta] = 3. / 4. * ctx.delta_g_ic;
  }
}
