#include "baryons.h"

#include "background_module.h"
#include "perturbations.h"
#include "perturbations_module.h"
#include "thermodynamics_module.h"

void BaryonsSpecies::RegisterVectorPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                                       perturb_vector* /*pv*/,
                                                       const precision* /*ppr*/,
                                                       int& index_pt,
                                                       const perturb_workspace* /*ppw*/,
                                                       possible_gauges /*gauge*/) {
  auto& layout     = static_cast<PerturbLayout&>(base);
  layout.idx_theta = index_pt++; /* v_b^{(1)} */
}

// ── PerturbDerivs ────────────────────────────

void BaryonsSpecies::PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                                   double /*tau*/,
                                   const double* y,
                                   double* dy,
                                   const perturb_parameters_and_workspace& ppaw) const {
  const auto& layout              = static_cast<const PerturbLayout&>(base);
  const perturb_workspace* ppw    = ppaw.ppw;
  const PerturbScalarContext& ctx = ppw->scalar_ctx;

  const double k2                = ppaw.k * ppaw.k;
  const double a_prime_over_a    = ctx.a_prime_over_a;
  const double metric_continuity = ctx.metric_continuity;
  const double metric_euler      = ctx.metric_euler;
  const double R                 = ctx.R;
  const double s2_squared        = ctx.s2_squared;

  const double theta_b = y[layout.idx_theta];
  /* theta_g from context: RSA-corrected photon velocity */
  const double theta_g = ctx.theta_g;
  const double delta_g = ctx.delta_g;

  const double dkappa =
      ppw->pvecthermo[ppaw.perturbations_module->GetThermodynamicsModule()->index_th_dkappa_];

  /* baryon pressure perturbation / rho (same logic as StressEnergy delta_p branch) */
  double delta_p_b_over_rho_b;
  if (ppt_->has_perturbed_recombination &&
      ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_off)) {
    delta_p_b_over_rho_b = ppw->pvecthermo[thm_->index_th_wb_] *
                           (y[layout.idx_delta] +
                            y[ppw->pv->index_pt_perturbed_recombination_delta_temp]);
  }
  else {
    delta_p_b_over_rho_b = ppw->pvecthermo[thm_->index_th_cb2_] * y[layout.idx_delta];
  }

  /* density equation */
  dy[layout.idx_delta] = -(theta_b + metric_continuity);

  if (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_off)) {
    /* Full equation */
    dy[layout.idx_theta] = -a_prime_over_a * theta_b + metric_euler + k2 * delta_p_b_over_rho_b +
                           R * dkappa * (theta_g - theta_b);
  }
  else {
    /* TCA on: tight-coupling approximation for theta_b */
    dy[layout.idx_theta] =
        (-a_prime_over_a * theta_b +
         k2 * (delta_p_b_over_rho_b + R * (delta_g / 4. - s2_squared * ppw->tca_shear_g)) +
         R * ppw->tca_slip) /
            (1. + R) +
        metric_euler;
  }
}

// Direct fused override: one dispatch, no inner virtual calls. Reproduces each
// individual function bit-for-bit (baryons: P ≡ 0, ρ+P = ρ, no shear).
BaseSpecies::StressEnergyContribution BaryonsSpecies::StressEnergy(
    const BaseSpecies::PerturbLayout& base,
    const perturb_vector* pv,
    const double* y,
    const double* pvecback,
    const perturb_workspace* ppw) const {
  const auto& layout = static_cast<const BaryonsSpecies::PerturbLayout&>(base);
  const double rho_b = pvecback[index_bg_rho_];
  StressEnergyContribution se;
  se.rho              = rho_b;
  se.delta_rho        = rho_b * y[layout.idx_delta];
  se.rho_plus_p_theta = rho_b * y[layout.idx_theta];
  if (ppt_->has_perturbed_recombination &&
      ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_off)) {
    se.delta_p = rho_b * ppw->pvecthermo[thm_->index_th_wb_] *
                 (y[layout.idx_delta] + y[pv->index_pt_perturbed_recombination_delta_temp]);
  }
  else {
    se.delta_p = rho_b * ppw->pvecthermo[thm_->index_th_cb2_] * y[layout.idx_delta];
  }
  return se;
}

// ── ApplyInitialConditions ───────────────────

void BaryonsSpecies::ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                                            double* y,
                                            const PerturbIcContext& ctx) {
  const auto& layout             = static_cast<const PerturbLayout&>(base);
  const PerturbationsModule* mod = ctx.p_mod;
  if (layout.idx_delta < 0 || layout.idx_theta < 0) {
    return;
  }

  if (ctx.index_ic == mod->index_ic_ad_ || ctx.index_ic == mod->index_ic_cdi_ ||
      ctx.index_ic == mod->index_ic_niv_) {
    y[layout.idx_delta] = 3. / 4. * ctx.delta_g_ic;
    y[layout.idx_theta] = ctx.theta_g_ic;
  }
  else if (ctx.index_ic == mod->index_ic_bi_) {
    y[layout.idx_delta] = ctx.ppr->entropy_ini + 3. / 4. * ctx.delta_g_ic;
    y[layout.idx_theta] = ctx.theta_g_ic;
  }
  else if (ctx.index_ic == mod->index_ic_nid_) {
    y[layout.idx_delta] = ctx.ppr->entropy_ini * ctx.fracnu / ctx.fracg / 8. * ctx.ktau_two;
    y[layout.idx_theta] = ctx.theta_g_ic;
  }
}

// ── Factory ───────────────────────────────────────────────────────────────────

std::vector<Named> BaryonsSpecies::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;
  result.push_back({"Baryons", std::make_unique<BaryonsSpecies>(*ctx.pba)});
  return result;
}
