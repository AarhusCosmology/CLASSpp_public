#include "cdm.h"

#include "background.h"
#include "background_module.h"
#include "perturbations.h"
#include "perturbations_module.h"

CDMSpecies::CDMSpecies(const background& pba, double omega0_cdm, bool coupled)
    : DeltaThetaSpecies("CDM", EnergyType::Matter, "cdm"), Omega0_cdm_(omega0_cdm), H0_(pba.H0),
      coupled_(coupled) {}

void CDMSpecies::RegisterBackgroundIndices(int& index_bg) {
  class_define_index(index_bg_rho_, true, index_bg, 1);
}

void CDMSpecies::ComputeBackground(double a, const double* /*pvecback_B*/, double* pvecback) {
  pvecback[index_bg_rho_] = Omega0_cdm_ * H0_ * H0_ / (a * a * a);
}

double CDMSpecies::P(const double* /*pvecback*/) const {
  return 0.;
}

void CDMSpecies::AddBackgroundOutput(OutputTable& row, const double* pvecback) const {
  row.Set("(.)rho_cdm", pvecback[index_bg_rho_]);
}

/* theta_cdm is a variable in Newtonian gauge, and in synchronous gauge when a composite couples it;
   otherwise it is zero there by the choice of gauge. */
void CDMSpecies::RegisterTransferSourceIndices(int& index_tp, const SourceRequestContext& ctx) {
  const bool has_theta = coupled_ || ctx.gauge == static_cast<int>(possible_gauges::newtonian);
  class_define_index(index_tp_delta_, ctx.wants_density, index_tp, 1);
  class_define_index(index_tp_theta_, ctx.wants_velocity && has_theta, index_tp, 1);
}

void CDMSpecies::RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                             perturb_vector* /*pv*/,
                                             const precision* /*ppr*/,
                                             int& index_pt,
                                             const perturb_workspace* /*ppw*/,
                                             int gauge) {
  auto& layout         = static_cast<PerturbLayout&>(base);
  const bool has_theta = coupled_ || gauge == static_cast<int>(possible_gauges::newtonian);
  class_define_index(layout.idx_delta, true, index_pt, 1);
  class_define_index(layout.idx_theta, has_theta, index_pt, 1);
}

void CDMSpecies::PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                               double /*tau*/,
                               const double* y,
                               double* dy,
                               const perturb_parameters_and_workspace& ppaw) const {
  const auto& layout              = static_cast<const PerturbLayout&>(base);
  const perturb_workspace* ppw    = ppaw.ppw;
  const PerturbScalarContext& ctx = ppw->scalar_ctx;
  const auto gauge                = ppaw.perturbations_module->GetPerturbs()->gauge;

  if (gauge == possible_gauges::newtonian || coupled_) {
    dy[layout.idx_delta] = -(y[layout.idx_theta] + ctx.metric_continuity);
    dy[layout.idx_theta] = -ctx.a_prime_over_a * y[layout.idx_theta] + ctx.metric_euler;
  }
  else { /* synchronous, uncoupled: theta_cdm = 0 by gauge choice */
    dy[layout.idx_delta] = -ctx.metric_continuity;
  }
}

// Direct fused override: one dispatch, no inner virtual calls. Each field
// reproduces its individual function bit-for-bit (P, delta_p, shear ≡ 0).
BaseSpecies::StressEnergyContribution CDMSpecies::StressEnergy(
    const BaseSpecies::PerturbLayout& base,
    const perturb_vector* /*pv*/,
    const double* y,
    const double* pvecback,
    const perturb_workspace* /*ppw*/) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  StressEnergyContribution se;
  se.rho              = pvecback[index_bg_rho_];
  se.delta_rho        = pvecback[index_bg_rho_] * y[layout.idx_delta];
  se.rho_plus_p_theta = (layout.idx_theta >= 0) ? pvecback[index_bg_rho_] * y[layout.idx_theta]
                                                : 0.;
  return se;
}

void CDMSpecies::ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                                        double* y,
                                        const PerturbIcContext& ctx) {
  const auto& layout             = static_cast<const PerturbLayout&>(base);
  const PerturbationsModule* mod = ctx.p_mod;
  if (layout.idx_delta < 0) {
    return;
  }

  if (ctx.index_ic == mod->index_ic_ad_ || ctx.index_ic == mod->index_ic_bi_) {
    y[layout.idx_delta] = 3. / 4. * ctx.delta_g_ic;
  }
  else if (ctx.index_ic == mod->index_ic_cdi_) {
    y[layout.idx_delta] = ctx.ppr->entropy_ini + 3. / 4. * ctx.delta_g_ic;
  }
  else if (ctx.index_ic == mod->index_ic_nid_) {
    y[layout.idx_delta] = -ctx.ppr->entropy_ini * ctx.fracnu * ctx.fracb / ctx.fracg / 80. *
                          ctx.ktau_two * ctx.om * ctx.tau;
  }
  else if (ctx.index_ic == mod->index_ic_niv_) {
    y[layout.idx_delta] = -ctx.ppr->entropy_ini * 9. / 64. * ctx.fracnu * ctx.fracb / ctx.fracg *
                          ctx.k * ctx.tau * ctx.om * ctx.tau;
  }

  if (layout.idx_theta >= 0) {
    y[layout.idx_theta] = 0.;
  }
}

void CDMSpecies::AddTransferOutput(OutputTable& row,
                                   const double* tk,
                                   const PerturbationsModule& mod,
                                   file_format fmt,
                                   TransferColumnSection section) const {
  DeltaThetaSpecies::AddTransferOutput(row, tk, mod, fmt, section);
  if (fmt == file_format::camb_format && section != TransferColumnSection::velocity &&
      index_tp_delta_ >= 0) {
    row.Set("-T_cdm/k2", tk[index_tp_delta_]);
  }
}

// ── Factory ───────────────────────────────────────────────────────────────────

std::vector<Named> CDMSpecies::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;
  // CDM's Omega0 is the resolved cdm slot of the coupled-species budget
  // (parser block in InputModule::ReadCoupledOmegaBudget applied the user's
  // Omega_cdm / omega_cdm, then any f_idm_dr / f_idm_drmd subtractions, then
  // the synchronous-gauge minimum). Absent slot → CDM absent.
  if (!ctx.omega_budget || !ctx.omega_budget->cdm.has_value()) {
    return result;
  }
  const double omega0 = *ctx.omega_budget->cdm;
  if (omega0 == 0.0) {
    return result;
  }
  // When the Type-3 (scf_veta) coupling is active, the Type3 composite owns the
  // (coupled) CDM child; the standalone factory must not also build one.
  if (auto veta = ctx.pfc->get<double>("scf_veta"); veta.has_value() && *veta != 0.) {
    return result;  // the Type3 composite owns the CDM
  }
  result.push_back({"CDM", std::make_unique<CDMSpecies>(*ctx.pba, omega0)});
  return result;
}
