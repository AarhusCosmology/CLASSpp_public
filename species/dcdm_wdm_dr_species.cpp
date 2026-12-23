#include "dcdm_wdm_dr_species.h"

#include <cmath>
#include <string>

#include "background_module.h"
#include "errors.h"
#include "perturbations_module.h"
#include "species/species_input.h"

DCDM_WDM_DR_Species::DCDM_WDM_DR_Species(std::unique_ptr<WdmDecayProductSpecies> wdm,
                                         const background* pba,
                                         const BackgroundModule* bgm,
                                         double omega0_combined,
                                         double Omega_ini_dcdm)
    : DCDM_WDM_Species(std::move(wdm), pba, bgm, omega0_combined, Omega_ini_dcdm) {
  dr_share_ = 1. - wdm_->energy_share();
  auto dr   = std::make_unique<DarkRadiationSpecies>(name() + "_DR", pba, bgm);
  dr_       = dr.get();
  children_.push_back(std::move(dr));  // kDr = 2, after the parent and the daughter
}

// ─────────────────────────────────────────────────────────────────────────────
// Background: dcdm_dr's DR, with epsilon of its source
// ─────────────────────────────────────────────────────────────────────────────

void DCDM_WDM_DR_Species::SetBackgroundInitialConditions(const BackgroundICContext& ctx) {
  DCDM_WDM_Species::SetBackgroundInitialConditions(ctx);
  // As DCDM_DR_Species: the DR a decay in the radiation era has produced by a_ini,
  // rho_dr a^4 = (1/3) a^6 rho_dcdm Gamma / (H0 sqrt(Omega_rad)), times the DR's share.
  const double Omega_rad    = ctx.rho_rad * std::pow(ctx.a_ini, 4) / std::pow(pba_->H0, 2);
  const double rho_dcdm_ini = ctx.pvecback_integration[dcdm_->bi_rho_index()];
  const double f = dr_share_ / 3. * std::pow(ctx.a_ini, 6) * rho_dcdm_ini * dcdm_->Gamma_dcdm() /
                   std::pow(pba_->H0, 3) / std::sqrt(Omega_rad);
  ctx.pvecback_integration[dr_->bi_rho_index()] = f * std::pow(pba_->H0, 2) /
                                                  std::pow(ctx.a_ini, 4);
}

void DCDM_WDM_DR_Species::BackgroundDerivs(double tau,
                                           const double* y,
                                           double* dy,
                                           const double* pvecback) {
  // Children (DCDM decay, DR dilution) and the daughter's injection.
  DCDM_WDM_Species::BackgroundDerivs(tau, y, dy, pvecback);
  const double a           = pvecback[bgm_->index_bg_a_];
  dy[dr_->bi_rho_index()] += dr_share_ * a * dcdm_->Gamma_dcdm() * dcdm_->Rho(pvecback);
}

void DCDM_WDM_DR_Species::AddBackgroundOutput(OutputTable& row, const double* pvecback) const {
  DCDM_WDM_Species::AddBackgroundOutput(row, pvecback);
  row.Set("(.)rho_dr_" + name(), dr_->Rho(pvecback));
}

// ─────────────────────────────────────────────────────────────────────────────
// Perturbations: the daughter's injection (base) and dcdm_dr's DR sources
// ─────────────────────────────────────────────────────────────────────────────

void DCDM_WDM_DR_Species::AddCouplingDerivs(double tau,
                                            const double* y,
                                            double* dy,
                                            const perturb_parameters_and_workspace& ppaw) const {
  DCDM_WDM_Species::AddCouplingDerivs(tau, y, dy, ppaw);

  const perturb_workspace* ppw    = ppaw.ppw;
  const perturb_vector* pv        = ppw->pv.get();
  const PerturbScalarContext& ctx = ppw->scalar_ctx;
  const auto& dcdm_lay            = dcdm_layout(*pv->species_layouts[collection_index_]);
  const auto& dr_lay              = dr_layout(*pv->species_layouts[collection_index_]);
  if (dcdm_lay.idx_delta < 0 || dr_lay.idx_F0 < 0) {
    return;
  }

  const double* pvecback = ppw->pvecback.data();
  const double a         = ctx.a;
  const double k         = ctx.k;
  // d(rho_dr a^4 / H0^2)/dtau from the decays, as DCDM_DR_Species, times epsilon.
  const double rprime_dr = dr_share_ * dcdm_->Gamma_dcdm() * dcdm_->Rho(pvecback) * std::pow(a, 5) /
                           (pba_->H0 * pba_->H0);
  const int base         = dr_lay.idx_F0;
  dy[base + 0] += rprime_dr * (y[dcdm_lay.idx_delta] + ctx.metric_euler / (k * k));
  dy[base + 1] += rprime_dr / k * y[dcdm_lay.idx_theta];
}

// ─────────────────────────────────────────────────────────────────────────────
// Factory
// ─────────────────────────────────────────────────────────────────────────────

std::vector<Named> DCDM_WDM_DR_Species::CreateAll(const SpeciesBuildContext& ctx) {
  const auto instances = ctx.pfc->instances_with("type", std::string(kTypeName));
  std::vector<Named> result;
  if (instances.empty()) {
    return result;
  }
  RequireSynchronousGauge(*ctx.pfc, std::string(kTypeName));

  result.reserve(instances.size());
  for (const auto& nm : instances) {
    (void) ctx.pfc->get<std::string>(nm + ".type");  // mark consumed
    SpeciesInput in(ctx.pfc, nm);

    class_test_severe(in.get<double>("vkick").has_value(),
                      "species '%s': dcdm_wdm_dr takes epsilon, the dark radiation's share of the "
                      "parent's rest energy; the WDM's velocity epsilon/(1 - epsilon) follows",
                      nm.c_str());
    auto eps_opt = in.get<double>("epsilon");
    class_test_severe(!eps_opt.has_value(),
                      "species '%s': dcdm_wdm_dr needs epsilon = (1 - m_wdm^2/m_dcdm^2)/2, the "
                      "dark radiation's share of the parent's rest energy, in [1e-8, 0.5]",
                      nm.c_str());
    const double eps = *eps_opt;
    class_test(!(eps >= 1e-8 && eps <= 0.5),
               "species '%s': epsilon = %g must be in [1e-8, 0.5] (epsilon -> 0 is cold dark "
               "matter)",
               nm.c_str(),
               eps);

    // m = M sqrt(1 - 2 eps), p = eps M, E_wdm = (1 - eps) M.
    WdmDecayProductSpecies::Kinematics kin;
    kin.vkick            = eps / (1. - eps);
    kin.mass_over_energy = std::sqrt(1. - 2. * eps) / (1. - eps);
    kin.energy_share     = 1. - eps;
    kin.rest_mass_share  = std::sqrt(1. - 2. * eps);

    const int l_max_dr = in.get_l_max("l_max_dr");  // -1: the precision default l_max_dr
    auto make_daughter = [&]() {
      return std::make_unique<WdmDecayProductSpecies>(ctx.pfc,
                                                      nm,
                                                      *ctx.ncdm_settings,
                                                      ctx.pba,
                                                      ctx.bgm,
                                                      kin);
    };
    auto make_composite = [&](std::unique_ptr<WdmDecayProductSpecies> wdm,
                              double omega0_combined,
                              double Omega_ini_dcdm) -> std::unique_ptr<DCDM_WDM_Species> {
      auto composite = std::make_unique<DCDM_WDM_DR_Species>(std::move(wdm),
                                                             ctx.pba,
                                                             ctx.bgm,
                                                             omega0_combined,
                                                             Omega_ini_dcdm);
      composite->dr().SetLMaxInput(l_max_dr);
      return composite;
    };
    result.push_back({nm, BuildInstance(ctx, nm, make_daughter, make_composite)});
  }
  return result;
}
