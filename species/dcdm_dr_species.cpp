#include "dcdm_dr_species.h"

#include <cmath>
#include <string_view>

#include "background_module.h"
#include "errors.h"
#include "perturbations_module.h"

DCDM_DR_Species::DCDM_DR_Species(const background* pba,
                                 const BackgroundModule* bgm,
                                 double omega0_dcdmdr,
                                 double Gamma_dcdm,
                                 double Omega_ini_dcdm)
    : CompositeSpecies("DCDM_DR", BaseSpecies::EnergyType::Other), pba_(pba) {
  bgm_       = bgm;
  auto dcdm  = std::make_unique<DCDMSpecies>(*pba, omega0_dcdmdr, Gamma_dcdm, Omega_ini_dcdm);
  auto dr_sp = std::make_unique<DarkRadiationSpecies>("DR", pba, bgm);
  dcdm_      = dcdm.get();
  dr_sp_     = dr_sp.get();
  children_.push_back(std::move(dcdm));
  children_.push_back(std::move(dr_sp));
}

void DCDM_DR_Species::AddBackgroundOutput(OutputTable& row, const double* pvecback) const {
  row.Set("(.)rho_dcdm", dcdm().Rho(pvecback));
  row.Set("(.)rho_dr", dr().Rho(pvecback));
}

void DCDM_DR_Species::SetBackgroundInitialConditions(const BackgroundICContext& ctx) {
  // Initialize children first (DCDM)
  CompositeSpecies::SetBackgroundInitialConditions(ctx);

  // Then add the DR initial condition from DCDM decay.  This method only runs
  // when a DCDM_DR_Species exists, so the legacy pba->has_dcdm guard is gone.
  // Total radiation Omega0 at a_ini, recovered from the module-wide rho_rad
  // (rho_rad = Omega_rad * H0^2 / a_ini^4). This includes every radiation-like
  // species (photons, UR, IDR, ...) consistently and needs no cross-species lookup.
  const double Omega_rad    = ctx.rho_rad * std::pow(ctx.a_ini, 4) / std::pow(pba_->H0, 2);
  const double rho_dcdm_ini = ctx.pvecback_integration[dcdm_->bi_rho_index()];
  double f = 1. / 3. * std::pow(ctx.a_ini, 6) * rho_dcdm_ini * dcdm_->Gamma_dcdm() /
             std::pow(pba_->H0, 3) / std::sqrt(Omega_rad);
  ctx.pvecback_integration[dr_sp_->bi_rho_index()] = f * std::pow(pba_->H0, 2) /
                                                     std::pow(ctx.a_ini, 4);
}

void DCDM_DR_Species::ComputeBackground(double a, const double* pvecback_B, double* pvecback) {
  CompositeSpecies::ComputeBackground(a, pvecback_B, pvecback);
  dr_sp_->SetInjection(pvecback, a * dcdm_->Gamma_dcdm() * dcdm_->Rho(pvecback));
}

// ── Perturbation layout-based overrides ───────────────────────────────────────
// Registration, PerturbDerivs, ICs, StressEnergy and the approximation-switch
// copy all use the generic CompositeSpecies child loops.

void DCDM_DR_Species::AddCouplingDerivs(double /*tau*/,
                                        const double* y,
                                        double* dy,
                                        const perturb_parameters_and_workspace& ppaw) const {
  const perturb_workspace* ppw    = ppaw.ppw;
  const perturb_vector* pv        = ppw->pv.get();
  const PerturbScalarContext& ctx = ppw->scalar_ctx;

  const auto& dcdm_lay = dcdm_layout(*pv->species_layouts[collection_index_]);
  const auto& dr_lay   = dr_layout(*pv->species_layouts[collection_index_]);
  if (dcdm_lay.idx_delta < 0 || dr_lay.idx_F0 < 0) {
    return;
  }

  const double* pvecback = ppw->pvecback.data();
  const double a         = ctx.a;
  const double k         = ctx.k;

  const int base         = dr_lay.idx_F0;
  const double rprime_dr = dcdm_->Gamma_dcdm() * dcdm_->Rho(pvecback) * std::pow(a, 5) /
                           (pba_->H0 * pba_->H0);

  const double delta_dcdm = y[dcdm_lay.idx_delta];
  const double theta_dcdm = y[dcdm_lay.idx_theta];

  // Add DCDM source to this channel's DR l=0 and l=1
  dy[base + 0] += rprime_dr * (delta_dcdm + ctx.metric_euler / (k * k));
  dy[base + 1] += rprime_dr / k * theta_dcdm;
}

// ── Shooter hooks ─────────────────────────────────────────────────────────────

std::vector<ShootingTarget> DCDM_DR_Species::GetShootingTargets() const {
  if (shooting_target_) {
    return {*shooting_target_};
  }
  return {};
}

void DCDM_DR_Species::ComputeShootingGuess(const SpeciesBuildContext& ctx,
                                           std::vector<double>& guess,
                                           std::vector<double>& dxdy) const {
  const background& ba = *ctx.pba;
  const std::string& t = shooting_target_->target_name;
  const double tv      = shooting_target_->target_value;
  // For Omega_M we need CDM / IDM_DR / DCDM_DR contributions, sourced from the
  // SpeciesOmegaBudget that InputModule fills before species construction.
  const SpeciesOmegaBudget* budget = ctx.omega_budget;
  const double Omega0_cdm_eff      = budget ? budget->cdm.value_or(0.) : 0.;
  const double Omega0_idm_dr_eff   = budget ? budget->idm_dr.value_or(0.) : 0.;
  // The sector today, or its initial density where that is the target.
  double Omega0_dcdmdr = budget ? budget->dcdmdr.value_or(0.) : 0.;
  if (t == "Omega_ini_dcdm") {
    Omega0_dcdmdr = tv;
  }
  else if (t == "omega_ini_dcdm") {
    Omega0_dcdmdr = tv / (ba.h * ba.h);
  }
  const double Omega_M = Omega0_cdm_eff + Omega0_idm_dr_eff + Omega0_dcdmdr + ba.Omega0_b;
  const double gamma   = dcdm_->Gamma_dcdm() / ba.H0;
  const double a_decay = (gamma > 1) ? pow(1 + (gamma * gamma - 1.) / Omega_M, -1. / 3.) : 1.0;
  if (t == "Omega_dcdmdr" || t == "omega_dcdmdr") {
    const double tgt = (t == "omega_dcdmdr") ? tv / ba.h / ba.h : tv;
    guess.push_back(tgt / a_decay);
    dxdy.push_back((tgt / a_decay) / tv);
  }
  else {  // Omega_ini_dcdm / omega_ini_dcdm
    guess.push_back(tv * a_decay);
    dxdy.push_back((gamma > 100) ? a_decay * (gamma / 100) : a_decay);
  }
}

double DCDM_DR_Species::ComputeShootingResidual(const ShootingResidualContext& ctx,
                                                const ShootingTarget& target) const {
  const background& ba  = *ctx.pba;
  const double* bg      = ctx.bg_today;
  const double H0       = ba.H0;
  const double rho_dcdm = dcdm_->Rho(bg);
  // DCDM_DR composite always owns a DR sub-species, so the legacy has_dr guard is gone.
  const double rho_dr  = dr_sp_->Rho(bg);
  const std::string& t = target.target_name;
  if (t == "Omega_dcdmdr") {
    return (rho_dcdm + rho_dr) / (H0 * H0) - target.target_value;
  }
  if (t == "omega_dcdmdr") {
    return (rho_dcdm + rho_dr) / (H0 * H0) - target.target_value / ba.h / ba.h;
  }
  // Omega_ini_dcdm / omega_ini_dcdm: target is the ini, we vary the today density.
  return -(rho_dcdm + rho_dr) / (H0 * H0) + dcdm_->GetOmega0();
}

// ── Factory ───────────────────────────────────────────────────────────────────

std::vector<Named> DCDM_DR_Species::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;

  // Existence detection: dcdm_dr exists iff the budget says so (parser block in
  // ReadCoupledOmegaBudget filled .dcdmdr from Omega_dcdmdr/omega_dcdmdr) OR a
  // shooter target (Omega_ini_dcdm/omega_ini_dcdm) is present in pfc.
  double omega0_dcdmdr = ctx.omega_budget ? ctx.omega_budget->dcdmdr.value_or(0.) : 0.;
  // Omega_ini_dcdm: direct (Omega_ini_dcdm) XOR rescaled (omega_ini_dcdm = Omega*h^2).
  const auto Omega_ini = ctx.pfc->get<double>("Omega_ini_dcdm");
  const auto omega_ini = ctx.pfc->get<double>("omega_ini_dcdm");
  if (omega0_dcdmdr == 0. && !Omega_ini && !omega_ini) {
    return result;
  }
  class_test_severe(Omega_ini && omega_ini,
                    "In input file, you can only enter one of Omega_ini_dcdm or omega_ini_dcdm, "
                    "choose one");
  const double h2       = ctx.pba->h * ctx.pba->h;
  double Omega_ini_dcdm = omega_ini ? *omega_ini / h2 : Omega_ini.value_or(0.);

  // Gamma_dcdm is read in km/(s·Mpc) and converted to Mpc^-1 (same as the
  // original input_module code path).  Default 0 keeps the legacy semantics.
  const double Gamma_dcdm = ctx.pfc->get_or("Gamma_dcdm", 0.) * (1.e3 / _c_);

  // Detect guess-driven construction: target key present but the unknown absent, in either of
  // its spellings. Mapping: Omega_dcdmdr/omega_dcdmdr -> unknown Omega_ini_dcdm
  //                         Omega_ini_dcdm/omega_ini_dcdm -> unknown Omega_dcdmdr
  // A shooting build carries the user's target and DoShooting's trial unknown. Seen in only one
  // spelling, the trial unknown read as a second target when the user had written the other:
  // with omega_ini_dcdm, the trial omega_dcdmdr replaced the initial density by a guess from
  // itself, so the shooting diverged (rho_crit < 0); with omega_dcdmdr, the trial Omega_ini_dcdm
  // replaced today's density, and the budget did not close (H(z = 0) up to 0.7% below H0).
  struct TargetSpec {
    const char* target_name;
    const char* unknown_param;
    const char* unknown_alias;
  };
  static constexpr TargetSpec kTargets[] = {
      {"Omega_dcdmdr", "Omega_ini_dcdm", "omega_ini_dcdm"},
      {"omega_dcdmdr", "Omega_ini_dcdm", "omega_ini_dcdm"},
      {"Omega_ini_dcdm", "Omega_dcdmdr", "omega_dcdmdr"},
      {"omega_ini_dcdm", "omega_dcdmdr", "Omega_dcdmdr"},
  };

  std::optional<ShootingTarget> shooting_target;
  for (const auto& ts : kTargets) {
    const auto target          = ctx.pfc->get<double>(ts.target_name);
    const bool unknown_present = ctx.pfc->get<double>(ts.unknown_param).has_value() ||
                                 ctx.pfc->get<double>(ts.unknown_alias).has_value();
    if (!target || unknown_present) {
      continue;
    }
    shooting_target = {ts.target_name, ts.unknown_param, *target};

    // A temporary composite computes the shooting guess. The final composite is built below
    // with the post-mutation omega0_dcdmdr / Omega_ini_dcdm.
    DCDM_DR_Species discovery(ctx.pba, ctx.bgm, omega0_dcdmdr, Gamma_dcdm, Omega_ini_dcdm);
    discovery.shooting_target_ = shooting_target;
    std::vector<double> g;
    std::vector<double> d;
    discovery.ComputeShootingGuess(ctx, g, d);

    // Seed the guess into the UNKNOWN so this (discovery) build is valid.
    // DoShooting later writes the *resolved* unknown back into the fc; the
    // final build then re-parses it from there.
    const std::string_view unknown = ts.unknown_param;
    if (unknown == "Omega_ini_dcdm") {
      Omega_ini_dcdm = g[0];
    }
    else {
      omega0_dcdmdr = (unknown == "omega_dcdmdr") ? g[0] / h2 : g[0];
    }
    break;
  }

  // Construct the final composite with the post-mutation omega0_dcdmdr and
  // Omega_ini_dcdm so the DCDM child stores the correct existence-time values.
  auto composite              = std::make_unique<DCDM_DR_Species>(ctx.pba,
                                                                  ctx.bgm,
                                                                  omega0_dcdmdr,
                                                                  Gamma_dcdm,
                                                                  Omega_ini_dcdm);
  composite->shooting_target_ = shooting_target;

  result.push_back({"DCDM_DR", std::move(composite)});
  return result;
}
