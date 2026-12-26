#include "dncdm_species.h"

#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

#include "arrays.h"
#include "background_module.h"
#include "errors.h"
#include "perturbations_module.h"
#include "species/species_input.h"

namespace {

constexpr const char* kLegacyDecayDrKeys[] = {
    "N_ncdm_decay_dr",
    "m_ncdm_decay_dr",
    "T_ncdm_decay_dr",
    "ksi_ncdm_decay_dr",
    "deg_ncdm_decay_dr",
    "quadrature_strategy_ncdm_decay_dr",
    "N_momentum_bins_ncdm_decay_dr",
    "maximum_q_ncdm_decay_dr",
    "Gamma_ncdm_decay_dr",
    "log10Gamma_ncdm_decay_dr",
    "lifetime_ncdm_decay_dr",
    "log10lifetime_ncdm_decay_dr",
    "Omega_dncdmdr",
    "omega_dncdmdr",
    "Omega_ini_dncdm",
    "omega_ini_dncdm",
    "Neff_ini_dncdm",
};

void RejectLegacyDecayDrKeys(FileContent& pfc) {
  for (const char* key : kLegacyDecayDrKeys) {
    class_test_severe(pfc.get<std::string>(key).has_value(),
                      "'%s' is no longer supported. Use dot-syntax: '<instance>.<dot-name> = "
                      "...' with '<instance>.type = ncdm_decay_dr'.",
                      key);
  }
}

void ApplyDncdmInitialClosure(DNCDMSpecies& sp, const SpeciesBuildContext& ctx) {
  const auto& Omega_ini = sp.Omega_ini_pending();
  const auto& Neff_ini  = sp.Neff_ini_pending();
  if (!Omega_ini.has_value() && !Neff_ini.has_value()) {
    return;
  }

  const double a_ini_seed = 1e-14;
  const double a_ini      = sp.GetIni(a_ini_seed, ctx.ncdm_settings->tol_ncdm);
  const double z_ini      = 1.0 / a_ini - 1.0;
  const double H0         = ctx.pba ? ctx.pba->H0 : ctx.ncdm_settings->h * 1.e5 / _c_;

  if (Omega_ini.has_value()) {
    sp.SetDeg_from_Omega_ini(z_ini, H0, *Omega_ini);
  }
  else {
    // Neff_ini → Omega_ini using photon energy density at the same epoch.
    const double Omega0_g        = ctx.pba ? ctx.pba->Omega0_g : 0.;
    const double Omega_ini_value = *Neff_ini * 7. / 8. * std::pow(4. / 11., 4. / 3.) * Omega0_g;
    sp.SetDeg_from_Omega_ini(z_ini, H0, Omega_ini_value);
  }
}

}  // namespace

// ─────────────────────────────────────────────────────────────────────────────
// Constructor
// ─────────────────────────────────────────────────────────────────────────────

DNCDMSpecies::DNCDMSpecies(FileContent* pfc,
                           const std::string& instance_name,
                           const NcdmSettings& settings,
                           const background* pba,
                           const BackgroundModule* bgm)
    : NCDMBaseSpecies(instance_name, EnergyType::Other, pfc, instance_name, settings) {
  bgm_ = bgm;

  SpeciesInput input(pfc, instance_name);
  const int strategy = input.get_or("quadrature_strategy", static_cast<int>(qm_auto));
  if (strategy != qm_auto) {
    if (auto bg_bins = input.get<int>("momenta_bins_bg")) {
      class_test_severe(*bg_bins != q_size(),
                        "species '%s': momenta_bins_bg must match momenta_bins for "
                        "ncdm_decay_dr; its background distribution is evolved on the "
                        "perturbation momentum grid",
                        instance_name.c_str());
    }
  }

  Gamma_ = input.get_decay_rate();

  // The normalisation: at most one of deg, Omega_ini, omega_ini, Neff_ini and Omega_dncdmdr.
  // Bare today-matter Omega/omega is rejected: it leaves the decay radiation out of the
  // flatness budget.
  class_test_severe(
      input.get<double>("Omega").has_value() || input.get<double>("omega").has_value(),
      "species '%s': a decaying species (ncdm_decay_dr) cannot be normalized by today-matter "
      "'Omega'/'omega' (the decay radiation would be left out of the flatness budget). Use "
      "'Omega_ini'/'omega_ini'/'Neff_ini' to pin the initial abundance, or "
      "'Omega_dncdmdr'/'omega_dncdmdr' to pin the combined matter+radiation density today.",
      instance_name.c_str());

  const auto deg           = input.get<double>("deg");
  const auto Omega_ini     = input.get<double>("Omega_ini");
  const auto omega_ini     = input.get<double>("omega_ini");
  const auto Neff_ini      = input.get<double>("Neff_ini");
  const auto Omega_dncdmdr = input.get<double>("Omega_dncdmdr");
  const auto omega_dncdmdr = input.get<double>("omega_dncdmdr");
  const bool has_initial   = Omega_ini || omega_ini || Neff_ini;
  const bool has_combined  = Omega_dncdmdr || omega_dncdmdr;
  class_test_severe(Omega_dncdmdr && omega_dncdmdr,
                    "species '%s': specify exactly one of Omega_dncdmdr, omega_dncdmdr",
                    instance_name.c_str());
  class_test_severe(has_combined && has_initial,
                    "species '%s': Omega_dncdmdr conflicts with Omega_ini/omega_ini/Neff_ini",
                    instance_name.c_str());

  // The budget reserve of the initial and deg modes: a fixed point only the shooter writes
  // (DNCDMSector). It is not an input.
  const bool in_shooting = (pfc != nullptr) && pfc->is_shooting;
  Omega_dncdmdr_reserve_ = input.get<double>("Omega_dncdmdr_reserve");
  class_test_severe(Omega_dncdmdr_reserve_ && !in_shooting,
                    "species '%s': Omega_dncdmdr_reserve is written by the shooter, not an "
                    "input; normalise the sector with deg, Omega_ini/omega_ini/Neff_ini or "
                    "Omega_dncdmdr",
                    instance_name.c_str());

  // Not inside a shooting build: in combined mode the shooter adds deg alongside the user's
  // Omega_dncdmdr.
  const int n_options = static_cast<int>(deg.has_value()) +
                        static_cast<int>(Omega_ini.has_value()) +
                        static_cast<int>(omega_ini.has_value()) +
                        static_cast<int>(Neff_ini.has_value()) + static_cast<int>(has_combined);
  class_test_severe(n_options > 1 && !in_shooting,
                    "species '%s': specify at most one of deg, Omega_ini, omega_ini, Neff_ini, "
                    "Omega_dncdmdr",
                    instance_name.c_str());

  // Combined mode: the requested sector density, which DNCDMSector reserves and shoots deg to.
  if (Omega_dncdmdr) {
    Omega_dncdmdr_pending_ = Omega_dncdmdr;
  }
  else if (omega_dncdmdr) {
    Omega_dncdmdr_pending_ = *omega_dncdmdr / settings.h / settings.h;
  }

  // Initial mode: deg is set by CreateAll's ApplyDncdmInitialClosure (a_ini-driven). In a
  // shooting iteration the reserve above co-occurs with it: the initial key drives deg, the
  // reserve only the closure.
  if (Omega_ini) {
    Omega_ini_pending_ = Omega_ini;
  }
  else if (omega_ini) {
    Omega_ini_pending_ = *omega_ini / settings.h / settings.h;
  }
  else {
    Neff_ini_pending_ = Neff_ini;
  }

  if (deg) {
    // deg wins: used directly (also covers the combined-mode shooting iteration where
    // DoShooting wrote .deg).
    SetDegAndFactor(*deg);
  }
  else if (has_combined && pba != nullptr) {
    // Combined mode: a guess, from the density per unit degeneracy (deg_ is still 1). Without
    // pba (early-construction pass) deg_ stays 1; the shooting then writes <instance>.deg.
    const SpeciesBuildContext guess_ctx{nullptr, pba, nullptr, &settings, nullptr};
    SetDegAndFactor(DegGuessFromOmegaToday(guess_ctx, *Omega_dncdmdr_pending_).first);
  }

  // Compute dq_[i] = w_bg_[i] / f0(q_bg_[i]) (matches existing semantics)
  dq_ = ComputeDq();
}

// ─────────────────────────────────────────────────────────────────────────────
// CreateAll factory
// ─────────────────────────────────────────────────────────────────────────────

std::vector<DNCDMSpecies::Named> DNCDMSpecies::CreateAll(const SpeciesBuildContext& ctx) {
  RejectLegacyDecayDrKeys(*ctx.pfc);

  const auto instances = ctx.pfc->instances_with("type", std::string(kTypeName));

  std::vector<Named> result;
  result.reserve(instances.size());
  for (const auto& name : instances) {
    (void) ctx.pfc->get<std::string>(name + ".type");  // mark consumed

    auto sp = std::make_unique<DNCDMSpecies>(ctx.pfc, name, *ctx.ncdm_settings, ctx.pba, ctx.bgm);
    ApplyDncdmInitialClosure(*sp, ctx);
    result.push_back({name, std::move(sp)});
  }
  return result;
}

// ─────────────────────────────────────────────────────────────────────────────
// DegGuessFromOmegaToday — initial-guess helper for Omega_dncdmdr shooting
// ─────────────────────────────────────────────────────────────────────────────

std::pair<double, double> DNCDMSpecies::DegGuessFromOmegaToday(const SpeciesBuildContext& ctx,
                                                               double Omega_target) const {
  const background& ba = *ctx.pba;
  if (Gamma() / ba.H0 <= 1.0) {
    // Barely decayed today: the target is the stable parent's density today, which is linear
    // in deg. (Scaling it by the radiation-era density instead overshot deg by ~m/T.)
    const double today_deg1 = BackgroundDensityOverH0Sq(1., ba.H0) / GetDeg();
    const double guess      = (today_deg1 > 0.) ? Omega_target / today_deg1 : 0.;
    return {guess, (Omega_target != 0.) ? guess / Omega_target : 0.};
  }

  // a_ini: earliest scale factor at which the NCDM distribution is non-relativistic enough
  // to integrate numerically.  Mirror input_module.cpp:3764-3769.
  double a_ini         = ctx.ppr ? ctx.ppr->a_ini_over_a_today_default : 1e-14;
  const double tol_ini = ctx.ppr ? ctx.ppr->tol_ncdm_initial_w : ctx.ncdm_settings->tol_ncdm;
  a_ini                = GetIni(a_ini, tol_ini);
  const double z_ini   = 1.0 / a_ini - 1.0;

  double rho_actual;
  ComputeMomenta(z_ini, nullptr, &rho_actual, nullptr, nullptr, nullptr);

  // rho per unit degeneracy at a_ini, converted to Omega units scaled to a_ini.
  const double rho_deg1   = (GetDeg() > 0.) ? rho_actual / GetDeg() : 0.;
  const double Omega_deg1 = rho_deg1 * std::pow(a_ini, 4.0) / (ba.H0 * ba.H0);

  // Approximately fully decayed today: compute correction factor.
  const double a_nr = 3.15 / GetMass();
  /* The early radiation, summed as the background's initial conditions sum it. */
  double Omega0_rad = ba.Omega0_g;
  if (ctx.all_species) {
    for (const auto& sp : *ctx.all_species) {
      Omega0_rad += sp->GetRadiationOmega0();
    }
  }
  const double k_rad        = std::sqrt(2.0 * ba.H0 * std::sqrt(Omega0_rad));
  const double t_nr         = std::pow(a_nr / k_rad, 2.0);
  const double x            = Gamma() * t_nr;
  const double experfcsqrtx = (x < 20.) ? std::exp(x) * std::erfc(std::sqrt(x))
                                        : 1.0 / std::sqrt(x * _PI_);
  const double Omega_ini    = std::sqrt(2.0) * a_nr * std::sqrt(Gamma()) * Omega_target / k_rad /
                              (2.0 * std::sqrt(x) + std::sqrt(_PI_) * experfcsqrtx);

  const double guess = (Omega_deg1 > 0.) ? Omega_ini / Omega_deg1 : 0.;
  const double dxdy  = (Omega_target != 0.) ? guess / Omega_target : 0.;
  return {guess, dxdy};
}

// ── Background ─────────────────────────────────────────────────────────────

void DNCDMSpecies::RegisterBackgroundIndices(int& index_bg) {
  NCDMBaseSpecies::RegisterBackgroundIndices(index_bg);

  index_bg_lnf_decay_dr1_   = index_bg;
  index_bg                 += q_size();
  index_bg_dlnfdlnq_decay_  = index_bg;
  index_bg                 += q_size();
  index_bg_dlnfdlnq_sep_    = index_bg;
  index_bg                 += q_size();
  if (publishes_rate_) {
    index_bg_dfdtau_  = index_bg;
    index_bg         += q_size();
  }
}

void DNCDMSpecies::RegisterIntegrationIndices(int& index_bi) {
  if (collision_owned_) {
    // Single f-per-bin variable; the ln f + separate-dlnfdlnq pair is dropped.
    index_bi_f_parent_  = index_bi;
    index_bi           += q_size();
    return;
  }
  index_bi_lnf_decay_dr1_            = index_bi;
  index_bi                          += q_size();
  index_bi_dlnfdlnq_separate_decay_  = index_bi;
  index_bi                          += q_size();
}

void DNCDMSpecies::SetBackgroundInitialConditions(const BackgroundICContext& ctx) {
  double* pvecback_integration = ctx.pvecback_integration;
  if (collision_owned_) {
    // Seed f = w_/dq_ directly (the ln f + separate-dlnfdlnq seeds are dropped),
    // in the integrator's rescaled units (see kFScale).
    for (int index_q = 0; index_q < q_size(); index_q++) {
      pvecback_integration[index_bi_f_parent_ + index_q] = kFScale * w_[index_q] / dq_[index_q];
    }
    return;
  }
  for (int index_q = 0; index_q < q_size(); index_q++) {
    double q  = q_[index_q];
    double f0 = w_[index_q] / dq_[index_q];

    pvecback_integration[index_bi_lnf_decay_dr1_ + index_q] = std::log(f0);
    pvecback_integration[index_bi_dlnfdlnq_separate_decay_ + index_q] =
        -q * std::exp(q) / (std::exp(q) + 1);  // Fermi-Dirac
  }
}

void DNCDMSpecies::ComputeBackground(double a, const double* pvecback_B, double* pvecback) {
  const int q_sz = q_size();

  if (collision_owned_) {
    // Read f from the single f-variable, floor it, take ln f and spline it vs
    // ln q for dlnf/dlnq — publishing the SAME background columns the decay-only
    // path fills, so the perturbation surface is unchanged. The separate-dlnfdlnq
    // column has no integration variable here, so it is written 0.
    std::vector<double> lnf_dlnf(2 * q_sz);
    std::vector<double> ddlnf(q_sz);
    std::vector<double> lnq(q_sz);
    for (int i = 0; i < q_sz; i++) {
      // Back to physical units here, once: everything downstream of this line --
      // the published ln f column, w_bg_, and every moment built from them -- is in
      // ordinary occupation units and needs no knowledge of kFScale.
      const double f_raw = pvecback_B[index_bi_f_parent_ + i] / kFScale;
      // SOFT floor, max(f,0) + eps rather than max(f, eps).
      //
      // The soft part: a hard floor is a kink, and this column is cubic-splined in
      // tau by the perturbation module, so a solution that reaches the floor and
      // later climbs off it puts a STEP in the spline's input -- a step measured in
      // DECADES (a f = 1e-100 -> 1e-16 recovery is a jump of 193 in ln f), and the
      // ringing that follows is what turned P(k) into NaN before db149ad3. f + eps
      // is monotone and smooth, asymptotes to the same ln(eps) plateau, and agrees
      // with ln f to a part in 1e59 anywhere this species carries energy.
      //
      // The max(f,0): f + eps ALONE is not positivity-safe. max(f, eps) was, and
      // dropping it was a regression -- at Gamma=1e9 the integrator drives f
      // negative by more than eps in some bins and log() then returns NaN (353 of
      // them in the published parent columns). Clamping the negative excursion to
      // zero keeps the plateau and the smoothness while making the logarithm total.
      // Note the old hard floor did not FIX those excursions, it hid them.
      const double f = std::max(f_raw, 0.) + kFParentFloor;
      if (f_raw < 0. && bgm_ != nullptr && bgm_->StoringBackgroundTable() && !negative_f_rows_) {
        negative_f_rows_ = true;
        fprintf(stderr,
                "WARNING: species '%s': the decaying parent's occupation went NEGATIVE on a "
                "stored background row (bin %d, a=%g, f=%g). It is clamped to zero so the "
                "published ln f stays finite, but a negative occupation is unphysical and the "
                "background is not to be trusted where it happens.\n",
                name().c_str(),
                i,
                a,
                f_raw);
      }
      // Only the floor BINDING on a STORED row matters. Trial states dip below it
      // and are then thrown away, so testing them reports a configuration as broken
      // when the accepted solution stayed 75 decades clear of the floor.
      if (bgm_ != nullptr && bgm_->StoringBackgroundTable()) {
        if (f_raw < kFParentFloor) {
          floor_touched_ = true;
        }
        else if (floor_touched_ && !floor_left_) {
          floor_left_ = true;
          fprintf(stderr,
                  "WARNING: species '%s': the decaying parent's occupation went below "
                  "kFParentFloor (%g) on stored rows and was then repopulated by inverse "
                  "decays (bin %d, a=%g). The published ln f column is pinned at the floor "
                  "over that stretch, so the recovery's amplitude is set by the floor rather "
                  "than by the solution. The floor is too high for this configuration.\n",
                  name().c_str(),
                  kFParentFloor,
                  i,
                  a);
        }
      }
      lnf_dlnf[i] = std::log(f);
      lnq[i]      = std::log(q_[i]);
      w_bg_[i]    = f * dq_[i];
    }
    array_spline_table_lines(lnq.data(),
                             q_sz,
                             lnf_dlnf.data(),
                             1,
                             ddlnf.data(),
                             _SPLINE_EST_DERIV_);
    array_derive_spline(lnq.data(), q_sz, lnf_dlnf.data(), ddlnf.data(), 1, 0, q_sz);
    for (int i = 0; i < q_sz; i++) {
      pvecback[index_bg_lnf_decay_dr1_ + i]  = lnf_dlnf[i];
      pvecback[index_bg_dlnfdlnq_decay_ + i] = lnf_dlnf[q_sz + i];
      pvecback[index_bg_dlnfdlnq_sep_ + i]   = 0.;
    }
    NCDMBaseSpecies::ComputeBackground(a, pvecback_B, pvecback);
    return;
  }

  std::vector<double> lnf_dlnf_array(2 * q_sz);
  std::vector<double> ddlnf_array(q_sz);
  std::vector<double> lnq(q_sz);

  // ln f is the integration variable, and it stays finite and smooth however far
  // the parent decays: the loss term is d ln f / d tau = -a^2 M Gamma / epsilon,
  // whose integral is ~ -Gamma * t in the non-relativistic regime, i.e. -1.4e6 by
  // today at Gamma = 1e8 (km/s/Mpc) -- large, but nowhere near the range of a
  // double, and analytic in q. So there is nothing to guard against here:
  //   * the spline of ln f vs ln q is well posed at any magnitude (only the
  //     DIFFERENCES across bins enter d ln f / d ln q, and they stay O(1..1e4));
  //   * w_bg_ = exp(ln f) * dq underflowing to exactly 0 is the CORRECT statement
  //     that the parent has decayed away -- rho, p and n then vanish, the composite
  //     stops sourcing decay radiation, and every consumer of a vanishing parent
  //     density is already guarded (StressEnergy/FillSources test rho > 0, and the
  //     perturbation moments divide out the exp(lnN) rescaling from
  //     GetRescalingFactor precisely so that delta = delta rho / rho survives it).
  //
  // This replaces a `ln f <= -460 (in ANY bin) => substitute the pristine
  // Fermi-Dirac f0 in EVERY bin` fallback inherited from the C implementation.
  // That fallback was the reason the integrated (dr_representation = integrated)
  // path was unusable above Gamma ~ 3e4 (the Gamma at which Gamma*t_0 first
  // reaches 460, i.e. 460*c/(1000*t_0) in the km/s/Mpc input units): it
  // RESURRECTED an already extinct parent at its full undecayed density, and the
  // composite's decay source a*Gamma*M*n then went on injecting decay radiation
  // for the rest of the run. Measured at Gamma = 1e5, m = 0.3 eV:
  //   * evolver = ndf15 (the default): no error is raised at all. The parent
  //     climbs back from rho/rho_tot = 1e-20 to 4e-2 at a = 0.48 and the decay
  //     radiation reaches 94% of the universe; the age comes out 5.5 Gyr instead
  //     of 13.85 and P(k) is wrong by a factor 29 (482 at Gamma = 1e6). Silent.
  //   * evolver = rkdp45: the same discontinuity throws the explicit stepper,
  //     rho_dr overshoots to -4.6e-6 and the run aborts on rho_crit <= 0.
  // It also left index_bg_dlnfdlnq_sep_ unwritten, publishing a stale row.
  for (int i = 0; i < q_sz; i++) {
    lnf_dlnf_array[i] = pvecback_B[index_bi_lnf_decay_dr1_ + i];
    lnq[i]            = std::log(q_[i]);
  }
  array_spline_table_lines(lnq.data(),
                           q_sz,
                           lnf_dlnf_array.data(),
                           1,
                           ddlnf_array.data(),
                           _SPLINE_EST_DERIV_);
  array_derive_spline(lnq.data(), q_sz, lnf_dlnf_array.data(), ddlnf_array.data(), 1, 0, q_sz);
  for (int i = 0; i < q_sz; i++) {
    pvecback[index_bg_lnf_decay_dr1_ + i]  = lnf_dlnf_array[i];
    pvecback[index_bg_dlnfdlnq_decay_ + i] = lnf_dlnf_array[q_sz + i];
    pvecback[index_bg_dlnfdlnq_sep_ + i]   = pvecback_B[index_bi_dlnfdlnq_separate_decay_ + i];
    w_bg_[i]                               = std::exp(lnf_dlnf_array[i]) * dq_[i];
  }
  NCDMBaseSpecies::ComputeBackground(a, pvecback_B, pvecback);
}

void DNCDMSpecies::BackgroundDerivs(double /*tau*/,
                                    const double* /*y*/,
                                    double* dy,
                                    const double* pvecback) {
  if (collision_owned_) {
    return;  // the composite assigns dy[index_bi_f_parent_+i] from the kernel
  }
  const double a      = pvecback[bgm_->index_bg_a_];
  const double M_ncdm = M_;
  const double Gamma  = Gamma_;
  for (int i = 0; i < q_size(); ++i) {
    const double q                            = q_[i];
    const double epsilon                      = std::sqrt(q * q + a * a * M_ncdm * M_ncdm);
    dy[index_bi_lnf_decay_dr1_ + i]           = -a * a * M_ncdm * Gamma / epsilon;
    dy[index_bi_dlnfdlnq_separate_decay_ + i] = a * a * M_ncdm * Gamma * q * q /
                                                std::pow(epsilon, 3);
  }
}

// ── Background column output ───────────────────────────────────────────────

void DNCDMSpecies::AddBackgroundOutput(OutputTable& row, const double* pvecback) const {
  const std::string& nm = name();
  row.Set("(.)number_" + nm, pvecback[bg_number_index()]);
  row.Set("(.)rho_" + nm, Rho(pvecback));
  row.Set("(.)p_" + nm, P(pvecback));
  const int bg_lnf_idx          = bg_lnf_index();
  const int bg_dlnfdlnq_idx     = bg_dlnfdlnq_index();
  const int bg_dlnfdlnq_sep_idx = bg_dlnfdlnq_sep_index();
  for (int i = 0; i < q_size(); i++) {
    const std::string suffix = "_" + nm + "[" + std::to_string(i) + "]";
    row.Set("lnf" + suffix, pvecback[bg_lnf_idx + i]);
    row.Set("dlnfdlnq" + suffix, pvecback[bg_dlnfdlnq_idx + i]);
    row.Set("dlnfdlnq_separate" + suffix, pvecback[bg_dlnfdlnq_sep_idx + i]);
  }
}

// ── Perturbations ──────────────────────────────────────────────────────────

void DNCDMSpecies::PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                                 double /*tau*/,
                                 const double* y,
                                 double* dy,
                                 const perturb_parameters_and_workspace& ppaw) const {
  const auto& layout = static_cast<const NCDMBaseSpecies::PerturbLayout&>(base);
  if (layout.q_size <= 0 || layout.index_per_q.empty()) {
    return;
  }

  const perturb_workspace* ppw    = ppaw.ppw;
  const PerturbScalarContext& ctx = ppw->scalar_ctx;
  const double* s_l               = ppw->s_l.data();
  const double k                  = ctx.k;
  const double a2                 = ctx.a2;
  const double metric_continuity  = ctx.metric_continuity;
  const double metric_euler       = ctx.metric_euler;
  const double metric_shear       = ctx.metric_shear;
  const double cotKgen            = ctx.cotKgen;

  const double* pvecback = ppw->pvecback.data();
  const double M_ncdm    = M_;
  const int lmax         = layout.l_max;

  // Metric driver. The two representations differ ONLY in this one quantity:
  //   Psi-space (decay-only): the dimensionless d ln f-bar / d ln q, from pvecback.
  //   F-space (collision-owned): the SAME hierarchy multiplied through by f-bar, so
  //   the driver becomes d f-bar / d ln q = f-bar * d ln f-bar / d ln q while the
  //   streaming terms keep their form (f-bar*(qk/eps)Psi_{l+-1} = (qk/eps)F_{l+-1}).
  //   Reconstructing that product is safe for the parent -- unlike the daughters,
  //   whose f-bar sits on a positivity floor where d ln f-bar / d ln q is
  //   meaningless -- because the parent integrates its occupation directly and its
  //   published ln f is monotone.
  // Two loops rather than a branch inside one: the decay-only body must stay
  // exactly the instruction sequence it has always been (a branch in there moves
  // P(k) in the last digit under -ffast-math), and a shared scratch buffer would be
  // a data race, since perturb_derivs runs concurrently across k-modes.
  //
  // The cut of a grid that stops at q_max (dlnf0_dlnq_cut_, nonzero for qm_trapz) is a
  // driver on the last bin only, added after either loop so that neither body changes.
  //
  // The drivers are normalised as NCDMSpecies normalises them (ncdm_driver_normalisation):
  // their q-sum must be -3 (rho+p), which the spline of ln f on a coarse grid misses (#497).
  // The parent's background and perturbations share one grid, so both sums are taken over
  // it with the occupation of this a from pvecback (w_bg_ is rewritten by every
  // background call and is not this a's).
  double driver_norm = 1.;
  if (normalise_drivers_) {
    double driver_sum = 0.;
    double bg_sum     = 0.;
    for (int iq = 0; iq < layout.q_size; ++iq) {
      const double q    = q_[iq];
      const double eps  = std::sqrt(q * q + a2 * M_ncdm * M_ncdm);
      const double w    = dq_[iq] * std::exp(pvecback[index_bg_lnf_decay_dr1_ + iq]);
      driver_sum       += w * q * q * eps * GetDlnf0Dlnq(iq, pvecback);
      bg_sum           += w * q * q * (eps + q * q / (3. * eps));
    }
    if (driver_sum != 0.) {
      driver_norm = -3. * bg_sum / driver_sum;
    }
  }
  const double driver_continuity = metric_continuity * driver_norm;
  const double driver_euler      = metric_euler * driver_norm;
  const double driver_shear      = metric_shear * driver_norm;
  const auto add_cut_driver      = [&](double scale) {
    const int iq          = layout.q_size - 1;
    const double q        = q_[iq];
    const double epsilon  = std::sqrt(q * q + a2 * M_ncdm * M_ncdm);
    const double cut      = dlnf0_dlnq_cut_ * scale;
    const int idx         = layout.index_per_q[iq];
    dy[idx]              += driver_continuity * cut / 3.;
    dy[idx + 1]          -= epsilon * driver_euler / (3. * q * k) * cut;
    dy[idx + 2]          -= s_l[2] * driver_shear * 2. / 15. * cut;
  };
  if (collision_owned_) {
    for (int iq = 0; iq < layout.q_size; ++iq) {
      const double q          = q_[iq];
      const double dlnf0_dlnq = pvecback[index_bg_dlnfdlnq_decay_ + iq] *
                                std::exp(pvecback[index_bg_lnf_decay_dr1_ + iq]);

      const double epsilon        = std::sqrt(q * q + a2 * M_ncdm * M_ncdm);
      const double qk_div_epsilon = k * q / epsilon;
      const int idx               = layout.index_per_q[iq];

      dy[idx]     = -qk_div_epsilon * y[idx + 1] + driver_continuity * dlnf0_dlnq / 3.;
      dy[idx + 1] = qk_div_epsilon / 3. * (y[idx] - 2. * s_l[2] * y[idx + 2]) -
                    epsilon * driver_euler / (3. * q * k) * dlnf0_dlnq;
      dy[idx + 2] = qk_div_epsilon / 5. * (2. * s_l[2] * y[idx + 1] - 3. * s_l[3] * y[idx + 3]) -
                    s_l[2] * driver_shear * 2. / 15. * dlnf0_dlnq;
      ppw->streaming.Derivs(qk_div_epsilon, 3, lmax, y + idx, dy + idx);
      dy[idx + lmax] = qk_div_epsilon * s_l[lmax] * y[idx + lmax - 1] -
                       (1. + lmax) * k * cotKgen * y[idx + lmax];
    }
    if (dlnf0_dlnq_cut_ != 0.) {
      add_cut_driver(std::exp(pvecback[index_bg_lnf_decay_dr1_ + layout.q_size - 1]));
    }
    if (index_bg_dfdtau_ >= 0) {
      // Newtonian gauge: the collisions run on proper time, dt = a (1 + psi) dtau.
      const double psi = metric_euler / (k * k);
      for (int iq = 0; iq < layout.q_size; ++iq) {
        dy[layout.index_per_q[iq]] += psi * pvecback[index_bg_dfdtau_ + iq];
      }
    }
    return;
  }

  for (int iq = 0; iq < layout.q_size; ++iq) {
    const double q    = q_[iq];
    double dlnf0_dlnq = pvecback[index_bg_dlnfdlnq_decay_ + iq];

    const double epsilon        = std::sqrt(q * q + a2 * M_ncdm * M_ncdm);
    const double qk_div_epsilon = k * q / epsilon;
    const int idx               = layout.index_per_q[iq];

    dy[idx]     = -qk_div_epsilon * y[idx + 1] + driver_continuity * dlnf0_dlnq / 3.;
    dy[idx + 1] = qk_div_epsilon / 3. * (y[idx] - 2. * s_l[2] * y[idx + 2]) -
                  epsilon * driver_euler / (3. * q * k) * dlnf0_dlnq;
    dy[idx + 2] = qk_div_epsilon / 5. * (2. * s_l[2] * y[idx + 1] - 3. * s_l[3] * y[idx + 3]) -
                  s_l[2] * driver_shear * 2. / 15. * dlnf0_dlnq;
    ppw->streaming.Derivs(qk_div_epsilon, 3, lmax, y + idx, dy + idx);
    dy[idx + lmax] = qk_div_epsilon * s_l[lmax] * y[idx + lmax - 1] -
                     (1. + lmax) * k * cotKgen * y[idx + lmax];
  }
  if (dlnf0_dlnq_cut_ != 0.) {
    add_cut_driver(1.);
  }

  // Newtonian gauge: the decay runs on the parent's proper time, dt = a(1+psi) dtau,
  // so the loss term -a^2 M Gamma/eps * f-bar picks up a factor (1+psi). The
  // background part cancels against f-bar' in Psi = delta f / f-bar; what is left is
  // the lapse term below (cf. DCDMSpecies: delta' -= a Gamma psi, its eps = aM limit).
  // metric_euler = k^2 psi in Newtonian gauge and exactly 0 in synchronous gauge.
  // Kept as its own loop, after the decay-only body, so the synchronous-gauge
  // instruction sequence above is untouched (see the comment on the two loops).
  if (ppaw.perturbations_module->GetPerturbs()->gauge == possible_gauges::newtonian) {
    const double psi = metric_euler / (k * k);
    for (int iq = 0; iq < layout.q_size; ++iq) {
      const double q              = q_[iq];
      const double epsilon        = std::sqrt(q * q + a2 * M_ncdm * M_ncdm);
      dy[layout.index_per_q[iq]] -= a2 * M_ncdm * Gamma_ / epsilon * psi;
    }
  }
}

void DNCDMSpecies::PerturbSynchronousToNewtonian(const BaseSpecies::PerturbLayout& base,
                                                 double* y,
                                                 const PerturbIcContext& ctx) {
  if (!collision_owned_) {
    NCDMBaseSpecies::PerturbSynchronousToNewtonian(base, y, ctx);
    return;
  }
  const auto& layout     = static_cast<const NCDMBaseSpecies::PerturbLayout&>(base);
  const double* pvecback = ctx.ppw->pvecback.data();
  for (int iq = 0; iq < layout.q_size; ++iq) {
    const double q       = q_[iq];
    const double epsilon = std::sqrt(q * q + ctx.a * ctx.a * M_ * M_);
    const double g  = GetDlnf0Dlnq(iq, pvecback) * std::exp(pvecback[index_bg_lnf_decay_dr1_ + iq]);
    const int idx   = layout.index_per_q[iq];
    y[idx]         += ctx.alpha * (pvecback[index_bg_dfdtau_ + iq] + ctx.a_prime_over_a * g);
    y[idx + 1]     -= epsilon * ctx.k * ctx.alpha / (3. * q) * g;
  }
}

void DNCDMSpecies::ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                                          double* y,
                                          const PerturbIcContext& ctx) {
  const auto& layout = static_cast<const NCDMBaseSpecies::PerturbLayout&>(base);
  if (layout.q_size <= 0 || layout.index_per_q.empty()) {
    return;
  }

  const double* pvecback = ctx.ppw->pvecback.data();
  for (int index_q = 0; index_q < layout.q_size; ++index_q) {
    const double q       = q_[index_q];
    const double epsilon = std::sqrt(q * q + ctx.a * ctx.a * M_ * M_);
    // F-space seeds F = f̄·Ψ_adiabatic, i.e. the same expressions with ∂ln f̄/∂ln q
    // swapped for ∂f̄/∂ln q (see PerturbDerivs). An already-empty bin then seeds
    // F = 0 by itself — the right statement, and one Ψ-space cannot make.
    const double dlnf0_dlnq = collision_owned_
                                  ? GetDlnf0Dlnq(index_q, pvecback) *
                                        std::exp(pvecback[index_bg_lnf_decay_dr1_ + index_q])
                                  : GetDlnf0Dlnq(index_q, pvecback);
    SeedMassless(q,
                 epsilon,
                 dlnf0_dlnq,
                 ctx.delta_ur,
                 ctx.theta_ur,
                 ctx,
                 y + layout.index_per_q[index_q]);
  }
}

double DNCDMSpecies::PPrime(double a,
                            double H,
                            const double* pvecback_B,
                            const double* pvecback) const {
  double sum = 0.;
  if (index_bg_dfdtau_ >= 0 || !collision_owned_) {
    for (int iq = 0; iq < static_cast<int>(q_.size()); ++iq) {
      const double q2      = q_[iq] * q_[iq];
      const double epsilon = std::sqrt(q2 + a * a * M_ * M_);
      // decays alone: d ln f/dtau = -a^2 M Gamma/eps (BackgroundDerivs)
      const double df  = (index_bg_dfdtau_ >= 0)
                             ? pvecback[index_bg_dfdtau_ + iq]
                             : -a * a * M_ * Gamma_ / epsilon *
                                   std::exp(pvecback[index_bg_lnf_decay_dr1_ + iq]);
      sum             += dq_[iq] * q2 * q2 / epsilon * df;
    }
  }
  return NCDMBaseSpecies::PPrime(a, H, pvecback_B, pvecback) +
         factor_ / (3. * std::pow(a, 4)) * sum;
}

// Fused stress-energy: avoids calling RescaledPerturbations three times.
// DeltaRho/RhoPlusPTheta/RhoPlusPShear share one RescaledPerturbations call;
// DeltaP uses its own loop (different weights: exp(lnf)*dq vs rescaled),
// matching the original per-term expressions and operand order exactly.
BaseSpecies::StressEnergyContribution DNCDMSpecies::StressEnergy(
    const BaseSpecies::PerturbLayout& base,
    const perturb_vector* /*pv*/,
    const double* y,
    const double* pvecback,
    const perturb_workspace* ppw) const {
  const auto& layout = static_cast<const NCDMBaseSpecies::PerturbLayout&>(base);
  StressEnergyContribution se;
  se.rho = pvecback[index_bg_rho_];
  se.p   = pvecback[index_bg_p_];
  if (layout.q_size <= 0 || layout.index_per_q.empty()) {
    return se;
  }

  // DeltaRho, RhoPlusPTheta, RhoPlusPShear via RescaledPerturbations (one call),
  // contracting the y we were HANDED. It used to read ppw->pv->y, which is the
  // evolver's committed state, not the trial vector the RHS is being evaluated at:
  // the Einstein equations then saw a stale parent (and the numerical Jacobian saw
  // no parent->metric coupling at all). The potentials came out roughly right but
  // their time derivatives did not, which put a ~10% error into the low-l ISW (#136).
  const double a      = ppw->scalar_ctx.a;
  const double k      = ppw->scalar_ctx.k;
  auto [d, t, s]      = RescaledPerturbations(layout, a, k, y, ppw);
  se.delta_rho        = Rho(pvecback) * d;
  se.rho_plus_p_theta = (Rho(pvecback) + P(pvecback)) * t;
  se.rho_plus_p_shear = (Rho(pvecback) + P(pvecback)) * s;

  // The parent loses its rest-mass density: rho' = -3aH(rho+p) - a Gamma M n (the composite's
  // BackgroundDerivs hands a Gamma M n to the daughters).
  if (index_bg_dfdtau_ >= 0) {
    double sum = 0.;
    for (int iq = 0; iq < layout.q_size; ++iq) {
      const double q2 = q_[iq] * q_[iq];
      sum += dq_[iq] * q2 * std::sqrt(q2 + a * a * M_ * M_) * pvecback[index_bg_dfdtau_ + iq];
    }
    se.rho_prime_excess = factor_ / std::pow(a, 4) * sum;
  }
  else if (!collision_owned_) {
    se.rho_prime_excess = -a * Gamma_ * GetMass() * pvecback[bg_number_index()];
  }

  // DeltaP: independent loop with exp(lnf)*dq weights (matches DeltaP method).
  // Both representations integrate the same δf; only where it comes from differs
  // (f̄·Ψ in Ψ-space, the state variable itself in F-space), so the F-space weight
  // simply drops the exp(lnf). Split into two loops rather than branching inside
  // one: the decay-only body must stay exactly the instruction sequence it was.
  double delta_p_ncdm = 0.0;
  if (collision_owned_) {
    for (int iq = 0; iq < layout.q_size; ++iq) {
      const double q        = q_[iq];
      const double epsilon  = std::sqrt(q * q + std::pow(M_ * a, 2));
      delta_p_ncdm         += q * q * q * q / epsilon * dq_[iq] * y[layout.index_per_q[iq]];
    }
  }
  else {
    for (int iq = 0; iq < layout.q_size; ++iq) {
      double w0             = std::exp(pvecback[index_bg_lnf_decay_dr1_ + iq]) * dq_[iq];
      const double q        = q_[iq];
      const double epsilon  = std::sqrt(q * q + std::pow(M_ * a, 2));
      delta_p_ncdm         += q * q * q * q / epsilon * w0 * y[layout.index_per_q[iq]];
    }
  }
  const double fac = factor_ * std::pow(1. / a, 4);
  se.delta_p       = delta_p_ncdm * fac / 3.;

  return se;
}

void DNCDMSpecies::AddTransferOutput(OutputTable& row,
                                     const double* tk,
                                     const PerturbationsModule& mod,
                                     file_format fmt,
                                     BaseSpecies::TransferColumnSection section) const {
  if (fmt != file_format::class_format) {
    return;
  }
  const perturbs* ppt = mod.GetPerturbs();
  if (section != TransferColumnSection::velocity && ppt->has_density_transfers) {
    if (index_tp_delta_ >= 0) {
      row.Set("d_ncdm_" + name(), tk[index_tp_delta_]);
    }
  }
  if (section != TransferColumnSection::density && ppt->has_velocity_transfers) {
    if (index_tp_theta_ >= 0) {
      row.Set("t_ncdm_" + name(), tk[index_tp_theta_]);
    }
  }
}

std::tuple<double, double, double> DNCDMSpecies::RescaledPerturbations(
    const NCDMBaseSpecies::PerturbLayout& layout,
    double a,
    double k,
    const double* y,
    const perturb_workspace* ppw) const {
  double rho_scaled              = 0.;
  double rho_plus_p_scaled       = 0.;
  double rho_delta_scaled        = 0.;
  double rho_plus_p_theta_scaled = 0.;
  double rho_plus_p_shear_scaled = 0.;

  const double* lnf_array = ppw->pvecback.data() + bg_lnf_index();

  if (collision_owned_) {
    // F-space. Same moments, but the state variable already IS δf, so the
    // perturbation weight loses its exp(lnf) and keeps only the rescaling.
    //
    // That rescaling exists so a f̄ which has decayed below the underflow threshold
    // still yields a meaningful δ = δρ/ρ: both sums carry exp(lnN) and it cancels in
    // the ratio. In Ψ-space it only ever appears as exp(lnN + lnf) and is bounded by
    // construction; here the numerator needs the bare exp(lnN), which would overflow
    // once f̄_max drops below ~e^-309. Clamp it — the factor is common to both sums,
    // so capping costs headroom at the small end and nothing else, and 700 still
    // leaves the peak bin ~e^400 of room.
    const double lnN = std::min(GetRescalingFactor(lnf_array), 700.);
    const double eN  = std::exp(lnN);
    for (int index_q = 0; index_q < q_size(); index_q++) {
      const int index_pt   = layout.index_per_q[index_q];
      const double dq_val  = dq()[index_q];
      const double lnf     = lnf_array[index_q];
      const double q       = q_[index_q];
      const double q2      = q * q;
      const double epsilon = std::sqrt(q2 + a * a * M_ * M_);

      rho_scaled              += dq_val * q2 * epsilon * std::exp(lnN + lnf);
      rho_plus_p_scaled       += dq_val * q2 * (epsilon + q2 / 3. / epsilon) * std::exp(lnN + lnf);
      rho_delta_scaled        += dq_val * q2 * epsilon * eN * y[index_pt];
      rho_plus_p_theta_scaled += dq_val * q2 * q * eN * y[index_pt + 1];
      rho_plus_p_shear_scaled += dq_val * q2 * q2 / epsilon * eN * y[index_pt + 2];
    }
  }
  else {
    const double lnN = GetRescalingFactor(lnf_array);
    for (int index_q = 0; index_q < q_size(); index_q++) {
      const int index_pt   = layout.index_per_q[index_q];
      const double dq_val  = dq()[index_q];
      const double lnf     = lnf_array[index_q];
      const double q       = q_[index_q];
      const double q2      = q * q;
      const double epsilon = std::sqrt(q2 + a * a * M_ * M_);

      rho_scaled              += dq_val * q2 * epsilon * std::exp(lnN + lnf);
      rho_plus_p_scaled       += dq_val * q2 * (epsilon + q2 / 3. / epsilon) * std::exp(lnN + lnf);
      rho_delta_scaled        += dq_val * q2 * epsilon * std::exp(lnN + lnf) * y[index_pt];
      rho_plus_p_theta_scaled += dq_val * q2 * q * std::exp(lnN + lnf) * y[index_pt + 1];
      rho_plus_p_shear_scaled += dq_val * q2 * q2 / epsilon * std::exp(lnN + lnf) * y[index_pt + 2];
    }
  }
  rho_plus_p_theta_scaled *= k;
  rho_plus_p_shear_scaled *= 2. / 3.;

  const double delta = rho_delta_scaled / rho_scaled;
  const double theta = rho_plus_p_theta_scaled / rho_plus_p_scaled;
  const double shear = rho_plus_p_shear_scaled / rho_plus_p_scaled;

  return {delta, theta, shear};
}
