#include "idm_drmd_idr_drmd_species.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "background_module.h"
#include "perturbations.h"
#include "perturbations_module.h"

void IDM_DRMD_IDR_DRMD_Species::AddBackgroundOutput(OutputTable& row,
                                                    const double* pvecback) const {
  row.Set("(.)rho_idr_drmd", idr_drmd().Rho(pvecback));
  row.Set("(.)rho_idm_drmd", idm_drmd().Rho(pvecback));
  row.Set("G_over_aH_drmd", pvecback[index_bg_G_over_aH_drmd_]);
}

void IDM_DRMD_IDR_DRMD_Species::RegisterBackgroundIndices(int& index_bg) {
  CompositeSpecies::RegisterBackgroundIndices(index_bg);  // children: idm_drmd, idr_drmd
  class_define_index(index_bg_G_over_aH_drmd_, true, index_bg, 1);
}

void IDM_DRMD_IDR_DRMD_Species::ComputeIdmDrmd(
    double a, double rho_idm_over_rho_idr, double* Rint, double* csp2, double* Gint) const {
  const double z         = 1.0 / a - 1.0;
  const double R_int_tmp = 3.0 / 4.0 * rho_idm_over_rho_idr;
  *Rint                  = R_int_tmp;
  *csp2                  = 1.0 / 3.0 / (1.0 + R_int_tmp);
  if ((1.0 + z_stop_) / (1.0 + z) > 100) {  // avoid exp() overflow
    *Gint = 0.;
  }
  else {
    *Gint = Gamma0_drmd_ic_ / R_int_tmp * exp(-(1.0 + z_stop_) / (1.0 + z));
  }
}

void IDM_DRMD_IDR_DRMD_Species::InitializeDrmdBackground(double rho_tot,
                                                         double H,
                                                         double a,
                                                         const double* pvecback) {
  const double rho_idr = idr_drmd_->Rho(pvecback);
  const double rho_idm = idm_drmd_->Rho(pvecback);
  f_idr_drmd_          = rho_idr / rho_tot;
  Gamma0_drmd_ic_      = 0.;
  if (rho_idm > 0. && rho_idr > 0.) {
    Gamma0_drmd_ic_ = 3. / 4. * G_over_aH_drmd_ * rho_idm / rho_idr * a * H;
  }
}

void IDM_DRMD_IDR_DRMD_Species::FinalizeBackground(double a,
                                                   double H,
                                                   const double* /*pvecback_B*/,
                                                   double* pvecback) {
  double Rint;
  double csp2;
  double Gint;
  ComputeIdmDrmd(a, idm_drmd_->Rho(pvecback) / idr_drmd_->Rho(pvecback), &Rint, &csp2, &Gint);
  pvecback[index_bg_G_over_aH_drmd_] = Gint / (H * a);
}

void IDM_DRMD_IDR_DRMD_Species::ProcessBackgroundTable(const double* background_table,
                                                       int n_rows,
                                                       int row_stride,
                                                       const double* z_table) {
  // Decoupling redshift: the row where G_over_aH is closest to 1.
  for (int i = 0; i < n_rows; i++) {
    const double g = background_table[i * row_stride + index_bg_G_over_aH_drmd_];
    if (pow(g - 1.0, 2.0) < pow(G_over_aH_tmp_ - 1.0, 2.0)) {
      G_over_aH_tmp_ = g;
      z_dec_drmd_    = z_table[i];
    }
  }
}

void IDM_DRMD_IDR_DRMD_Species::RegisterTransferSourceIndices(int& index_tp,
                                                              const SourceRequestContext& ctx) {
  class_define_index(index_tp_delta_idm_drmd_, ctx.wants_density && has_idm_drmd(), index_tp, 1);
  class_define_index(index_tp_delta_idr_drmd_, ctx.wants_density && has_idr_drmd(), index_tp, 1);
  class_define_index(index_tp_theta_idm_drmd_, ctx.wants_velocity && has_idm_drmd(), index_tp, 1);
  class_define_index(index_tp_theta_idr_drmd_, ctx.wants_velocity && has_idr_drmd(), index_tp, 1);
}

void IDM_DRMD_IDR_DRMD_Species::ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                                                       double* y,
                                                       const PerturbIcContext& ctx) {
  // Children have no IC logic; all ICs live on this composite.
  const PerturbationsModule* mod = ctx.p_mod;
  if (ctx.index_ic != mod->index_ic_ad_) {
    return;
  }

  const auto& idm_drm_lay = idm_drmd_layout(base);
  const auto& idr_drm_lay = idr_drmd_layout(base);

  if (has_idr_drmd()) {
    if (idr_drm_lay.idx_delta >= 0) {
      y[idr_drm_lay.idx_delta] = ctx.delta_g_ic;
    }
    if (idr_drm_lay.idx_theta >= 0) {
      y[idr_drm_lay.idx_theta] = ctx.theta_g_ic;
    }
  }

  if (has_idm_drmd()) {
    if (idm_drm_lay.idx_delta >= 0) {
      y[idm_drm_lay.idx_delta] = 3. / 4. * ctx.delta_g_ic;
    }

    if (idm_drm_lay.idx_theta >= 0) {
      if (has_idr_drmd()) {
        if (ApproximationRegime(ctx.ppw) == kTightlyCoupled) {
          y[idm_drm_lay.idx_theta] = (idr_drm_lay.idx_theta >= 0) ? y[idr_drm_lay.idx_theta] : 0.;
        }
        else {
          double Rint;
          double csp2;
          double Gint;
          const auto* bgm = ctx.p_mod->GetBackgroundModule().get();
          const double a  = ctx.ppw->pvecback[bgm->index_bg_a_];
          ComputeIdmDrmd(a,
                         idm_drmd_->Rho(ctx.ppw->pvecback.data()) /
                             idr_drmd_->Rho(ctx.ppw->pvecback.data()),
                         &Rint,
                         &csp2,
                         &Gint);
          /* Deep in radiation domination theta_idr grows as tau^3 and G = Gint/(aH) is constant,
             so theta_idm' = -aH theta_idm + Gint (theta_idr - theta_idm) is solved by
             theta_idm = G/(4 + G) theta_idr. G is the ratio of rates (Gint alone, a rate,
             gave the wrong dimension). */
          const double G           = Gint / (ctx.ppw->pvecback[bgm->index_bg_H_] * a);
          y[idm_drm_lay.idx_theta] = G / (4. + G) *
                                     ((idr_drm_lay.idx_theta >= 0) ? y[idr_drm_lay.idx_theta] : 0.);
        }
      }
      else {
        y[idm_drm_lay.idx_theta] = 0.;
      }
    }
  }
}

void IDM_DRMD_IDR_DRMD_Species::FillSources(const BaseSpecies::PerturbLayout& base,
                                            const double* y,
                                            const double* /*dy*/,
                                            PerturbSourceContext& ctx) const {
  PerturbationsModule* p_mod = ctx.p_mod;

  // These sources are scalar-only
  if (ctx.index_md != p_mod->index_md_scalars_) {
    return;
  }

  auto set_source = [&](int index_tp, double value) {
    p_mod->SetSourceValue(ctx.index_md, ctx.index_ic, index_tp, ctx.index_tau, ctx.index_k, value);
  };

  // ── IDM_DRMD ──────────────────────────────────────────────────────────────
  const auto& idm_drm_src_lay = idm_drmd_layout(base);
  const auto& idr_drm_src_lay = idr_drmd_layout(base);
  if (index_tp_delta_idm_drmd_ >= 0) {
    set_source(index_tp_delta_idm_drmd_,
               y[idm_drm_src_lay.idx_delta] +
                   3. * ctx.a_prime_over_a * ctx.theta_over_k2);  // N-body gauge correction
  }

  if (index_tp_theta_idm_drmd_ >= 0) {
    set_source(index_tp_theta_idm_drmd_,
               y[idm_drm_src_lay.idx_theta] + ctx.theta_shift);  // N-body gauge correction
  }

  // ── IDR_DRMD ──────────────────────────────────────────────────────────────
  if (index_tp_delta_idr_drmd_ >= 0) {
    set_source(index_tp_delta_idr_drmd_,
               y[idr_drm_src_lay.idx_delta] +
                   4. * ctx.a_prime_over_a * ctx.theta_over_k2);  // N-body gauge correction
  }

  // The original perturb_sources allocates this slot but never writes it.
  // Write zero explicitly to avoid relying on zero-initialization of the source table.
  if (index_tp_theta_idr_drmd_ >= 0) {
    set_source(index_tp_theta_idr_drmd_, 0.);
  }
}

void IDM_DRMD_IDR_DRMD_Species::AddTransferOutput(
    OutputTable& row,
    const double* tk,
    const PerturbationsModule& mod,
    file_format fmt,
    BaseSpecies::TransferColumnSection section) const {
  // This composite owns its transfer slots directly, but chain anyway so a
  // child that later registers its own is named without editing this.
  CompositeSpecies::AddTransferOutput(row, tk, mod, fmt, section);
  if (fmt == file_format::class_format) {
    const perturbs* ppt = mod.GetPerturbs();
    if (section != TransferColumnSection::velocity && ppt->has_density_transfers) {
      if (index_tp_delta_idm_drmd_ >= 0) {
        row.Set("d_idm_drmd", tk[index_tp_delta_idm_drmd_]);
      }
      if (index_tp_delta_idr_drmd_ >= 0) {
        row.Set("d_idr_drmd", tk[index_tp_delta_idr_drmd_]);
      }
    }
    if (section != TransferColumnSection::density && ppt->has_velocity_transfers) {
      if (index_tp_theta_idm_drmd_ >= 0) {
        row.Set("t_idm_drmd", tk[index_tp_theta_idm_drmd_]);
      }
      if (index_tp_theta_idr_drmd_ >= 0) {
        row.Set("t_idr_drmd", tk[index_tp_theta_idr_drmd_]);
      }
    }
  }
}

void IDM_DRMD_IDR_DRMD_Species::AddPerturbationOutput(OutputTable& row,
                                                      const BaseSpecies::PerturbLayout& base,
                                                      double tau,
                                                      const double* y,
                                                      const PerturbationsModule& mod,
                                                      const perturb_workspace* ppw) const {
  // Chain first (children currently publish nothing) so a child that later gains
  // AddPerturbationOutput is picked up without editing this.
  CompositeSpecies::AddPerturbationOutput(row, base, tau, y, mod, ppw);
  double delta_idm_drmd = 0.;
  double theta_idm_drmd = 0.;
  double delta_idr_drmd = 0.;
  double theta_idr_drmd = 0.;

  const double* pvecback   = ppw->pvecback.data();
  const double* pvecmetric = ppw->pvecmetric.data();
  const double k           = ppw->scalar_ctx.k;
  const double H           = pvecback[mod.GetBackgroundModule()->index_bg_H_];
  const double a           = pvecback[mod.GetBackgroundModule()->index_bg_a_];
  const perturbs* ppt      = mod.GetPerturbs();

  const auto& idm_drm_pr_lay = idm_drmd_layout(base);
  const auto& idr_drm_pr_lay = idr_drmd_layout(base);

  if (has_idm_drmd()) {
    delta_idm_drmd = y[idm_drm_pr_lay.idx_delta];
    theta_idm_drmd = y[idm_drm_pr_lay.idx_theta];
  }
  if (has_idr_drmd()) {
    delta_idr_drmd = y[idr_drm_pr_lay.idx_delta];
    theta_idr_drmd = y[idr_drm_pr_lay.idx_theta];
  }

  if (ppt->gauge == possible_gauges::synchronous) {
    const double alpha = pvecmetric[ppw->index_mt_alpha];
    if (has_idm_drmd()) {
      delta_idm_drmd -= 3. * H * a * alpha;
      theta_idm_drmd += k * k * alpha;
    }
    if (has_idr_drmd()) {
      delta_idr_drmd -= 4. * H * a * alpha;
      theta_idr_drmd += k * k * alpha;
    }
  }

  if (has_idr_drmd()) {
    row.Set("delta_idr_drmd", delta_idr_drmd);
    row.Set("theta_idr_drmd", theta_idr_drmd);
  }
  if (has_idm_drmd()) {
    row.Set("delta_idm_drmd", delta_idm_drmd);
    row.Set("theta_idm_drmd", theta_idm_drmd);
  }
}

IDM_DRMD_IDR_DRMD_Species::IDM_DRMD_IDR_DRMD_Species(const background& pba,
                                                     double omega0_idm_drmd,
                                                     double omega0_idr_drmd,
                                                     double f_idm_drmd,
                                                     double G_over_aH_drmd,
                                                     double delta_Neff_drmd,
                                                     double z_stop,
                                                     double tca_trigger_G_over_aH)
    : CompositeSpecies("IDM_DRMD_IDR_DRMD", BaseSpecies::EnergyType::Other), pba_(pba),
      has_idm_drmd_(omega0_idm_drmd != 0.), has_idr_drmd_(omega0_idr_drmd != 0.),
      f_idm_drmd_(f_idm_drmd), G_over_aH_drmd_(G_over_aH_drmd), delta_Neff_drmd_(delta_Neff_drmd),
      z_stop_(z_stop), tca_trigger_G_over_aH_(tca_trigger_G_over_aH),
      restart_decades_(std::max(0,
                                static_cast<int>(std::ceil(
                                    std::log10(tca_trigger_G_over_aH / kRestartFloorGOverAH))))) {
  auto idm  = std::make_unique<IDM_DRMDSpecies>(pba, omega0_idm_drmd);
  auto idr  = std::make_unique<IDR_DRMDSpecies>(pba, omega0_idr_drmd);
  idm_drmd_ = idm.get();
  idr_drmd_ = idr.get();
  children_.push_back(std::move(idm));
  children_.push_back(std::move(idr));
}

// ── The dark tight coupling ───────────────────────────────────────────────────

int IDM_DRMD_IDR_DRMD_Species::ApproximationRegimeAt(int /*which*/,
                                                     double /*k*/,
                                                     const double* pvecback) const {
  const double a            = pvecback[bgm_->index_bg_a_];
  const double conformalH   = pvecback[bgm_->index_bg_H_] * a;
  const double rho_idm_drmd = idm_drmd_->Rho(pvecback);
  const double rho_idr_drmd = idr_drmd_->Rho(pvecback);
  /* Without one of the fluids there is no coupling (and R or Gint would be 0/0 or 0 x inf). */
  if (rho_idm_drmd <= 0. || rho_idr_drmd <= 0.) {
    return kDecoupled + restart_decades_;
  }
  double Rint;
  double csp2;
  double Gint;
  ComputeIdmDrmd(a, rho_idm_drmd / rho_idr_drmd, &Rint, &csp2, &Gint);
  const double G_over_aH = Gint / conformalH;
  if (G_over_aH > tca_trigger_G_over_aH_) {
    return kTightlyCoupled;
  }
  /* Below the trigger the exact equations run, and their stiffness, the rate (1 + R) Gint at
     which the slip theta_idr - theta_idm relaxes, dies with Gint as exp(-a/a_stop). ndf15
     recomputes its Jacobian only when Newton converges too slowly. A Jacobian that overstates the
     damping of the slip makes the Newton corrections along it small enough to pass the
     convergence test, and the error estimate, built from the same corrections, misses it too:
     the slip then follows the predictor and grows until today (the H0 advent calendar's door 19:
     TT x1e3 at l < 10 at tol_perturb_integration = 1e-4; class_public's 1e-5 passed). A new
     regime per decade of Gint/(aH) restarts the evolver, so that its Jacobian never overstates
     the coupling by much more than a factor 10. Gint/(aH) only decreases (Gint a^2 H falls as
     exp(-a/a_stop), and a^2 H never decreases), as the regimes must. */
  const int decade = (G_over_aH > 0.) ? static_cast<int>(std::floor(
                                            std::log10(tca_trigger_G_over_aH_ / G_over_aH)))
                                      : restart_decades_;
  return kDecoupled + std::min(decade, restart_decades_);
}

void IDM_DRMD_IDR_DRMD_Species::CopyPerturbationsAcrossSwitch(
    const BaseSpecies::PerturbLayout& old_base,
    const BaseSpecies::PerturbLayout& new_base,
    const double* old_y,
    double* new_y,
    const PerturbSwitchContext& ctx) const {
  CompositeSpecies::CopyPerturbationsAcrossSwitch(old_base, new_base, old_y, new_y, ctx);
  /* No variables here (tensor modes, or one fluid absent): nothing to match, and outside
     scalar modes the workspace holds no species approximations to ask about. */
  const auto& idm_new = idm_drmd_layout(new_base);
  const auto& idr_old = idr_drmd_layout(old_base);
  if ((idm_new.idx_theta < 0) || (idr_old.idx_theta < 0)) {
    return;
  }
  if ((ApproximationRegimeBefore(ctx) != kTightlyCoupled) ||
      (ApproximationRegime(ctx.ppw) == kTightlyCoupled)) {
    return;
  }
  double Rint;
  double csp2;
  double Gint;
  ComputeIdmDrmd(ctx.a,
                 idm_drmd_->Rho(ctx.pvecback) / idr_drmd_->Rho(ctx.pvecback),
                 &Rint,
                 &csp2,
                 &Gint);
  const double a_prime_over_a = ctx.pvecback[bgm_->index_bg_H_] * ctx.a;
  const double theta_idr      = old_y[idr_old.idx_theta];
  const double delta_idr      = old_y[idr_old.idx_delta];
  /* The children carried delta and theta across; only theta_idm_drmd is matched, to the slip
     at first order in 1/Gint. theta_idm' = -a'/a theta_idm + metric_euler + Gint (theta_idr -
     theta_idm), with theta_idm' that of the coupled fluid, (k^2 delta_idr/4 - R a'/a theta)/(1 + R)
     + metric_euler, gives theta_idr - theta_idm = (k^2 delta_idr/4 + a'/a theta)/((1 + R) Gint).
     Without the 1/Gint, a rate, the slip had the wrong dimension: where tight coupling ends early
     (z_stop 6e4, f_idm 0.9: Gint ~ 5e3/Mpc at the switch) the kick moved phiphi at L > 500 by 4%
     against the exact equations, which this matching reproduces to 3e-5. */
  new_y[idm_new.idx_theta] = theta_idr -
                             (ctx.k * ctx.k / 4. * delta_idr + a_prime_over_a * theta_idr) /
                                 ((1. + Rint) * Gint);
}

// ── Perturbation coupling terms ───────────────────────────────────────────────
// Registration, PerturbDerivs, sync->Newtonian and StressEnergy use the generic
// CompositeSpecies child loops.

void IDM_DRMD_IDR_DRMD_Species::AddCouplingDerivs(
    double /*tau*/,
    const double* y,
    double* dy,
    const perturb_parameters_and_workspace& ppaw) const {
  const perturb_workspace* ppw    = ppaw.ppw;
  const perturb_vector* pv        = ppw->pv.get();
  const PerturbScalarContext& ctx = ppw->scalar_ctx;

  const double* pvecback = ppw->pvecback.data();

  const double rho_idm_drmd = idm_drmd_->Rho(pvecback);
  const double rho_idr_drmd = idr_drmd_->Rho(pvecback);

  // Guard against zero densities to avoid division by zero in ComputeIdmDrmd.
  if (rho_idm_drmd <= 0. || rho_idr_drmd <= 0.) {
    return;
  }

  double Rint;
  double csp2;
  double Gint;
  ComputeIdmDrmd(ctx.a, rho_idm_drmd / rho_idr_drmd, &Rint, &csp2, &Gint);

  const auto& idm_drm_acc_lay = idm_drmd_layout(*pv->species_layouts[collection_index_]);
  const auto& idr_drm_acc_lay = idr_drmd_layout(*pv->species_layouts[collection_index_]);

  const double theta_idm = y[idm_drm_acc_lay.idx_theta];
  const double theta_idr = y[idr_drm_acc_lay.idx_theta];
  const double delta_idr = y[idr_drm_acc_lay.idx_delta];

  if (ApproximationRegime(ppw) == kTightlyCoupled) {
    // TCA on: ASSIGN theta_idm_drmd (replaces the free-streaming term written by child)
    double GdDelta = 3. * csp2 * (ctx.a_prime_over_a * theta_idm + ctx.k2 * delta_idr / 4.);
    dy[idm_drm_acc_lay.idx_theta] = 0.25 * ctx.k2 * delta_idr + ctx.metric_euler - GdDelta * Rint;
    // IDR_DRMD: subtract coupling from free-streaming equation already written
    dy[idr_drm_acc_lay.idx_theta] -= GdDelta * Rint;
  }
  else {
    // TCA off: add coupling increments
    dy[idm_drm_acc_lay.idx_theta] += Gint * (theta_idr - theta_idm);
    dy[idr_drm_acc_lay.idx_theta] -= Gint * Rint * (theta_idr - theta_idm);
  }
}

// ── Factory ───────────────────────────────────────────────────────────────────

std::vector<Named> IDM_DRMD_IDR_DRMD_Species::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;
  // Read both slots from the resolved coupled-species budget.  Missing budget
  // (shooting-guess fallback) or both slots absent → composite is absent.
  if (!ctx.omega_budget) {
    return result;
  }
  const double omega0_idm_drmd = ctx.omega_budget->idm_drmd.value_or(0.);
  const double omega0_idr_drmd = ctx.omega_budget->idr_drmd.value_or(0.);
  if (omega0_idm_drmd != 0. || omega0_idr_drmd != 0.) {
    const auto* ci               = ctx.coupled_inputs;
    const double f_idm_drmd      = ci ? ci->f_idm_drmd : 0.;
    const double G_over_aH_drmd  = ci ? ci->G_over_aH_drmd_ini : 0.;
    const double delta_Neff_drmd = ci ? ci->delta_Neff_drmd : 0.;
    const double z_stop          = ci ? ci->z_stop : 0.;
    if (ctx.ppr == nullptr) {
      throw std::logic_error(
          "IDM_DRMD_IDR_DRMD needs the precision parameters (internal: ppr missing)");
    }
    result.push_back(
        {"IDM_DRMD_IDR_DRMD",
         std::make_unique<
             IDM_DRMD_IDR_DRMD_Species>(*ctx.pba,
                                        omega0_idm_drmd,
                                        omega0_idr_drmd,
                                        f_idm_drmd,
                                        G_over_aH_drmd,
                                        delta_Neff_drmd,
                                        z_stop,
                                        ctx.ppr->idm_drmd_tight_coupling_trigger_G_over_aH)});
  }
  return result;
}
