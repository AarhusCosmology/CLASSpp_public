#include "idm_dr_idr_species.h"

#include <cstdio>
#include <optional>
#include <string>
#include <vector>

#include "background_module.h"
#include "errors.h"
#include "perturbations.h"
#include "perturbations_module.h"
#include "thermodynamics.h"
#include "thermodynamics_module.h"

void IDM_DR_IDR_Species::RegisterTransferSourceIndices(int& index_tp,
                                                       const SourceRequestContext& ctx) {
  class_define_index(index_tp_delta_idm_dr_, ctx.wants_density && has_idm_dr(), index_tp, 1);
  class_define_index(index_tp_delta_idr_, ctx.wants_density && has_idr(), index_tp, 1);
  class_define_index(index_tp_theta_idm_dr_, ctx.wants_velocity && has_idm_dr(), index_tp, 1);
  class_define_index(index_tp_theta_idr_, ctx.wants_velocity && has_idr(), index_tp, 1);
}

std::optional<double> IDM_DR_IDR_Species::GetParam(const std::string& name) const {
  // The composite exists when either part does; each name needs the part it reads.
  if (name == "T_idr" && has_idr()) {
    return idr().T_idr();
  }
  if ((name == "a_idm_dr" || name == "a_dark") && has_idm_dr()) {
    return idm_dr().a_idm_dr();
  }
  if (name == "Gamma_0_nadm" && has_idm_dr() && has_idr()) {
    return idm_dr().a_idm_dr() * (4. / 3.) * (pba_.h * pba_.h * idr().GetOmega0());
  }
  return CompositeSpecies::GetParam(name);  // N_dg and xi_idr from the IDR
}

void IDM_DR_IDR_Species::WarnIfNonlinearUnreliable(double m_ev_threshold) const {
  CompositeSpecies::WarnIfNonlinearUnreliable(m_ev_threshold);
  if (has_idm_dr()) {
    fprintf(stdout,
            "Warning: Halofit and HMcode are proved to work for CDM, and also with a small HDM "
            "component. But you have requested interacting dark matter (idm_dr), which makes the "
            "use of Halofit or HMCode unreliable.\n");
  }
}

void IDM_DR_IDR_Species::AddBackgroundOutput(OutputTable& row, const double* pvecback) const {
  row.Set("(.)rho_idr", idr().Rho(pvecback));
  row.Set("(.)rho_idm_dr", idm_dr().Rho(pvecback));
}

void IDM_DR_IDR_Species::ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                                                double* y,
                                                const PerturbIcContext& ctx) {
  // Children have no IC logic; all ICs live on this composite.
  const PerturbationsModule* mod = ctx.p_mod;
  if (ctx.index_ic != mod->index_ic_ad_) {
    return;
  }

  const auto& idm_dr_lay = idm_dr_layout(base);
  const auto& idr_lay    = idr_layout(base);

  if (has_idm_dr()) {
    if (idm_dr_lay.idx_delta >= 0) {
      y[idm_dr_lay.idx_delta] = 3. / 4. * ctx.delta_g_ic;
    }
    if (idm_dr_lay.idx_theta >= 0) {
      y[idm_dr_lay.idx_theta] = ctx.theta_ur;
    }
  }
  if (has_idr()) {
    if (idr_lay.idx_delta >= 0) {
      y[idr_lay.idx_delta] = ctx.delta_ur;
    }
    if (idr_lay.idx_theta >= 0) {
      y[idr_lay.idx_theta] = ctx.theta_ur;
    }
    if (idr_->idr_nature() == idr_free_streaming &&
        (!has_idm_dr() ||
         (ctx.ppw->approx[ctx.ppw->index_ap_tca_idm_dr] == static_cast<int>(tca_idm_dr_off)))) {
      if (idr_lay.idx_shear >= 0) {
        y[idr_lay.idx_shear] = ctx.shear_ur;
      }
      if (idr_lay.idx_l3 >= 0) {
        y[idr_lay.idx_l3] = ctx.l3_ur;
      }
    }
  }
}

void IDM_DR_IDR_Species::FillSources(const BaseSpecies::PerturbLayout& base,
                                     const double* y,
                                     const double* /*dy*/,
                                     PerturbSourceContext& ctx) const {
  PerturbationsModule* p_mod = ctx.p_mod;
  perturb_workspace* ppw     = ctx.ppw;

  // These sources are scalar-only
  if (ctx.index_md != p_mod->index_md_scalars_) {
    return;
  }

  auto set_source = [&](int index_tp, double value) {
    p_mod->SetSourceValue(ctx.index_md, ctx.index_ic, index_tp, ctx.index_tau, ctx.index_k, value);
  };

  // ── IDM_DR ────────────────────────────────────────────────────────────────
  const auto& idm_dr_lay = idm_dr_layout(base);
  const auto& idr_lay    = idr_layout(base);
  if (index_tp_delta_idm_dr_ >= 0) {
    set_source(index_tp_delta_idm_dr_,
               y[idm_dr_lay.idx_delta] +
                   3. * ctx.a_prime_over_a * ctx.theta_over_k2);  // N-body gauge correction
  }

  if (index_tp_theta_idm_dr_ >= 0) {
    set_source(index_tp_theta_idm_dr_,
               y[idm_dr_lay.idx_theta] + ctx.theta_shift);  // N-body gauge correction
  }

  // ── IDR ───────────────────────────────────────────────────────────────────
  if (index_tp_delta_idr_ >= 0) {
    if (ppw->approx[ppw->index_ap_rsa_idr] == static_cast<int>(rsa_idr_off)) {
      set_source(index_tp_delta_idr_,
                 y[idr_lay.idx_delta] +
                     4. * ctx.a_prime_over_a * ctx.theta_over_k2);  // N-body gauge correction
    }
    else {
      set_source(index_tp_delta_idr_,
                 ppw->rsa_delta_idr +
                     4. * ctx.a_prime_over_a * ctx.theta_over_k2);  // N-body gauge correction
    }
  }

  if (index_tp_theta_idr_ >= 0) {
    if (ppw->approx[ppw->index_ap_rsa_idr] == static_cast<int>(rsa_idr_off)) {
      set_source(index_tp_theta_idr_,
                 y[idr_lay.idx_theta] + ctx.theta_shift);  // N-body gauge correction
    }
    else {
      set_source(index_tp_theta_idr_,
                 ppw->rsa_theta_idr + ctx.theta_shift);  // N-body gauge correction
    }
  }
}

void IDM_DR_IDR_Species::AddTransferOutput(OutputTable& row,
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
      if (index_tp_delta_idm_dr_ >= 0) {
        row.Set("d_idm_dr", tk[index_tp_delta_idm_dr_]);
      }
      if (index_tp_delta_idr_ >= 0) {
        row.Set("d_idr", tk[index_tp_delta_idr_]);
      }
    }
    if (section != TransferColumnSection::density && ppt->has_velocity_transfers) {
      if (index_tp_theta_idm_dr_ >= 0) {
        row.Set("t_idm_dr", tk[index_tp_theta_idm_dr_]);
      }
      if (index_tp_theta_idr_ >= 0) {
        row.Set("t_idr", tk[index_tp_theta_idr_]);
      }
    }
  }
  else if (fmt == file_format::camb_format) {
    if (section != TransferColumnSection::velocity) {
      if (index_tp_delta_idm_dr_ >= 0) {
        row.Set("-T_idm_dr/k2", tk[index_tp_delta_idm_dr_]);
      }
    }
  }
}

void IDM_DR_IDR_Species::AddPerturbationOutput(OutputTable& row,
                                               const BaseSpecies::PerturbLayout& base,
                                               double tau,
                                               const double* y,
                                               const PerturbationsModule& mod,
                                               const perturb_workspace* ppw) const {
  // Chain first (children currently publish nothing) so a child that later gains
  // AddPerturbationOutput is picked up without editing this.
  CompositeSpecies::AddPerturbationOutput(row, base, tau, y, mod, ppw);
  double delta_idm_dr = 0.;
  double theta_idm_dr = 0.;
  double delta_idr    = 0.;
  double theta_idr    = 0.;
  double shear_idr    = 0.;

  const double* pvecback   = ppw->pvecback.data();
  const double* pvecmetric = ppw->pvecmetric.data();
  const double k           = ppw->scalar_ctx.k;
  const double H           = pvecback[mod.GetBackgroundModule()->index_bg_H_];
  const double a           = pvecback[mod.GetBackgroundModule()->index_bg_a_];
  const perturbs* ppt      = mod.GetPerturbs();

  const auto& idm_dr_lay = idm_dr_layout(base);
  const auto& idr_lay    = idr_layout(base);

  if (has_idm_dr()) {
    delta_idm_dr = y[idm_dr_lay.idx_delta];
    theta_idm_dr = y[idm_dr_lay.idx_theta];
  }

  if (has_idr()) {
    if (ppw->approx[ppw->index_ap_rsa_idr] == static_cast<int>(rsa_idr_off)) {
      delta_idr = y[idr_lay.idx_delta];
      theta_idr = y[idr_lay.idx_theta];
      if (idr_->idr_nature() == idr_free_streaming) {
        if (has_idm_dr() &&
            (ppw->approx[ppw->index_ap_tca_idm_dr] == static_cast<int>(tca_idm_dr_on))) {
          shear_idr = idr_->TcaShearIdr(idr_lay, y, ppw);
        }
        else {
          shear_idr = y[idr_lay.idx_shear];
        }
      }
    }
    else {
      delta_idr = ppw->rsa_delta_idr;
      theta_idr = ppw->rsa_theta_idr;
      shear_idr = 0.;
    }
  }

  if (ppt->gauge == possible_gauges::synchronous) {
    const double alpha = pvecmetric[ppw->index_mt_alpha];
    if (has_idm_dr()) {
      delta_idm_dr -= 3. * H * a * alpha;
      theta_idm_dr += k * k * alpha;
    }
    if (has_idr()) {
      delta_idr -= 4. * H * a * alpha;
      theta_idr += k * k * alpha;
    }
  }

  if (has_idr()) {
    row.Set("delta_idr", delta_idr);
    row.Set("theta_idr", theta_idr);
    if (idr_->idr_nature() == idr_free_streaming) {
      row.Set("shear_idr", shear_idr);
    }
  }
  if (has_idm_dr()) {
    row.Set("delta_idm_dr", delta_idm_dr);
    row.Set("theta_idm_dr", theta_idm_dr);
  }
}

IDM_DR_IDR_Species::IDM_DR_IDR_Species(const background& pba,
                                       double omega0_idm_dr,
                                       double omega0_idr,
                                       double T_idr,
                                       int l_max_idr,
                                       double a_idm_dr,
                                       double nindex_idm_dr,
                                       double m_idm,
                                       double b_idr,
                                       int idr_nature,
                                       std::vector<double> alpha_idm_dr,
                                       std::vector<double> beta_idr)
    : CompositeSpecies("IDM_DR_IDR", BaseSpecies::EnergyType::Other), pba_(pba),
      has_idm_dr_(omega0_idm_dr != 0.), has_idr_(omega0_idr != 0.) {
  auto idm = std::make_unique<IDM_DRSpecies>(pba, omega0_idm_dr, a_idm_dr, nindex_idm_dr, m_idm);
  auto idr = std::make_unique<IDRSpecies>(pba,
                                          omega0_idr,
                                          has_idm_dr_,
                                          T_idr,
                                          l_max_idr,
                                          b_idr,
                                          idr_nature,
                                          std::move(alpha_idm_dr),
                                          std::move(beta_idr));
  idm_dr_  = idm.get();
  idr_     = idr.get();
  children_.push_back(std::move(idm));
  children_.push_back(std::move(idr));
}

// ── Perturbation coupling terms ───────────────────────────────────────────────
// Registration, PerturbDerivs, sync->Newtonian, StressEnergy and the
// approximation-switch copy all use the generic CompositeSpecies child loops.

void IDM_DR_IDR_Species::AddCouplingDerivs(double /*tau*/,
                                           const double* y,
                                           double* dy,
                                           const perturb_parameters_and_workspace& ppaw) const {
  const perturb_workspace* ppw    = ppaw.ppw;
  const perturb_vector* pv        = ppw->pv.get();
  const PerturbScalarContext& ctx = ppw->scalar_ctx;

  const auto* pth_mod      = ppaw.perturbations_module->GetThermodynamicsModule().get();
  const double* pvecback   = ppw->pvecback.data();
  const double* pvecthermo = ppw->pvecthermo.data();

  const double dmu_idm_dr = pvecthermo[pth_mod->index_th_dmu_idm_dr_];
  const double rho_idm_dr = idm_dr_->Rho(pvecback);
  const double rho_idr    = idr_->Rho(pvecback);

  // No coupling terms if either sector is absent or coupling rate vanishes.
  // This also guards the Sinv = rho_idr/rho_idm_dr and 1/dmu_idm_dr divisions.
  if (rho_idm_dr <= 0. || rho_idr <= 0. || dmu_idm_dr <= 0.) {
    return;
  }

  const auto& idm_dr_lay    = idm_dr_layout(*pv->species_layouts[collection_index_]);
  const auto& idr_lay       = idr_layout(*pv->species_layouts[collection_index_]);
  const double Sinv         = 4. / 3. * rho_idr / rho_idm_dr;
  const double theta_idm_dr = y[idm_dr_lay.idx_theta];

  // Under RSA for IDR: IDR Boltzmann hierarchy is not evolved; use RSA-approximated
  // theta_idr to keep the IDM_DR drag correct. Do not write to IDR equations.
  if (ppw->approx[ppw->index_ap_rsa_idr] == static_cast<int>(rsa_idr_on)) {
    const double theta_idr    = ppw->rsa_theta_idr;
    dy[idm_dr_lay.idx_theta] -= Sinv * dmu_idm_dr * (theta_idm_dr - theta_idr) -
                                ctx.k2 * pvecthermo[pth_mod->index_th_cidm_dr2_] *
                                    y[idm_dr_lay.idx_delta];
    return;
  }

  const double theta_idr = (idr_lay.idx_theta >= 0) ? y[idr_lay.idx_theta] : 0.;

  if (ppw->approx[ppw->index_ap_tca_idm_dr] == static_cast<int>(tca_idm_dr_off)) {
    const double dmu_idr = idr().b_idr() / idm_dr().a_idm_dr() * idr().GetOmega0() /
                           idm_dr().GetOmega0() * dmu_idm_dr;

    // IDM_DR velocity coupling
    dy[idm_dr_lay.idx_theta] -= Sinv * dmu_idm_dr * (theta_idm_dr - theta_idr) -
                                ctx.k2 * pvecthermo[pth_mod->index_th_cidm_dr2_] *
                                    y[idm_dr_lay.idx_delta];

    // IDR velocity coupling, for a fluid as for free streaming: the reaction to the drag on the
    // IDM_DR, so that the two exchange momentum
    dy[idr_lay.idx_theta] += dmu_idm_dr * (theta_idm_dr - theta_idr);

    if (ctx.idr_nature == idr_free_streaming) {
      // IDR Compton collision terms in hierarchy l>=2
      const int l_max = idr_lay.l_max;
      for (int l = 2; l <= l_max; l++) {
        dy[idr_lay.idx_delta + l] -= (idr_->alpha_idm_dr()[l - 2] * dmu_idm_dr +
                                      idr_->beta_idr()[l - 2] * dmu_idr) *
                                     y[idr_lay.idx_delta + l];
      }
    }
  }
  else {
    // TCA on: compute tca_shear and tca_slip locally
    const double delta_idr = (idr_lay.idx_delta >= 0) ? y[idr_lay.idx_delta] : 0.;

    const double tca_shear_idm_dr = 0.5 * 8. / 15. / dmu_idm_dr / idr_->alpha_idm_dr()[0] *
                                    (theta_idm_dr + ctx.metric_shear);

    // The slip theta_idm_dr - theta_idr to first order in 1/dmu_idm_dr, as the baryon-photon
    // slip: the second term is the time derivative of the uncoupled forces, with
    // delta' = -(theta + metric_continuity) for both (class_public v3.4.3).
    const double H_prime =
        pvecback[ppaw.perturbations_module->GetBackgroundModule()->index_bg_H_prime_];
    const double tca_slip_idm_dr =
        (idm_dr().nindex_idm_dr() - 2. / (1. + Sinv)) * ctx.a_prime_over_a *
            (theta_idm_dr - theta_idr) +
        1. / (1. + Sinv) / dmu_idm_dr *
            (-theta_idm_dr * (H_prime * ctx.a + 2. * ctx.a_prime_over_a * ctx.a_prime_over_a) -
             ctx.a_prime_over_a * (0.5 * ctx.k2 * delta_idr + ctx.metric_euler) -
             ctx.k2 * pvecthermo[pth_mod->index_th_cidm_dr2_] *
                 (theta_idm_dr + ctx.metric_continuity) +
             ctx.k2 / 3. * (theta_idr + ctx.metric_continuity));

    // ASSIGN (=): TCA replaces the free-streaming velocity written by the children
    dy[idm_dr_lay.idx_theta] = 1. / (1. + Sinv) *
                                   (-ctx.a_prime_over_a * theta_idm_dr +
                                    ctx.k2 * pvecthermo[pth_mod->index_th_cidm_dr2_] *
                                        y[idm_dr_lay.idx_delta] +
                                    ctx.k2 * Sinv * (delta_idr / 4. - tca_shear_idm_dr)) +
                               ctx.metric_euler + Sinv / (1. + Sinv) * tca_slip_idm_dr;

    dy[idr_lay.idx_theta] = 1. / (1. + Sinv) *
                                (-ctx.a_prime_over_a * theta_idm_dr +
                                 ctx.k2 * pvecthermo[pth_mod->index_th_cidm_dr2_] *
                                     y[idm_dr_lay.idx_delta] +
                                 ctx.k2 * Sinv * (delta_idr / 4. - tca_shear_idm_dr)) +
                            ctx.metric_euler - 1. / (1. + Sinv) * tca_slip_idm_dr;
  }
}

// ── Factory ───────────────────────────────────────────────────────────────────

std::vector<Named> IDM_DR_IDR_Species::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;
  // Read both slots from the resolved coupled-species budget.  Missing budget
  // (shooting-guess fallback) or both slots absent → composite is absent.
  if (!ctx.omega_budget) {
    return result;
  }
  const double omega0_idm_dr = ctx.omega_budget->idm_dr.value_or(0.);
  const double omega0_idr    = ctx.omega_budget->idr.value_or(0.);
  if (omega0_idm_dr != 0. || omega0_idr != 0.) {
    // Re-homed from the monolith idm/idr parse block: an IDM_DR component
    // without any IDR density is unphysical (the interaction needs a partner).
    class_test(omega0_idm_dr > 0. && omega0_idr == 0.,
               "You have requested interacting DM with DR, this requires a non-zero density of "
               "interacting DR. Please set either N_idr or xi_idr");

    const double T_idr_local = (ctx.coupled_inputs && ctx.coupled_inputs->T_idr)
                                   ? *ctx.coupled_inputs->T_idr
                                   : 0.;

    const int l_max_idr_local = ctx.ppr->l_max_idr;

    // ── Authoritative parse for IDM/IDR interaction parameters.  This is the
    //    sole site that reads a_idm_dr/nindex_idm_dr/m_idm (onto the IDM_DR
    //    child) and b_idr/idr_nature/alpha_idm_dr/beta_idr (onto the IDR
    //    child).  Thermodynamics and perturbation modules consume these values
    //    via the species' typed accessors. ──
    int input_verbose = 0;
    input_verbose     = ctx.pfc->get_or("input_verbose", input_verbose);
    const double h2   = ctx.pba->h * ctx.pba->h;

    // a_idm_dr / a_dark / Gamma_0_nadm — at most one may be set.
    double a_idm_dr      = 0.;
    double nindex_idm_dr = 4.;  // thermo struct default
    double m_idm         = 1.e11;
    double b_idr         = 0.;
    int idr_nature       = idr_free_streaming;  // perturbs struct default (== 0)

    double a_param   = 0.;
    double a_dark    = 0.;
    double gamma0    = 0.;
    auto a_param_opt = ctx.pfc->get<double>("a_idm_dr");
    auto a_dark_opt  = ctx.pfc->get<double>("a_dark");
    auto gamma0_opt  = ctx.pfc->get<double>("Gamma_0_nadm");
    const bool f_a   = a_param_opt.has_value();
    const bool f_ad  = a_dark_opt.has_value();
    const bool f_g   = gamma0_opt.has_value();
    if (f_a) {
      a_param = *a_param_opt;
    }
    if (f_ad) {
      a_dark = *a_dark_opt;
    }
    if (f_g) {
      gamma0 = *gamma0_opt;
    }
    class_test_severe(((int) f_a + (int) f_ad + (int) f_g) >= 2,
                      "In input file, you can only enter one of a_idm_dr, a_dark or Gamma_0_nadm, "
                      "choose one");

    if (f_a) {
      a_idm_dr = a_param;
      if (input_verbose > 1) {
        printf(
            "You passed a_idm_dr = a_dark = %e, this is equivalent to Gamma_0_nadm = %e in the "
            "NADM notation. \n",
            a_param,
            a_param * (4. / 3.) * (h2 * omega0_idr));
      }
    }
    else if (f_ad) {
      a_idm_dr = a_dark;
      if (input_verbose > 1) {
        printf(
            "You passed a_dark = a_idm_dr = %e, this is equivalent to Gamma_0_nadm = %e in the "
            "NADM notation. \n",
            a_dark,
            a_dark * (4. / 3.) * (h2 * omega0_idr));
      }
    }
    else if (f_g) {
      a_idm_dr = gamma0 * (3. / 4.) / (h2 * omega0_idr);
      if (input_verbose > 1) {
        printf(
            "You passed Gamma_0_nadm = %e, this is equivalent to a_idm_dr = a_dark = %e in the "
            "ETHOS notation. \n",
            gamma0,
            a_idm_dr);
      }
    }

    if (f_g) {
      // If the user passed Gamma_0_nadm, assume they want nadm parameterisation.
      nindex_idm_dr = 0.;
      idr_nature    = idr_fluid;
      if (input_verbose > 1) {
        printf("NADM requested. Defaulting on nindex_idm_dr = %e and idr_nature = fluid \n",
               nindex_idm_dr);
      }
    }
    else {
      // nindex_dark / nindex_idm_dr — at most one may be set.
      double nd_dark       = 0.;
      double nd_idm        = 0.;
      auto nd_dark_opt     = ctx.pfc->get<double>("nindex_dark");
      auto nd_idm_opt      = ctx.pfc->get<double>("nindex_idm_dr");
      const bool h_nd_dark = nd_dark_opt.has_value();
      const bool h_nd_idm  = nd_idm_opt.has_value();
      if (h_nd_dark) {
        nd_dark = *nd_dark_opt;
      }
      if (h_nd_idm) {
        nd_idm = *nd_idm_opt;
      }
      class_test_severe(h_nd_dark && h_nd_idm,
                        "In input file, you can only enter one of nindex_dark, nindex_idm_dr, "
                        "choose one");
      if (h_nd_dark) {
        nindex_idm_dr = nd_dark;
      }
      if (h_nd_idm) {
        nindex_idm_dr = nd_idm;
      }

      if (auto nature_opt = ctx.pfc->get<std::string>("idr_nature")) {
        const std::string& nature = *nature_opt;
        if (nature.find("free_streaming") != std::string::npos ||
            nature.find("Free_Streaming") != std::string::npos ||
            nature.find("Free_streaming") != std::string::npos ||
            nature.find("FREE_STREAMING") != std::string::npos) {
          idr_nature = idr_free_streaming;
        }
        if (nature.find("fluid") != std::string::npos ||
            nature.find("Fluid") != std::string::npos ||
            nature.find("FLUID") != std::string::npos) {
          idr_nature = idr_fluid;
        }
      }
    }

    // m_idm / m_dm — at most one may be set.
    {
      double m1              = 0.;
      double m2              = 0.;
      auto m1_opt            = ctx.pfc->get<double>("m_idm");
      auto m2_opt            = ctx.pfc->get<double>("m_dm");
      const bool found_m_idm = m1_opt.has_value();
      const bool found_m_dm  = m2_opt.has_value();
      if (found_m_idm) {
        m1 = *m1_opt;
      }
      if (found_m_dm) {
        m2 = *m2_opt;
      }
      class_test_severe(found_m_idm && found_m_dm,
                        "In input file, you can only enter one of m_idm, m_dm, choose one");
      if (found_m_idm) {
        m_idm = m1;
      }
      if (found_m_dm) {
        m_idm = m2;
      }
    }

    // b_dark / b_idr — at most one may be set.
    {
      double b1               = 0.;
      double b2               = 0.;
      auto b1_opt             = ctx.pfc->get<double>("b_dark");
      auto b2_opt             = ctx.pfc->get<double>("b_idr");
      const bool found_b_dark = b1_opt.has_value();
      const bool found_b_idr  = b2_opt.has_value();
      if (found_b_dark) {
        b1 = *b1_opt;
      }
      if (found_b_idr) {
        b2 = *b2_opt;
      }
      class_test_severe(found_b_dark && found_b_idr,
                        "In input file, you can only enter one of b_dark, b_idr, choose one");
      if (found_b_dark) {
        b_idr = b1;
      }
      if (found_b_idr) {
        b_idr = b2;
      }
    }

    // Number of l>=2 angular coefficients (one per multipole l = 2..l_max_idr).
    // Clamp at 0: l_max_idr <= 1 means no such multipoles, so the coefficient
    // arrays are empty (guards the (l_max_idr - 1) int->size_t underflow).
    const int n_idr_coeff = (ctx.ppr->l_max_idr > 1) ? ctx.ppr->l_max_idr - 1 : 0;

    // alpha_idm_dr / alpha_dark — list, default 1.5, resized to n_idr_coeff.
    std::vector<double> alpha_idm_dr;
    {
      auto alpha = ctx.pfc->get<std::vector<double>>("alpha_idm_dr");
      if (!alpha) {
        alpha = ctx.pfc->get<std::vector<double>>("alpha_dark");
      }
      if (alpha) {
        alpha_idm_dr           = *alpha;
        const int entries_read = static_cast<int>(alpha_idm_dr.size());
        if (entries_read != n_idr_coeff) {
          alpha_idm_dr.resize(n_idr_coeff, alpha_idm_dr[entries_read - 1]);
        }
      }
      else {
        alpha_idm_dr.assign(n_idr_coeff, 1.5);
      }
    }

    // beta_idr / beta_dark — list, default 1.5, resized to n_idr_coeff.
    std::vector<double> beta_idr;
    {
      auto beta = ctx.pfc->get<std::vector<double>>("beta_idr");
      if (!beta) {
        beta = ctx.pfc->get<std::vector<double>>("beta_dark");
      }
      if (beta) {
        beta_idr               = *beta;
        const int entries_read = static_cast<int>(beta_idr.size());
        if (entries_read != n_idr_coeff) {
          beta_idr.resize(n_idr_coeff, beta_idr[entries_read - 1]);
        }
      }
      else {
        beta_idr.assign(n_idr_coeff, 1.5);
      }
    }

    result.push_back({"IDM_DR_IDR",
                      std::make_unique<IDM_DR_IDR_Species>(*ctx.pba,
                                                           omega0_idm_dr,
                                                           omega0_idr,
                                                           T_idr_local,
                                                           l_max_idr_local,
                                                           a_idm_dr,
                                                           nindex_idm_dr,
                                                           m_idm,
                                                           b_idr,
                                                           idr_nature,
                                                           std::move(alpha_idm_dr),
                                                           std::move(beta_idr))});
  }
  return result;
}

// ── MarkUsedInSources ─────────────────────────────────────────────────────────

void IDM_DR_IDR_Species::MarkUsedInSources(const BaseSpecies::PerturbLayout& base,
                                           const perturb_workspace* ppw,
                                           int* used_in_sources) const {
  const auto& idr_lay = idr_layout(base);
  /* IDM_DR_IDR has no tensor-mode slots; idx_l3 < 0 also when TCA is on.
     index_ap_rsa_idr and index_ap_tca_idm_dr are only defined in scalar mode,
     so we must not access them in tensor/vector mode. */
  if (idr_lay.idx_l3 < 0) {
    return;
  }
  /* IDR l>=3 multipoles not needed in sources when rsa_idr is off, idr is
     free-streaming, and tca_idm_dr is off. */
  if (ppw->approx[ppw->index_ap_rsa_idr] != static_cast<int>(rsa_idr_off)) {
    return;
  }
  if (idr_->idr_nature() != idr_free_streaming) {
    return;
  }
  if (ppw->approx[ppw->index_ap_tca_idm_dr] != static_cast<int>(tca_idm_dr_off)) {
    return;
  }

  for (int idx = idr_lay.idx_l3; idx <= idr_lay.idx_delta + idr_lay.l_max; ++idx) {
    used_in_sources[idx] = 0;
  }
}
