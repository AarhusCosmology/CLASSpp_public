#include "idm_dr_idr_species.h"

#include <algorithm>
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

/* A part without density has neither sources nor columns. */
void IDM_DR_IDR_Species::RegisterTransferSourceIndices(int& index_tp,
                                                       const SourceRequestContext& ctx) {
  if (has_idm_dr()) {
    idm_dr_->RegisterTransferSourceIndices(index_tp, ctx);
  }
  if (has_idr()) {
    idr_->RegisterTransferSourceIndices(index_tp, ctx);
  }
}

void IDM_DR_IDR_Species::AddPerturbationOutput(OutputTable& row,
                                               const BaseSpecies::PerturbLayout& base,
                                               double tau,
                                               const double* y,
                                               const PerturbationsModule& mod,
                                               const perturb_workspace* ppw) const {
  if (has_idr()) {
    idr_->AddPerturbationOutput(row, idr_layout(base), tau, y, mod, ppw);
  }
  if (has_idm_dr()) {
    idm_dr_->AddPerturbationOutput(row, idm_dr_layout(base), tau, y, mod, ppw);
  }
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
    /* The self-interaction only damps the multipoles l >= 2. Far above the expansion rate they are
       zero whatever the rate is, and a larger one only makes the equations stiffer: capped, as for
       self-interacting neutrinos. What the cap leaves of the shear damps the waves by about
       (k/aH)^2 / 1e9. */
    const double dmu_idr = std::min(idr().b_idr() / idm_dr().a_idm_dr() * idr().GetOmega0() /
                                        idm_dr().GetOmega0() * dmu_idm_dr,
                                    1e9 * ctx.a_prime_over_a);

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

namespace {

/** A number with two names in the input, of which at most one may be used. */
double ReadOneOf(const FileContent& fc, const char* name, const char* alias, double fallback) {
  const auto value       = fc.get<double>(name);
  const auto alias_value = fc.get<double>(alias);
  class_test_severe(value && alias_value,
                    "In input file, you can only enter one of %s, %s, choose one",
                    name,
                    alias);
  return value.value_or(alias_value.value_or(fallback));
}

/** The n coefficients of the multipoles l = 2, 3, ... of a collision term: those of the input,
 *  the last one repeated or the surplus dropped, or 1.5 for all of them. */
std::vector<double> ReadCoefficients(const FileContent& fc,
                                     const char* name,
                                     const char* alias,
                                     int n) {
  auto values = fc.get<std::vector<double>>(name);
  if (!values) {
    values = fc.get<std::vector<double>>(alias);
  }
  if (values) {
    values->resize(n, values->back());
  }
  else {
    values.emplace(n, 1.5); /* n = 0 for a fluid with l_max_idr = 1 */
  }
  return *values;
}

}  // namespace

std::vector<Named> IDM_DR_IDR_Species::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;
  // Read both slots from the resolved coupled-species budget.  Missing budget
  // (shooting-guess fallback) or both slots absent → composite is absent.
  if (!ctx.omega_budget) {
    return result;
  }
  const double omega0_idm_dr = ctx.omega_budget->idm_dr.value_or(0.);
  const double omega0_idr    = ctx.omega_budget->idr.value_or(0.);
  if (omega0_idm_dr == 0. && omega0_idr == 0.) {
    return result;
  }
  // Re-homed from the monolith idm/idr parse block: an IDM_DR component
  // without any IDR density is unphysical (the interaction needs a partner).
  class_test(omega0_idm_dr > 0. && omega0_idr == 0.,
             "You have requested interacting DM with DR, this requires a non-zero density of "
             "interacting DR. Please set either N_idr or xi_idr");

  const double T_idr = ctx.coupled_inputs ? ctx.coupled_inputs->T_idr.value_or(0.) : 0.;

  // ── Authoritative parse for IDM/IDR interaction parameters.  This is the
  //    sole site that reads a_idm_dr/nindex_idm_dr/m_idm (onto the IDM_DR
  //    child) and b_idr/idr_nature/alpha_idm_dr/beta_idr (onto the IDR
  //    child).  Thermodynamics and perturbation modules consume these values
  //    via the species' typed accessors. ──
  const int input_verbose = ctx.pfc->get_or("input_verbose", 0);
  const double h2         = ctx.pba->h * ctx.pba->h;

  // a_idm_dr / a_dark / Gamma_0_nadm — at most one may be set.
  const auto a_param = ctx.pfc->get<double>("a_idm_dr");
  const auto a_dark  = ctx.pfc->get<double>("a_dark");
  const auto gamma0  = ctx.pfc->get<double>("Gamma_0_nadm");
  class_test_severe(n_present(a_param, a_dark, gamma0) > 1,
                    "In input file, you can only enter one of a_idm_dr, a_dark or Gamma_0_nadm, "
                    "choose one");
  const double a_to_gamma = (4. / 3.) * (h2 * omega0_idr);
  double a_idm_dr         = 0.;
  if (a_param || a_dark) {
    a_idm_dr = a_param.value_or(a_dark.value_or(0.));
    if (input_verbose > 1) {
      printf(
          "You passed a_idm_dr = a_dark = %e, this is equivalent to Gamma_0_nadm = %e in the "
          "NADM notation. \n",
          a_idm_dr,
          a_idm_dr * a_to_gamma);
    }
  }
  else if (gamma0) {
    a_idm_dr = *gamma0 * (3. / 4.) / (h2 * omega0_idr);
    if (input_verbose > 1) {
      printf(
          "You passed Gamma_0_nadm = %e, this is equivalent to a_idm_dr = a_dark = %e in the "
          "ETHOS notation. \n",
          *gamma0,
          a_idm_dr);
    }
  }

  double nindex_idm_dr = 4.;                  // thermo struct default
  int idr_nature       = idr_free_streaming;  // perturbs struct default (== 0)
  if (gamma0) {
    // If the user passed Gamma_0_nadm, assume they want nadm parameterisation.
    nindex_idm_dr = 0.;
    idr_nature    = idr_fluid;
    if (input_verbose > 1) {
      printf("NADM requested. Defaulting on nindex_idm_dr = %e and idr_nature = fluid \n",
             nindex_idm_dr);
    }
  }
  else {
    nindex_idm_dr = ReadOneOf(*ctx.pfc, "nindex_dark", "nindex_idm_dr", nindex_idm_dr);

    if (auto nature_opt = ctx.pfc->get<std::string>("idr_nature")) {
      const std::string& nature = *nature_opt;
      if (contains_any(nature,
                       {"free_streaming", "Free_Streaming", "Free_streaming", "FREE_STREAMING"})) {
        idr_nature = idr_free_streaming;
      }
      if (contains_any(nature, {"fluid", "Fluid", "FLUID"})) {
        idr_nature = idr_fluid;
      }
    }
  }

  const double m_idm = ReadOneOf(*ctx.pfc, "m_idm", "m_dm", 1.e11);
  const double b_idr = ReadOneOf(*ctx.pfc, "b_dark", "b_idr", 0.);

  // Number of l>=2 angular coefficients (one per multipole l = 2..l_max_idr).
  // Clamp at 0: l_max_idr <= 1 means no such multipoles, so the coefficient
  // arrays are empty (guards the (l_max_idr - 1) int->size_t underflow).
  const int n_idr_coeff = std::max(ctx.ppr->l_max_idr - 1, 0);

  result.push_back({"IDM_DR_IDR",
                    std::make_unique<IDM_DR_IDR_Species>(*ctx.pba,
                                                         omega0_idm_dr,
                                                         omega0_idr,
                                                         T_idr,
                                                         ctx.ppr->l_max_idr,
                                                         a_idm_dr,
                                                         nindex_idm_dr,
                                                         m_idm,
                                                         b_idr,
                                                         idr_nature,
                                                         ReadCoefficients(*ctx.pfc,
                                                                          "alpha_idm_dr",
                                                                          "alpha_dark",
                                                                          n_idr_coeff),
                                                         ReadCoefficients(*ctx.pfc,
                                                                          "beta_idr",
                                                                          "beta_dark",
                                                                          n_idr_coeff))});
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
  if (ppw->approx[ppw->index_ap_rsa_idr] != static_cast<int>(rsa_idr_off) ||
      idr_->idr_nature() != idr_free_streaming ||
      ppw->approx[ppw->index_ap_tca_idm_dr] != static_cast<int>(tca_idm_dr_off)) {
    return;
  }

  std::ranges::fill_n(used_in_sources + idr_lay.idx_l3, idr_lay.l_max - 2, 0);
}
