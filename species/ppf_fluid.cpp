#include "ppf_fluid.h"

#include "background_module.h"
#include "perturbations_module.h"

PpfFluid::PpfFluid(const background& pba,
                   double omega0_fld,
                   equation_of_state fluid_eos,
                   double w0_fld,
                   double wa_fld,
                   double cs2_fld,
                   double Omega_EDE,
                   double Delta_pede,
                   double c_gamma_over_c_fld)
    : FluidSpecies(pba, omega0_fld, fluid_eos, w0_fld, wa_fld, cs2_fld, Omega_EDE, Delta_pede),
      c_gamma_over_c_fld_(c_gamma_over_c_fld) {}

void PpfFluid::RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                           perturb_vector* /*pv*/,
                                           const precision* /*ppr*/,
                                           int& index_pt,
                                           const perturb_workspace* /*ppw*/,
                                           int /*gauge*/) {
  auto& layout = static_cast<PerturbLayout&>(base);
  class_define_index(layout.idx_Gamma, true, index_pt, 1);
}

void PpfFluid::PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                             double /*tau*/,
                             const double* /*y*/,
                             double* dy,
                             const perturb_parameters_and_workspace& ppaw) const {
  const auto& layout   = static_cast<const PerturbLayout&>(base);
  dy[layout.idx_Gamma] = ppaw.ppw->Gamma_prime_ppf;
}

void PpfFluid::FillSources(const BaseSpecies::PerturbLayout& /*base*/,
                           const double* /*y*/,
                           const double* /*dy*/,
                           PerturbSourceContext& ctx) const {
  PerturbationsModule* p_mod = ctx.p_mod;
  perturb_workspace* ppw     = ctx.ppw;
  const double* pvecback     = ppw->pvecback.data();
  if (ctx.index_md != p_mod->index_md_scalars_) {
    return;
  }

  if (index_tp_delta_ >= 0) {
    const double w_fld     = W(pvecback);
    const double delta_fld = ppw->delta_rho_ppf / Rho(pvecback);
    p_mod->SetSourceValue(ctx.index_md,
                          ctx.index_ic,
                          index_tp_delta_,
                          ctx.index_tau,
                          ctx.index_k,
                          delta_fld + 3. * ctx.a_prime_over_a * (1. + w_fld) * ctx.theta_over_k2);
  }
  if (index_tp_theta_ >= 0) {
    const double w_fld     = W(pvecback);
    const double theta_fld = ppw->rho_plus_p_theta_ppf / (1. + w_fld) / Rho(pvecback);
    p_mod->SetSourceValue(ctx.index_md,
                          ctx.index_ic,
                          index_tp_theta_,
                          ctx.index_tau,
                          ctx.index_k,
                          theta_fld + ctx.theta_shift);
  }
}

void PpfFluid::AddPerturbationOutput(OutputTable& row,
                                     const BaseSpecies::PerturbLayout& base,
                                     double /*tau*/,
                                     const double* /*y*/,
                                     const PerturbationsModule& /*mod*/,
                                     const perturb_workspace* ppw) const {
  double delta_rho_fld        = 0.;
  double rho_plus_p_theta_fld = 0.;
  double delta_p_fld          = 0.;
  delta_rho_fld               = ppw->delta_rho_ppf;
  rho_plus_p_theta_fld        = ppw->rho_plus_p_theta_ppf;
  delta_p_fld                 = ppw->delta_p_ppf;
  row.Set("delta_rho_fld", delta_rho_fld);
  row.Set("rho_plus_p_theta_fld", rho_plus_p_theta_fld);
  row.Set("delta_p_fld", delta_p_fld);
}

void PpfFluid::CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                             const BaseSpecies::PerturbLayout& new_base,
                                             const double* old_y,
                                             double* new_y,
                                             const PerturbSwitchContext& /*ctx*/) const {
  const auto& old_l = static_cast<const PerturbLayout&>(old_base);
  const auto& new_l = static_cast<const PerturbLayout&>(new_base);
  if (old_l.idx_Gamma >= 0 && new_l.idx_Gamma >= 0) {
    new_y[new_l.idx_Gamma] = old_y[old_l.idx_Gamma];
  }
}

void PpfFluid::ComputePpf(double k,
                          double a,
                          double a_prime_over_a,
                          const precision* ppr,
                          const double* y,
                          perturb_workspace* ppw) const {
  double w_fld;
  double dw_over_da_fld;
  double integral_fld;
  ComputeWFld(a, &w_fld, &dw_over_da_fld, &integral_fld);
  const double rho     = Rho(ppw->pvecback.data());
  const double p       = w_fld * rho;
  const double w_prime = dw_over_da_fld * a_prime_over_a * a;
  const double p_prime = w_prime * rho - 3 * a_prime_over_a * (1 + w_fld) * p;
  const auto& layout   = static_cast<const PerturbLayout&>(
      *ppw->pv->species_layouts[collection_index_]);
  Close({rho, p, p_prime},
        y[layout.idx_Gamma],
        cs2_fld_,
        c_gamma_over_c_fld_,
        k,
        a,
        a_prime_over_a,
        ppr,
        y,
        *bgm_,
        ppw);
}
