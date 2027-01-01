#include "ppf_fluid.h"

#include "background_module.h"
#include "perturbations_module.h"

PpfFluid::PpfFluid(const background& pba,
                   double omega0_fld,
                   equation_of_state fluid_eos,
                   double w0_fld,
                   double wa_fld,
                   double cs2_fld,
                   double Delta_pede,
                   double c_gamma_over_c_fld)
    : FluidSpecies(pba, omega0_fld, fluid_eos, w0_fld, wa_fld, cs2_fld, Delta_pede),
      c_gamma_over_c_fld_(c_gamma_over_c_fld) {}

void PpfFluid::RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                           perturb_vector* /*pv*/,
                                           const precision* /*ppr*/,
                                           int& index_pt,
                                           const perturb_workspace* /*ppw*/,
                                           possible_gauges /*gauge*/) {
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
  const perturb_workspace* ppw = ctx.ppw;
  const double* pvecback       = ppw->pvecback.data();
  const double rho             = Rho(pvecback);
  const double one_plus_w      = 1. + W(pvecback);
  /* with the shift to the N-body gauge, as DeltaThetaSpecies::FillSources */
  ctx.SetSource(index_tp_delta_,
                ppw->delta_rho_ppf / rho +
                    3. * ctx.a_prime_over_a * one_plus_w * ctx.theta_over_k2);
  ctx.SetSource(index_tp_theta_, ppw->rho_plus_p_theta_ppf / one_plus_w / rho + ctx.theta_shift);
}

void PpfFluid::AddPerturbationOutput(OutputTable& row,
                                     const BaseSpecies::PerturbLayout& base,
                                     double /*tau*/,
                                     const double* /*y*/,
                                     const PerturbationsModule& /*mod*/,
                                     const perturb_workspace* ppw) const {
  row.Set("delta_rho_fld", ppw->delta_rho_ppf);
  row.Set("rho_plus_p_theta_fld", ppw->rho_plus_p_theta_ppf);
  row.Set("delta_p_fld", ppw->delta_p_ppf);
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
  const double* pvecback = ppw->pvecback.data();
  const auto& layout     = static_cast<const PerturbLayout&>(
      *ppw->pv->species_layouts[collection_index_]);
  Close({Rho(pvecback), P(pvecback), PPrime(a, pvecback[bgm_->index_bg_H_], nullptr, pvecback)},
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
