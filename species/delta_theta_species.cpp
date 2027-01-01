#include "delta_theta_species.h"

#include "background.h"
#include "perturbations.h"

void DeltaThetaSpecies::RegisterTransferSourceIndices(int& index_tp,
                                                      const SourceRequestContext& ctx) {
  class_define_index(index_tp_delta_, ctx.wants_density, index_tp, 1);
  class_define_index(index_tp_theta_, ctx.wants_velocity, index_tp, 1);
}

void DeltaThetaSpecies::RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                                    perturb_vector* /*pv*/,
                                                    const precision* /*ppr*/,
                                                    int& index_pt,
                                                    const perturb_workspace* /*ppw*/,
                                                    possible_gauges /*gauge*/) {
  auto& layout = static_cast<PerturbLayout&>(base);
  class_define_index(layout.idx_delta, true, index_pt, 1);
  class_define_index(layout.idx_theta, true, index_pt, 1);
}

void DeltaThetaSpecies::PerturbSynchronousToNewtonian(const BaseSpecies::PerturbLayout& base,
                                                      double* y,
                                                      const PerturbIcContext& ctx) {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  ApplyFluidLikeNewtonianShift(y,
                               layout.idx_delta,
                               layout.idx_theta,
                               ctx.ppw->pvecback.data(),
                               ctx);
}

void DeltaThetaSpecies::CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                                      const BaseSpecies::PerturbLayout& new_base,
                                                      const double* old_y,
                                                      double* new_y,
                                                      const PerturbSwitchContext& /*ctx*/) const {
  const auto& old_l = static_cast<const PerturbLayout&>(old_base);
  const auto& new_l = static_cast<const PerturbLayout&>(new_base);
  if (old_l.idx_delta >= 0 && new_l.idx_delta >= 0) {
    new_y[new_l.idx_delta] = old_y[old_l.idx_delta];
  }
  if (old_l.idx_theta >= 0 && new_l.idx_theta >= 0) {
    new_y[new_l.idx_theta] = old_y[old_l.idx_theta];
  }
}

void DeltaThetaSpecies::FillSources(const BaseSpecies::PerturbLayout& base,
                                    const double* y,
                                    const double* /*dy*/,
                                    PerturbSourceContext& ctx) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  const double theta = (layout.idx_theta >= 0) ? y[layout.idx_theta] : 0.;
  const double R     = RhoPrimeOverRho(ctx.ppw->pvecback.data(), ctx.a_prime_over_a);
  /* theta_over_k2 and theta_shift take them to the N-body gauge (zero unless it is asked for) */
  ctx.SetSource(index_tp_delta_, y[layout.idx_delta] - R * ctx.theta_over_k2);
  ctx.SetSource(index_tp_theta_, theta + ctx.theta_shift);
}

void DeltaThetaSpecies::AddTransferOutput(OutputTable& row,
                                          const double* tk,
                                          const PerturbationsModule& /*mod*/,
                                          file_format fmt,
                                          TransferColumnSection section) const {
  AddDeltaThetaColumns(row, tk, fmt, section, index_tp_delta_, index_tp_theta_, label_);
}

void DeltaThetaSpecies::AddPerturbationOutput(OutputTable& row,
                                              const BaseSpecies::PerturbLayout& base,
                                              double /*tau*/,
                                              const double* y,
                                              const PerturbationsModule& mod,
                                              const perturb_workspace* ppw) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  double delta       = y[layout.idx_delta];
  double theta       = (layout.idx_theta >= 0) ? y[layout.idx_theta] : 0.;
  ToNewtonianGauge(delta, theta, mod, ppw);
  row.Set("delta_" + label_, delta);
  row.Set("theta_" + label_, theta);
}
