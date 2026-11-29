#include "idm_ide_species.h"

#include <cmath>
#include <memory>

#include "background.h"
#include "background_module.h"
#include "errors.h"
#include "parser.h"
#include "perturbations.h"
#include "perturbations_module.h"

// ── Closed-form background and the dark-energy attractor ──────────────────────

double IdmIdeBackground::RhoIde(double a) const {
  return Omega_ide * H0 * H0 * std::pow(a, N() - 3.);
}

double IdmIdeBackground::RhoIdm(double a) const {
  /* rho_idm a^3 = rho_idm,0 + xi rho_ide,0 (a^n - 1)/n, the integral of xi rho_ide a^3 over ln a;
     (a^n - 1)/n through expm1, and ln a at n = 0 */
  const double n         = N();
  const double ln_a      = std::log(a);
  const double exchanged = (n != 0.) ? std::expm1(n * ln_a) / n : ln_a;
  return (Omega_idm + xi * Omega_ide * exchanged) * H0 * H0 / (a * a * a);
}

IdmIdeBackground IdmIdeBackground::FromClosure(
    double S, double Omega_idm_eff, double xi, double w, double H0) {
  IdmIdeBackground bg;
  bg.xi        = xi;
  bg.w         = w;
  bg.H0        = H0;
  bg.Omega_ide = (S - Omega_idm_eff) * bg.N() / (-3. * w);
  bg.Omega_idm = S - bg.Omega_ide;
  return bg;
}

void IdeAttractorCoefficients(double w, double xi, double& A, double& B) {
  /* 14 + 2w - 12w^2 - 7xi + 3w xi, factored: near w = -1 the first three terms cancel to 1 + w */
  const double D = (1. + w) * (14. - 12. * w) + xi * (3. * w - 7.);
  B              = -(1. + w + xi / 3.) / D;
  A              = B * (1. + w - 2. * xi);
}

// ── Dark matter ───────────────────────────────────────────────────────────────

void InteractingDarkMatterSpecies::RegisterBackgroundIndices(int& index_bg) {
  class_define_index(index_bg_rho_, true, index_bg, 1);
}

void InteractingDarkMatterSpecies::ComputeBackground(double a,
                                                     const double* /*pvecback_B*/,
                                                     double* pvecback) {
  pvecback[index_bg_rho_] = bg_.RhoIdm(a);
}

double InteractingDarkMatterSpecies::RhoPrimeOverRho(const double* pvecback,
                                                     double a_prime_over_a) const {
  const double a = pvecback[bgm_->index_bg_a_];
  return a_prime_over_a * (-3. + bg_.xi * bg_.RhoIde(a) / pvecback[index_bg_rho_]);
}

void InteractingDarkMatterSpecies::AddBackgroundOutput(OutputTable& row,
                                                       const double* pvecback) const {
  row.Set("(.)rho_idm", pvecback[index_bg_rho_]);
}

void InteractingDarkMatterSpecies::RegisterTransferSourceIndices(int& index_tp,
                                                                 const SourceRequestContext& ctx) {
  class_define_index(index_tp_delta_, ctx.wants_density, index_tp, 1);
  class_define_index(index_tp_theta_,
                     ctx.wants_velocity &&
                         ctx.gauge != static_cast<int>(possible_gauges::synchronous),
                     index_tp,
                     1);
}

void InteractingDarkMatterSpecies::RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                                               perturb_vector* /*pv*/,
                                                               const precision* /*ppr*/,
                                                               int& index_pt,
                                                               const perturb_workspace* /*ppw*/,
                                                               int gauge) {
  auto& layout = static_cast<PerturbLayout&>(base);
  class_define_index(layout.idx_delta, true, index_pt, 1);
  class_define_index(layout.idx_theta,
                     gauge == static_cast<int>(possible_gauges::newtonian),
                     index_pt,
                     1);
}

void InteractingDarkMatterSpecies::PerturbDerivs(
    const BaseSpecies::PerturbLayout& base,
    double /*tau*/,
    const double* y,
    double* dy,
    const perturb_parameters_and_workspace& ppaw) const {
  const auto& layout              = static_cast<const PerturbLayout&>(base);
  const PerturbScalarContext& ctx = ppaw.ppw->scalar_ctx;
  if (layout.idx_theta >= 0) {
    dy[layout.idx_delta] = -(y[layout.idx_theta] + ctx.metric_continuity);
    dy[layout.idx_theta] = -ctx.a_prime_over_a * y[layout.idx_theta] + ctx.metric_euler;
  }
  else { /* synchronous: theta_idm = 0, the gauge is comoving with it */
    dy[layout.idx_delta] = -ctx.metric_continuity;
  }
}

BaseSpecies::StressEnergyContribution InteractingDarkMatterSpecies::StressEnergy(
    const BaseSpecies::PerturbLayout& base,
    const perturb_vector* /*pv*/,
    const double* y,
    const double* pvecback,
    const perturb_workspace* /*ppw*/) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  StressEnergyContribution se;
  se.rho              = pvecback[index_bg_rho_];
  se.delta_rho        = se.rho * y[layout.idx_delta];
  se.rho_plus_p_theta = (layout.idx_theta >= 0) ? se.rho * y[layout.idx_theta] : 0.;
  return se;
}

void InteractingDarkMatterSpecies::ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                                                          double* y,
                                                          const PerturbIcContext& ctx) {
  /* adiabatic, as CDM: the exchange term is xi rho_ide/rho_idm ~ a^(3 + |xi|) and absent at this
     order (IDM_IDE_Species refuses the isocurvature modes) */
  const auto& layout = static_cast<const PerturbLayout&>(base);
  if (ctx.index_ic != ctx.p_mod->index_ic_ad_) {
    return;
  }
  y[layout.idx_delta] = 3. / 4. * ctx.delta_g_ic;
  if (layout.idx_theta >= 0) {
    y[layout.idx_theta] = 0.;
  }
}

void InteractingDarkMatterSpecies::PerturbSynchronousToNewtonian(
    const BaseSpecies::PerturbLayout& base, double* y, const PerturbIcContext& ctx) {
  const auto& l = static_cast<const PerturbLayout&>(base);
  ApplyFluidLikeNewtonianShift(y, l.idx_delta, l.idx_theta, ctx.ppw->pvecback.data(), ctx);
}

void InteractingDarkMatterSpecies::CopyPerturbationsAcrossSwitch(
    const BaseSpecies::PerturbLayout& old_base,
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

void InteractingDarkMatterSpecies::FillSources(const BaseSpecies::PerturbLayout& base,
                                               const double* y,
                                               const double* /*dy*/,
                                               PerturbSourceContext& ctx) const {
  const auto& layout         = static_cast<const PerturbLayout&>(base);
  PerturbationsModule* p_mod = ctx.p_mod;
  if (ctx.index_md != p_mod->index_md_scalars_) {
    return;
  }
  if (index_tp_delta_ >= 0) {
    /* N-body gauge shift -(rho'/rho) theta/k^2, as CDM's +3 aH theta/k^2 */
    const double R = RhoPrimeOverRho(ctx.ppw->pvecback.data(), ctx.a_prime_over_a);
    p_mod->SetSourceValue(ctx.index_md,
                          ctx.index_ic,
                          index_tp_delta_,
                          ctx.index_tau,
                          ctx.index_k,
                          y[layout.idx_delta] - R * ctx.theta_over_k2);
  }
  if (index_tp_theta_ >= 0) {
    p_mod->SetSourceValue(ctx.index_md,
                          ctx.index_ic,
                          index_tp_theta_,
                          ctx.index_tau,
                          ctx.index_k,
                          y[layout.idx_theta] + ctx.theta_shift);
  }
}

void InteractingDarkMatterSpecies::AddTransferOutput(OutputTable& row,
                                                     const double* tk,
                                                     const PerturbationsModule& mod,
                                                     file_format fmt,
                                                     TransferColumnSection section) const {
  if (fmt != file_format::class_format) {
    return;
  }
  const perturbs* ppt = mod.GetPerturbs();
  if (section != TransferColumnSection::velocity && ppt->has_density_transfers &&
      index_tp_delta_ >= 0) {
    row.Set("d_idm", tk[index_tp_delta_]);
  }
  if (section != TransferColumnSection::density && ppt->has_velocity_transfers &&
      index_tp_theta_ >= 0) {
    row.Set("t_idm", tk[index_tp_theta_]);
  }
}

void InteractingDarkMatterSpecies::AddPerturbationOutput(OutputTable& row,
                                                         const BaseSpecies::PerturbLayout& base,
                                                         double /*tau*/,
                                                         const double* y,
                                                         const PerturbationsModule& mod,
                                                         const perturb_workspace* ppw) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  double delta       = y[layout.idx_delta];
  double theta       = (layout.idx_theta >= 0) ? y[layout.idx_theta] : 0.;
  if (mod.GetPerturbs()->gauge == possible_gauges::synchronous) {
    /* to the Newtonian gauge, as CDM */
    const double* pvecback  = ppw->pvecback.data();
    const double alpha      = ppw->pvecmetric[ppw->index_mt_alpha];
    const double aH         = pvecback[bgm_->index_bg_H_] * pvecback[bgm_->index_bg_a_];
    const double k          = ppw->scalar_ctx.k;
    delta                  += RhoPrimeOverRho(pvecback, aH) * alpha;
    theta                  += k * k * alpha;
  }
  row.Set("delta_idm", delta);
  row.Set("theta_idm", theta);
}

// ── Dark energy ───────────────────────────────────────────────────────────────

namespace {
/** The dark energy's rest-frame sound speed squared, as in 1910.09853. */
constexpr double kCs2Ide = 1.;
}  // namespace

void InteractingDarkEnergySpecies::RegisterBackgroundIndices(int& index_bg) {
  class_define_index(index_bg_rho_, true, index_bg, 1);
}

void InteractingDarkEnergySpecies::ComputeBackground(double a,
                                                     const double* /*pvecback_B*/,
                                                     double* pvecback) {
  pvecback[index_bg_rho_] = bg_.RhoIde(a);
}

double InteractingDarkEnergySpecies::PPrime(double a,
                                            double H,
                                            const double* /*pvecback_B*/,
                                            const double* pvecback) const {
  return bg_.w * RhoPrimeOverRho(pvecback, a * H) * pvecback[index_bg_rho_];
}

void InteractingDarkEnergySpecies::AddBackgroundOutput(OutputTable& row,
                                                       const double* pvecback) const {
  row.Set("(.)rho_ide", pvecback[index_bg_rho_]);
}

void InteractingDarkEnergySpecies::RegisterTransferSourceIndices(int& index_tp,
                                                                 const SourceRequestContext& ctx) {
  class_define_index(index_tp_delta_, ctx.wants_density, index_tp, 1);
  class_define_index(index_tp_theta_, ctx.wants_velocity, index_tp, 1);
}

void InteractingDarkEnergySpecies::RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                                               perturb_vector* /*pv*/,
                                                               const precision* /*ppr*/,
                                                               int& index_pt,
                                                               const perturb_workspace* /*ppw*/,
                                                               int /*gauge*/) {
  auto& layout = static_cast<PerturbLayout&>(base);
  class_define_index(layout.idx_delta, true, index_pt, 1);
  class_define_index(layout.idx_theta, true, index_pt, 1);
}

namespace {
/** The dark energy's own equations, linear in (delta, theta):
     delta' = dd delta + dt theta - (1+w) metric_continuity,   theta' = td delta + tt theta + metric_euler.
    A fluid with rest-frame sound speed c_s^2, constant w and rho'/rho = R has
    delta p/rho = c_s^2 delta - (c_s^2 - w) R theta/k^2, so (Valiviita et al. 0804.0232 eqs. 2.14-2.15
    with R in place of -3(1+w)aH)
     dd = -3aH(c_s^2 - w),   dt = -(1+w) + 3aH(c_s^2 - w) R/k^2,
     td = c_s^2 k^2/(1+w),    tt = -[4aH + (1 + c_s^2) R/(1+w)].
    At R = -3(1+w)aH this is FluidSpecies with constant w. One function for PerturbDerivs and
    PerturbDerivsDiagonal, so that the diagonal etd integrates is the one the right-hand side has. */
struct IdeCoefficients {
  double dd, dt, td, tt;
};
IdeCoefficients IdeFluidCoefficients(double w, double aH, double R, double k2) {
  const double one_plus_w = 1. + w;
  return {-3. * aH * (kCs2Ide - w),
          -one_plus_w + 3. * aH * (kCs2Ide - w) * R / k2,
          kCs2Ide * k2 / one_plus_w,
          -(4. * aH + (1. + kCs2Ide) * R / one_plus_w)};
}
}  // namespace

void InteractingDarkEnergySpecies::PerturbDerivs(
    const BaseSpecies::PerturbLayout& base,
    double /*tau*/,
    const double* y,
    double* dy,
    const perturb_parameters_and_workspace& ppaw) const {
  const auto& layout              = static_cast<const PerturbLayout&>(base);
  const PerturbScalarContext& ctx = ppaw.ppw->scalar_ctx;
  const double aH                 = ctx.a_prime_over_a;
  const IdeCoefficients c = IdeFluidCoefficients(bg_.w, aH, RhoPrimeOverRho(nullptr, aH), ctx.k2);
  const double delta      = y[layout.idx_delta];
  const double theta      = y[layout.idx_theta];
  dy[layout.idx_delta]    = c.dd * delta + c.dt * theta - (1. + bg_.w) * ctx.metric_continuity;
  dy[layout.idx_theta]    = c.td * delta + c.tt * theta + ctx.metric_euler;
}

void InteractingDarkEnergySpecies::PerturbDerivsDiagonal(
    const BaseSpecies::PerturbLayout& base,
    double /*tau*/,
    const double* /*y*/,
    double* diag,
    const perturb_parameters_and_workspace& ppaw) const {
  /* on the background the diagonal re-derives, not the last right-hand side's */
  const auto& layout     = static_cast<const PerturbLayout&>(base);
  const double* pvecback = ppaw.ppw->pvecback.data();
  const double aH        = pvecback[bgm_->index_bg_H_] * pvecback[bgm_->index_bg_a_];
  const IdeCoefficients c =
      IdeFluidCoefficients(bg_.w, aH, RhoPrimeOverRho(nullptr, aH), ppaw.ppw->scalar_ctx.k2);
  diag[layout.idx_delta] += c.dd;
  diag[layout.idx_theta] += c.tt;
}

BaseSpecies::StressEnergyContribution InteractingDarkEnergySpecies::StressEnergy(
    const BaseSpecies::PerturbLayout& base,
    const perturb_vector* /*pv*/,
    const double* y,
    const double* pvecback,
    const perturb_workspace* ppw) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  const double rho   = pvecback[index_bg_rho_];
  const double aH    = pvecback[bgm_->index_bg_H_] * pvecback[bgm_->index_bg_a_];
  StressEnergyContribution se;
  se.rho              = rho;
  se.p                = bg_.w * rho;
  se.delta_rho        = rho * y[layout.idx_delta];
  se.rho_plus_p_theta = (1. + bg_.w) * rho * y[layout.idx_theta];
  se.delta_p = kCs2Ide * se.delta_rho - (kCs2Ide - bg_.w) * RhoPrimeOverRho(pvecback, aH) * rho *
                                            y[layout.idx_theta] / ppw->scalar_ctx.k2;
  return se;
}

void InteractingDarkEnergySpecies::ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                                                          double* y,
                                                          const PerturbIcContext& ctx) {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  if (ctx.index_ic != ctx.p_mod->index_ic_ad_) {
    return;
  }
  double A = 0.;
  double B = 0.;
  IdeAttractorCoefficients(bg_.w, bg_.xi, A, B);
  /* h = C (k tau)^2 in the conventions of Ma & Bertschinger; delta_g = -(2/3) C (k tau)^2 */
  const double C      = ctx.ppr->curvature_ini * ctx.s2_squared / 2.;
  y[layout.idx_delta] = A * C * ctx.ktau_two;
  y[layout.idx_theta] = B * C * ctx.k * ctx.ktau_three;
}

void InteractingDarkEnergySpecies::PerturbSynchronousToNewtonian(
    const BaseSpecies::PerturbLayout& base, double* y, const PerturbIcContext& ctx) {
  const auto& l = static_cast<const PerturbLayout&>(base);
  ApplyFluidLikeNewtonianShift(y, l.idx_delta, l.idx_theta, ctx.ppw->pvecback.data(), ctx);
}

void InteractingDarkEnergySpecies::CopyPerturbationsAcrossSwitch(
    const BaseSpecies::PerturbLayout& old_base,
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

void InteractingDarkEnergySpecies::FillSources(const BaseSpecies::PerturbLayout& base,
                                               const double* y,
                                               const double* /*dy*/,
                                               PerturbSourceContext& ctx) const {
  const auto& layout         = static_cast<const PerturbLayout&>(base);
  PerturbationsModule* p_mod = ctx.p_mod;
  if (ctx.index_md != p_mod->index_md_scalars_) {
    return;
  }
  if (index_tp_delta_ >= 0) {
    /* N-body gauge shift -(rho'/rho) theta/k^2, as the fluid's +3(1+w) aH theta/k^2 */
    const double R = RhoPrimeOverRho(nullptr, ctx.a_prime_over_a);
    p_mod->SetSourceValue(ctx.index_md,
                          ctx.index_ic,
                          index_tp_delta_,
                          ctx.index_tau,
                          ctx.index_k,
                          y[layout.idx_delta] - R * ctx.theta_over_k2);
  }
  if (index_tp_theta_ >= 0) {
    p_mod->SetSourceValue(ctx.index_md,
                          ctx.index_ic,
                          index_tp_theta_,
                          ctx.index_tau,
                          ctx.index_k,
                          y[layout.idx_theta] + ctx.theta_shift);
  }
}

void InteractingDarkEnergySpecies::AddTransferOutput(OutputTable& row,
                                                     const double* tk,
                                                     const PerturbationsModule& mod,
                                                     file_format fmt,
                                                     TransferColumnSection section) const {
  if (fmt != file_format::class_format) {
    return;
  }
  const perturbs* ppt = mod.GetPerturbs();
  if (section != TransferColumnSection::velocity && ppt->has_density_transfers &&
      index_tp_delta_ >= 0) {
    row.Set("d_ide", tk[index_tp_delta_]);
  }
  if (section != TransferColumnSection::density && ppt->has_velocity_transfers &&
      index_tp_theta_ >= 0) {
    row.Set("t_ide", tk[index_tp_theta_]);
  }
}

void InteractingDarkEnergySpecies::AddPerturbationOutput(OutputTable& row,
                                                         const BaseSpecies::PerturbLayout& base,
                                                         double /*tau*/,
                                                         const double* y,
                                                         const PerturbationsModule& mod,
                                                         const perturb_workspace* ppw) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  double delta       = y[layout.idx_delta];
  double theta       = y[layout.idx_theta];
  if (mod.GetPerturbs()->gauge == possible_gauges::synchronous) {
    const double* pvecback  = ppw->pvecback.data();
    const double alpha      = ppw->pvecmetric[ppw->index_mt_alpha];
    const double aH         = pvecback[bgm_->index_bg_H_] * pvecback[bgm_->index_bg_a_];
    const double k          = ppw->scalar_ctx.k;
    delta                  += RhoPrimeOverRho(pvecback, aH) * alpha;
    theta                  += k * k * alpha;
  }
  row.Set("delta_ide", delta);
  row.Set("theta_ide", theta);
}

// ── The sector ────────────────────────────────────────────────────────────────

IDM_IDE_Species::IDM_IDE_Species(const IdmIdeBackground& bg)
    : CompositeSpecies("IDM_IDE", EnergyType::Other), bg_(bg) {
  auto idm = std::make_unique<InteractingDarkMatterSpecies>(bg);
  auto ide = std::make_unique<InteractingDarkEnergySpecies>(bg);
  idm_     = idm.get();
  ide_     = ide.get();
  children_.push_back(std::move(idm));  // kIdm
  children_.push_back(std::move(ide));  // kIde
}

void IDM_IDE_Species::AddBackgroundOutput(OutputTable& row, const double* pvecback) const {
  for (const auto& c : children_) {
    c->AddBackgroundOutput(row, pvecback);
  }
}

void IDM_IDE_Species::AddCouplingDerivs(double /*tau*/,
                                        const double* y,
                                        double* dy,
                                        const perturb_parameters_and_workspace& ppaw) const {
  const perturb_workspace* ppw    = ppaw.ppw;
  const PerturbScalarContext& ctx = ppw->scalar_ctx;
  const auto& my                  = static_cast<const CompositeSpecies::PerturbLayout&>(
      *ppw->pv->species_layouts[collection_index_]);
  const auto& idm = static_cast<const InteractingDarkMatterSpecies::PerturbLayout&>(
      *my.child_layouts[kIdm]);
  const auto& ide = static_cast<const InteractingDarkEnergySpecies::PerturbLayout&>(
      *my.child_layouts[kIde]);
  if (idm.idx_delta < 0 || ide.idx_delta < 0) {
    return;
  }

  const double* pvecback = ppw->pvecback.data();
  const double aH        = ctx.a_prime_over_a;
  const double xi        = bg_.xi;
  /* the perturbation of the expansion rate in Q = xi H rho_ide, from the velocity of everything:
     theta_T/3 + h'/6 in synchronous gauge, theta_T/3 - phi' in Newtonian gauge */
  const double theta_T = ppw->rho_plus_p_theta / ppw->rho_plus_p_tot;
  const double dH      = (theta_T + ctx.metric_continuity) / 3.;
  const double ratio   = ide_->Rho(pvecback) / idm_->Rho(pvecback);

  /* (aQ/rho)(delta Q/Q - delta) for each, with delta Q/Q = delta_ide + dH/aH, and the momentum
     the dark energy receives with the energy, which moves at the dark-matter velocity */
  dy[idm.idx_delta] += xi * ratio * (aH * (y[ide.idx_delta] - y[idm.idx_delta]) + dH);
  dy[ide.idx_delta] -= xi * dH;
  if (idm.idx_theta >= 0) {
    dy[ide.idx_theta] -= xi * aH * y[idm.idx_theta] / (1. + bg_.w);
  }
}

// ── Factory ───────────────────────────────────────────────────────────────────

std::vector<Named> IDM_IDE_Species::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;
  const auto Omega_eff = ctx.pfc->get<double>("Omega_idm_eff");
  const auto omega_eff = ctx.pfc->get<double>("omega_idm_eff");
  if (!Omega_eff && !omega_eff) {
    return result;
  }
  class_test_severe(Omega_eff && omega_eff,
                    "In input file, you can only enter one of Omega_idm_eff or omega_idm_eff, "
                    "choose one");
  /* The sector's dark energy closes the budget (InputModule sets ClosureSpecies::
     InteractingDarkEnergy whenever the sector is present), so it is built in Pass 2 of
     ConstructSpecies, from the closure value: Pass 1 has none. */
  if (!ctx.omega0_closure_override.has_value()) {
    return result;
  }

  const double h             = ctx.pba->h;
  const double Omega_idm_eff = Omega_eff ? *Omega_eff : *omega_eff / (h * h);
  const double xi            = ctx.pfc->get_or("xi_ide", 0.);
  const double w             = ctx.pfc->get_or("w_ide", kDefaultW);

  /* NUMERIC errors (class_test): a sampler rejects the point */
  class_test(w == -1., "w_ide = -1: the dark-energy perturbations divide by 1 + w");
  class_test(w >= 0., "w_ide = %g is not dark energy", w);
  class_test(xi * (1. + w) > 0.,
             "xi_ide = %g and 1 + w_ide = %g have the same sign: the dark-energy perturbations "
             "then grow without bound at early times (Gavela et al. 0901.1611)",
             xi,
             1. + w);
  class_test(xi >= -3. * w,
             "xi_ide = %g >= -3 w_ide: the dark-matter density would be negative in the past",
             xi);
  class_test(Omega_idm_eff <= 0., "Omega_idm_eff = %g must be positive", Omega_idm_eff);

  const IdmIdeBackground bg = IdmIdeBackground::FromClosure(*ctx.omega0_closure_override,
                                                            Omega_idm_eff,
                                                            xi,
                                                            w,
                                                            ctx.pba->H0);
  class_test(bg.Omega_ide <= 0.,
             "the interacting dark energy has Omega_ide = %g today: Omega_idm_eff = %g leaves no "
             "room for it in the budget",
             bg.Omega_ide,
             Omega_idm_eff);
  class_test(bg.Omega_idm <= 0.,
             "the interacting dark matter has Omega_idm = %g today (Omega_idm_eff = %g, xi_ide = "
             "%g): it has decayed away",
             bg.Omega_idm,
             Omega_idm_eff,
             xi);

  result.push_back({"IDM_IDE", std::make_unique<IDM_IDE_Species>(bg)});
  return result;
}
