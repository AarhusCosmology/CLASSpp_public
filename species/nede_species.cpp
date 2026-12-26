#include "nede_species.h"

#include <cmath>
#include <stdexcept>

#include "background.h"
#include "background_module.h"
#include "bisection.h"
#include "errors.h"
#include "nonfinite.h"
#include "parser.h"
#include "perturbations.h"
#include "perturbations_module.h"
#include "species_collection.h"
#include "species_input.h"

// ── The vacuum energy and its fluid ───────────────────────────────────────────

NEDEFluidSpecies::NEDEFluidSpecies(
    const background& pba, double f_NEDE, double w_NEDE, double H_star, double a_star)
    : BaseSpecies("NEDE_fluid", EnergyType::DarkEnergy), pba_(pba), w_NEDE_(w_NEDE),
      rho_star_(f_NEDE * H_star * H_star), a_star_(a_star) {}

double NEDEFluidSpecies::GetOmega0() const {
  return RhoAt(1.) / (pba_.H0 * pba_.H0);
}

std::optional<double> NEDEFluidSpecies::GetParam(const std::string& name) const {
  if (name == "z_star") {
    return 1. / a_star_ - 1.;
  }
  return std::nullopt;
}

void NEDEFluidSpecies::RegisterBackgroundIndices(int& index_bg) {
  class_define_index(index_bg_rho_, true, index_bg, 1);
}

void NEDEFluidSpecies::ComputeBackground(double a, const double* /*pvecback_B*/, double* pvecback) {
  pvecback[index_bg_rho_] = RhoAt(a);
}

double NEDEFluidSpecies::P(const double* pvecback) const {
  return WAt(pvecback[bgm_->index_bg_a_]) * pvecback[index_bg_rho_];
}

double NEDEFluidSpecies::PPrime(double a,
                                double H,
                                const double* /*pvecback_B*/,
                                const double* pvecback) const {
  /* p = w rho with w constant on either side, and rho' = -3 aH (1+w) rho. */
  const double w = WAt(a);
  return -3. * a * H * (1. + w) * w * pvecback[index_bg_rho_];
}

void NEDEFluidSpecies::AddBackgroundOutput(OutputTable& row, const double* pvecback) const {
  row.Set("(.)rho_NEDE", pvecback[index_bg_rho_]);
}

int NEDEFluidSpecies::ApproximationRegimeAt(int /*which*/,
                                            double /*k*/,
                                            const double* pvecback) const {
  return (pvecback[bgm_->index_bg_a_] < a_star_) ? kBeforeTransition : kAfterTransition;
}

void NEDEFluidSpecies::RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                                   perturb_vector* /*pv*/,
                                                   const precision* /*ppr*/,
                                                   int& index_pt,
                                                   const perturb_workspace* ppw,
                                                   int /*gauge*/) {
  auto& layout = static_cast<PerturbLayout&>(base);
  if (ApproximationRegime(ppw) == kAfterTransition) {
    class_define_index(layout.idx_delta, true, index_pt, 1);
    class_define_index(layout.idx_theta, true, index_pt, 1);
  }
}

void NEDEFluidSpecies::PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                                     double /*tau*/,
                                     const double* y,
                                     double* dy,
                                     const perturb_parameters_and_workspace& ppaw) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  if (layout.idx_delta < 0) {
    return;
  }
  /* A fluid with constant w and c_s^2 = w, so the non-adiabatic terms vanish. */
  const PerturbScalarContext& ctx = ppaw.ppw->scalar_ctx;
  const double w                  = w_NEDE_;
  dy[layout.idx_delta]            = -(1. + w) * (y[layout.idx_theta] + ctx.metric_continuity);
  dy[layout.idx_theta]            = -(1. - 3. * w) * ctx.a_prime_over_a * y[layout.idx_theta] +
                                    w * ctx.k2 / (1. + w) * y[layout.idx_delta] + ctx.metric_euler;
}

void NEDEFluidSpecies::PerturbSynchronousToNewtonian(const BaseSpecies::PerturbLayout& base,
                                                     double* y,
                                                     const PerturbIcContext& ctx) {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  ApplyFluidLikeNewtonianShift(y,
                               layout.idx_delta,
                               layout.idx_theta,
                               ctx.ppw->pvecback.data(),
                               ctx);
}

void NEDEFluidSpecies::CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                                     const BaseSpecies::PerturbLayout& new_base,
                                                     const double* old_y,
                                                     double* new_y,
                                                     const PerturbSwitchContext& /*ctx*/) const {
  const auto& old_layout = static_cast<const PerturbLayout&>(old_base);
  const auto& new_layout = static_cast<const PerturbLayout&>(new_base);
  if (old_layout.idx_delta >= 0 && new_layout.idx_delta >= 0) {
    new_y[new_layout.idx_delta] = old_y[old_layout.idx_delta];
    new_y[new_layout.idx_theta] = old_y[old_layout.idx_theta];
  }
}

BaseSpecies::StressEnergyContribution NEDEFluidSpecies::StressEnergy(
    const BaseSpecies::PerturbLayout& base,
    const perturb_vector* /*pv*/,
    const double* y,
    const double* pvecback,
    const perturb_workspace* /*ppw*/) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  StressEnergyContribution se;
  se.rho = Rho(pvecback);
  se.p   = P(pvecback);
  /* Before the transition NEDE is a cosmological constant. */
  if (layout.idx_delta >= 0) {
    se.delta_rho        = se.rho * y[layout.idx_delta];
    se.rho_plus_p_theta = (se.rho + se.p) * y[layout.idx_theta];
    se.delta_p          = w_NEDE_ * se.delta_rho;
  }
  return se;
}

// ── The composite ─────────────────────────────────────────────────────────────

NEDESpecies::NEDESpecies(std::unique_ptr<NEDEFluidSpecies> fluid,
                         std::unique_ptr<UltraLightAxionSpecies> trigger)
    : CompositeSpecies("NEDE", EnergyType::Other), fluid_(fluid.get()), trigger_(trigger.get()) {
  /* The composite owns both approximations: the fluid reads the transition, and the trigger
     its switch, or the transition too if it is a tracer that ends there. */
  fluid_->ReadApproximationsFrom(*this, 0);
  trigger_->ReadApproximationsFrom(*this, trigger_->solution().tracer ? 0 : 1);
  children_.push_back(std::move(fluid));
  children_.push_back(std::move(trigger));
}

std::optional<double> NEDESpecies::GetParam(const std::string& name) const {
  if (name == "m_NEDE") {
    return trigger_->solution().m;
  }
  return CompositeSpecies::GetParam(name);
}

int NEDESpecies::ApproximationRegimeAt(int which, double k, const double* pvecback) const {
  return (which == 0) ? fluid_->ApproximationRegimeAt(0, k, pvecback)
                      : trigger_->ApproximationRegimeAt(0, k, pvecback);
}

void NEDESpecies::CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                                const BaseSpecies::PerturbLayout& new_base,
                                                const double* old_y,
                                                double* new_y,
                                                const PerturbSwitchContext& ctx) const {
  CompositeSpecies::CopyPerturbationsAcrossSwitch(old_base, new_base, old_y, new_y, ctx);
  /* No trigger evolved (tensor modes, or past the transition): nothing to match, and outside scalar
     modes the workspace holds no species approximations to ask about. */
  const auto& old_trigger = static_cast<const UltraLightAxionSpecies::PerturbLayout&>(
      *static_cast<const CompositeSpecies::PerturbLayout&>(old_base).child_layouts[kTrigger]);
  if (old_trigger.idx_delta_phi < 0) {
    return;
  }
  if (ApproximationRegimeBefore(ctx, 0) != NEDEFluidSpecies::kBeforeTransition ||
      ApproximationRegime(ctx.ppw, 0) != NEDEFluidSpecies::kAfterTransition) {
    return;
  }
  /* Junction conditions of 2006.06686: the transition surface is delayed by delta_phi/phi' in
     conformal time. They hold in either gauge: a shift alpha of the time slices adds alpha to the
     delay, which is the gauge transformation of delta and theta. */
  const auto& new_fluid = static_cast<const NEDEFluidSpecies::PerturbLayout&>(
      *static_cast<const CompositeSpecies::PerturbLayout&>(new_base).child_layouts[kFluid]);
  double phi;
  double phi_prime;
  trigger_->FieldAt(ctx.a, phi, phi_prime);
  const double delay         = old_y[old_trigger.idx_delta_phi] / phi_prime;
  const double w             = fluid_->w_NEDE();
  new_y[new_fluid.idx_delta] = -3. * (1. + w) * ctx.a * ctx.pvecback[bgm_->index_bg_H_] * delay;
  new_y[new_fluid.idx_theta] = ctx.k * ctx.k * delay;
}

// ── Factory ───────────────────────────────────────────────────────────────────

std::vector<Named> NEDESpecies::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;
  const auto f_NEDE = ctx.pfc->get<double>("f_NEDE");
  if (!f_NEDE) {
    return result;
  }

  RequireNoInteractingDarkEnergy(*ctx.pfc, "NEDE");

  /* m_NEDE is in 1/Mpc, as TriggerCLASS's trigger mass: the H0 Olympics prior of
     log10 m_NEDE in [1.3, 3.3] is labelled eV, but 20-2000/Mpc is what puts the
     transition before recombination. The World Cup samples log10 z_c instead. */
  const auto m_NEDE         = ctx.pfc->get<double>("m_NEDE");
  const auto z_c            = ctx.pfc->get<double>("z_c_NEDE");
  const auto log10_z_c      = ctx.pfc->get<double>("log10_z_c_NEDE");
  const double w_NEDE       = ctx.pfc->get_or("w_NEDE", 2. / 3.);
  const double H_over_m     = ctx.pfc->get_or("H_over_m_NEDE", 0.2);
  const double Omega_target = ctx.pfc->get_or("Omega_trigger_NEDE", 0.);
  class_test_severe(int(m_NEDE.has_value()) + int(z_c.has_value()) + int(log10_z_c.has_value()) !=
                        1,
                    "NEDE needs exactly one of 'm_NEDE' (the trigger mass in 1/Mpc), 'z_c_NEDE' "
                    "and 'log10_z_c_NEDE' (the transition redshift)");
  class_test(*f_NEDE <= 0. || *f_NEDE >= 1., "f_NEDE = %g must lie in (0, 1)", *f_NEDE);
  class_test(m_NEDE && !(*m_NEDE > 0.), "m_NEDE = %g must be positive", m_NEDE.value_or(0.));
  class_test(w_NEDE < 0. || w_NEDE > 1., "w_NEDE = %g must lie in [0, 1]", w_NEDE);
  class_test(!(H_over_m > 0.), "H_over_m_NEDE = %g must be positive", H_over_m);
  class_test(Omega_target < 0., "Omega_trigger_NEDE = %g must not be negative", Omega_target);
  const std::optional<double> ln_a_c =
      z_c ? std::optional<double>(-std::log1p(*z_c))
          : (log10_z_c ? std::optional<double>(-std::log1p(std::pow(10., *log10_z_c)))
                       : std::nullopt);
  class_test(z_c && !(*z_c > 0.), "z_c_NEDE = %g must be positive", z_c.value_or(0.));
  const double m_over_H_switch = ctx.ppr->ula_switch_m_over_H;
  class_test(!(m_over_H_switch * H_over_m > 1.),
             "ula_switch_m_over_H = %g must exceed 1/H_over_m_NEDE = %g: NEDE reads its trigger's "
             "field at the transition",
             m_over_H_switch,
             1. / H_over_m);

  /* H^2/H0^2 without NEDE and its trigger (NEDE's fluid today, ~1e-9, is left out). */
  const double H0       = ctx.pba->H0;
  const auto H2_others  = BuiltSpeciesH2(ctx, Omega_target);
  const double ln_a_ini = std::log(ctx.ppr->a_ini_over_a_today_default);
  UlaProblem problem;
  problem.tracer          = (Omega_target == 0.);
  problem.m_over_H_switch = m_over_H_switch;
  problem.H0              = H0;
  const UlaOtherExpansion others(H2_others, ln_a_ini, problem.ln_a_end + UlaOtherExpansion::kStep);
  problem.others = &others;

  /* The transition is where H = H_*: where everything but NEDE, the trigger included, gives
     H_*^2 (1 - f_NEDE). Given z_c, that is H_*; given m_NEDE, it is a_*. */
  const double f   = *f_NEDE;
  double H_star    = m_NEDE ? H_over_m * *m_NEDE : 0.;
  double ln_a_star = ln_a_c.value_or(0.);
  auto place       = [&](const UlaSolution* trigger) {
    auto H2_rest = [&](double ln_a) {
      return H2_others(std::exp(ln_a)) * H0 * H0 +
             ((trigger != nullptr) ? trigger->RhoAt(ln_a) : 0.);
    };
    if (ln_a_c) {
      H_star = std::sqrt(H2_rest(*ln_a_c) / (1. - f));
      return;
    }
    const double target = H_star * H_star * (1. - f);
    class_test(H2_rest(0.) >= target || H2_rest(ln_a_ini) <= target,
               "NEDE: H never equals H_* = %g/Mpc between a = %g and today",
               H_star,
               std::exp(ln_a_ini));
    ln_a_star = bisect_value(ln_a_ini, 0., 1e-12, [&](double ln_a) {
      return H2_rest(ln_a) < target;
    });
  };
  /* NEDE's own density, for the trigger's H. */
  problem.extra = [&](double ln_a, double& rho, double& drho) {
    rho  = f * H_star * H_star;
    drho = 0.;
    if (ln_a >= ln_a_star) {
      rho  *= std::exp(-3. * (1. + w_NEDE) * (ln_a - ln_a_star));
      drho  = -3. * (1. + w_NEDE) * rho;
    }
  };

  place(nullptr);
  problem.m = H_star / H_over_m;
  UlaSolution trigger;
  if (problem.tracer) {
    /* A clock: its amplitude cancels in delta_phi/phi'. */
    problem.phi_ini = 1.;
    trigger         = SolveUla(problem);
  }
  else {
    /* The trigger's density moves the transition, which moves the trigger (through m, given z_c,
       and through NEDE's density in H): iterate its initial field, H_* and a_* together. */
    const double rho_target = Omega_target * H0 * H0;
    problem.phi_ini         = UltraLightAxionSpecies::GuessPhiIni(problem, Omega_target);
    bool converged          = false;
    for (int iteration = 0; iteration < 100 && !converged; ++iteration) {
      trigger                 = SolveUla(problem);
      const double ratio      = rho_target / trigger.rho_today;
      const double H_star_old = H_star;
      const double ln_old     = ln_a_star;
      class_test(!(ratio > 0.) || IsNonFinite(ratio),
                 "NEDE's trigger has density %g today",
                 trigger.rho_today);
      place(&trigger);
      converged = std::fabs(ratio - 1.) < 1e-11 && std::fabs(H_star / H_star_old - 1.) < 1e-11 &&
                  std::fabs(ln_a_star - ln_old) < 1e-11;
      problem.m = H_star / H_over_m;
      problem.phi_ini *= std::sqrt(ratio);
    }
    class_test(!converged,
               "NEDE found no trigger with Omega_trigger_NEDE = %g and its transition",
               Omega_target);
  }

  auto fluid = std::make_unique<NEDEFluidSpecies>(*ctx.pba, f, w_NEDE, H_star, std::exp(ln_a_star));
  auto ula   = std::make_unique<UltraLightAxionSpecies>("NEDE_trigger",
                                                        "NEDE_trigger",
                                                        *ctx.pba,
                                                        std::move(trigger));
  auto nede  = std::make_unique<NEDESpecies>(std::move(fluid), std::move(ula));
  nede->newtonian_ = AsksForNewtonianGauge(*ctx.pfc);
  result.push_back({"NEDE", std::move(nede)});
  return result;
}
