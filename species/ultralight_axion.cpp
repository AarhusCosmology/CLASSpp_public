#include "ultralight_axion.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <vector>

#include "all_species.h"
#include "arrays.h"
#include "background.h"
#include "background_module.h"
#include "bisection.h"
#include "constants.h"
#include "errors.h"
#include "nonfinite.h"
#include "parser.h"
#include "perturbations.h"
#include "perturbations_module.h"
#include "species_collection.h"
#include "species_input.h"

namespace {

/** Cubic Hermite interpolation on [x0, x1] from the values and derivatives at both ends. */
double Hermite(double x0, double x1, double y0, double y1, double d0, double d1, double x) {
  const double h  = x1 - x0;
  const double t  = (x - x0) / h;
  const double t2 = t * t;
  const double t3 = t2 * t;
  return (2. * t3 - 3. * t2 + 1.) * y0 + (t3 - 2. * t2 + t) * h * d0 + (-2. * t3 + 3. * t2) * y1 +
         (t3 - t2) * h * d1;
}

/** The node interval [i - 1, i] of an ascending table that holds x (clamped to the ends). */
std::size_t Bracket(const std::vector<double>& nodes, double x) {
  const auto it   = std::upper_bound(nodes.begin(), nodes.end(), x);
  std::size_t idx = static_cast<std::size_t>(it - nodes.begin());
  return std::clamp<std::size_t>(idx, 1, nodes.size() - 1);
}

/** Below this m/H the field is frozen for any purpose here: the private solve starts there. */
constexpr double kFrozenMOverH = 1e-6;
/** Klein-Gordon steps in ln a: at most this, and this over m/H radians of phase. */
constexpr double kMaxFieldStep  = 0.05;
constexpr double kPhasePerStep  = 0.025;
constexpr double kFluidStep     = 0.02;
constexpr int kMaxShootingSteps = 60;
constexpr double kShootingTol   = 1e-11;

}  // namespace

// ── The rest of the universe ──────────────────────────────────────────────────

std::function<double(double)> BuiltSpeciesH2(const SpeciesBuildContext& ctx, double Omega_target) {
  if (ctx.all_species == nullptr) {
    throw std::logic_error(
        "H^2 of the species built so far needs their collection (internal: all_species missing)");
  }
  double Omega_built = 0.;
  for (const auto& sp : *ctx.all_species) {
    Omega_built += sp->GetOmega0();
  }
  /* shared, because std::function has to be able to copy the lambda */
  auto closure = std::make_shared<std::vector<Named>>();
  if (ctx.pba->closure_species != ClosureSpecies::None) {
    SpeciesBuildContext closure_ctx     = ctx;
    closure_ctx.omega0_closure_override = 1. - ctx.pba->Omega0_k - Omega_built - Omega_target;
    for (const auto& entry : kAllSpeciesFactories) {
      if (entry.name == ClosureSpeciesName(ctx.pba->closure_species)) {
        *closure = entry.create_all(closure_ctx);
      }
    }
  }
  return [&ctx, closure](double a) {
    double H2 = ctx.pba->Omega0_k / (a * a);
    for (const auto& sp : *ctx.all_species) {
      H2 += sp->BackgroundDensityOverH0Sq(a, ctx.pba->H0);
    }
    for (const auto& entry : *closure) {
      H2 += entry.species->BackgroundDensityOverH0Sq(a, ctx.pba->H0);
    }
    return H2;
  };
}

UlaOtherExpansion::UlaOtherExpansion(const std::function<double(double a)>& H2_over_H02,
                                     double ln_a_min,
                                     double ln_a_max)
    : ln_a_min_(ln_a_min) {
  const auto n = static_cast<std::size_t>(std::ceil((ln_a_max - ln_a_min) / step_)) + 1;
  std::vector<double> x(n);
  ln_H2_.resize(n);
  dd_ln_H2_.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    x[i]            = ln_a_min + step_ * static_cast<double>(i);
    const double a  = std::exp(x[i]);
    const double H2 = H2_over_H02(a);
    class_test(!(H2 > 0.),
               "an ultra-light axion: H^2 of the rest of the universe is %g H0^2 at a = %g",
               H2,
               a);
    ln_H2_[i] = std::log(H2);
  }
  array_spline_table_columns(x.data(),
                             static_cast<int>(n),
                             ln_H2_.data(),
                             1,
                             dd_ln_H2_.data(),
                             _SPLINE_EST_DERIV_);
}

void UlaOtherExpansion::At(double ln_a, double& H2, double& dH2_dlna) const {
  const std::size_t n = ln_H2_.size();
  double t            = (ln_a - ln_a_min_) / step_;
  auto i = static_cast<std::size_t>(std::clamp(std::floor(t), 0., static_cast<double>(n - 2)));
  const double B  = t - static_cast<double>(i);
  const double A  = 1. - B;
  const double h2 = step_ * step_ / 6.;
  const double y  = A * ln_H2_[i] + B * ln_H2_[i + 1] +
                    ((A * A * A - A) * dd_ln_H2_[i] + (B * B * B - B) * dd_ln_H2_[i + 1]) * h2;
  const double dy = (ln_H2_[i + 1] - ln_H2_[i]) / step_ +
                    step_ / 6. *
                        (-(3. * A * A - 1.) * dd_ln_H2_[i] + (3. * B * B - 1.) * dd_ln_H2_[i + 1]);
  H2              = std::exp(y);
  dH2_dlna        = H2 * dy;
}

// ── The private solve ─────────────────────────────────────────────────────────

void UlaSolution::FieldAt(double ln_a, double& phi, double& u) const {
  if (ln_a <= kg_ln_a.front()) {
    /* Frozen, on the radiation-era attractor u = -m^2 phi/(5H), which grows as a^2. */
    phi = kg_phi.front();
    u   = kg_u.front() * std::exp(2. * (ln_a - kg_ln_a.front()));
    return;
  }
  const std::size_t i = Bracket(kg_ln_a, ln_a);
  const double x0     = kg_ln_a[i - 1];
  const double x1     = kg_ln_a[i];
  const double x      = std::min(ln_a, x1);
  phi                 = Hermite(x0, x1, kg_phi[i - 1], kg_phi[i], kg_dphi[i - 1], kg_dphi[i], x);
  u                   = Hermite(x0, x1, kg_u[i - 1], kg_u[i], kg_du[i - 1], kg_du[i], x);
}

void UlaSolution::FluidAt(double ln_a, double& ln_rho, double& w, double& dw) const {
  if (ln_a >= fl_ln_a.back()) {
    /* Past the table: constant w. */
    w      = fl_w.back();
    dw     = 0.;
    ln_rho = fl_ln_rho.back() - 3. * (1. + w) * (ln_a - fl_ln_a.back());
    return;
  }
  const std::size_t i = Bracket(fl_ln_a, ln_a);
  const double x0     = fl_ln_a[i - 1];
  const double x1     = fl_ln_a[i];
  ln_rho              = Hermite(x0,
                                x1,
                                fl_ln_rho[i - 1],
                                fl_ln_rho[i],
                                -3. * (1. + fl_w[i - 1]),
                                -3. * (1. + fl_w[i]),
                                ln_a);
  w                   = Hermite(x0, x1, fl_w[i - 1], fl_w[i], fl_dw[i - 1], fl_dw[i], ln_a);
  const double t      = (ln_a - x0) / (x1 - x0);
  dw                  = (1. - t) * fl_dw[i - 1] + t * fl_dw[i];
}

double UlaSolution::RhoAt(double ln_a) const {
  if (ln_a < ln_a_switch) {
    double phi;
    double u;
    FieldAt(ln_a, phi, u);
    return (u * u + m * m * phi * phi) / 6.;
  }
  double ln_rho;
  double w;
  double dw;
  FluidAt(ln_a, ln_rho, w, dw);
  return std::exp(ln_rho);
}

void MatchUlaBackground(
    double m, double H, double dH_dlna, double phi, double u, UlaSolution& sol) {
  /* In time T = m t: phi_c = phi, phi_c' + phi_s = dphi/dT, and phi_{c,s}'' = kappa phi_{c,s}' in
     the auxiliary equations
       phi_c'' + 2 phi_s' + 3h (phi_s + phi_c') = 0,   phi_s'' - 2 phi_c' + 3h (-phi_c + phi_s') = 0,
     with h = H/m and kappa = -(h/2)(3 - (m/H^3) dH^2/dt) = -3h/2 + (dH/d ln a)/m: for
     X = phi_c' and Y = phi_s',
       kappa X + 2 Y = -3h dphi/dT,   -2 X + (kappa + 3h) Y = 3h phi. */
  const double h      = H / m;
  const double kappa  = -1.5 * h + dH_dlna / m;
  const double dphi_T = u / m;
  const double det    = kappa * (kappa + 3. * h) + 4.;
  const double X      = -3. * h * ((kappa + 3. * h) * dphi_T + 2. * phi) / det;
  const double Y      = 3. * h * (kappa * phi - 2. * dphi_T) / det;
  sol.h_switch        = h;
  sol.kappa_switch    = kappa;
  sol.phi_c           = phi;
  sol.phi_s           = dphi_T - X;
  sol.dphi_c          = X;
  sol.dphi_s          = Y;
  /* their eq. 2.5, in CLASS units */
  sol.rho_ef_switch = 0.5 * m * m *
                      (sol.phi_c * sol.phi_c + sol.phi_s * sol.phi_s + 0.5 * X * X + 0.5 * Y * Y -
                       sol.phi_c * Y + sol.phi_s * X) /
                      3.;
}

UlaSolution SolveUla(const UlaProblem& pr) {
  UlaSolution sol;
  sol.m            = pr.m;
  sol.tracer       = pr.tracer;
  sol.phi_ini      = pr.phi_ini;
  const double m   = pr.m;
  const double m2  = m * m;
  const double H02 = pr.H0 * pr.H0;

  /* H^2 [1/Mpc^2] and its ln-a derivative, with the field's density unless it is a tracer.
     rho = (u^2/2 + m^2 phi^2/2)/3 in CLASS units, and d rho/d ln a = -3 (rho + p) = -u^2. */
  auto expansion = [&](double ln_a, double field_rho, double field_drho, double& H2, double& dH2) {
    double o;
    double d_o;
    pr.others->At(ln_a, o, d_o);
    H2  = H02 * o;
    dH2 = H02 * d_o;
    if (pr.extra) {
      double r;
      double dr;
      pr.extra(ln_a, r, dr);
      H2  += r;
      dH2 += dr;
    }
    if (!pr.tracer) {
      H2  += field_rho;
      dH2 += field_drho;
    }
  };
  auto field_H = [&](double ln_a, double phi, double u) {
    double H2;
    double dH2;
    expansion(ln_a, (u * u + m2 * phi * phi) / 6., -u * u, H2, dH2);
    return std::sqrt(H2);
  };
  /* Klein-Gordon in ln a: dphi/dN = u/H, du/dN = -3u - m^2 phi/H. */
  auto field_rhs = [&](double ln_a, double phi, double u, double& dphi, double& du) {
    const double H = field_H(ln_a, phi, u);
    dphi           = u / H;
    du             = -3. * u - m2 * phi / H;
  };
  auto rk4_field = [&](double ln_a, double h, double& phi, double& u) {
    double k1p = 0.;
    double k1u = 0.;
    double k2p = 0.;
    double k2u = 0.;
    double k3p = 0.;
    double k3u = 0.;
    double k4p = 0.;
    double k4u = 0.;
    field_rhs(ln_a, phi, u, k1p, k1u);
    field_rhs(ln_a + 0.5 * h, phi + 0.5 * h * k1p, u + 0.5 * h * k1u, k2p, k2u);
    field_rhs(ln_a + 0.5 * h, phi + 0.5 * h * k2p, u + 0.5 * h * k2u, k3p, k3u);
    field_rhs(ln_a + h, phi + h * k3p, u + h * k3u, k4p, k4u);
    phi += h / 6. * (k1p + 2. * k2p + 2. * k3p + k4p);
    u   += h / 6. * (k1u + 2. * k2u + 2. * k3u + k4u);
  };
  auto push_field_node = [&](double ln_a, double phi, double u) {
    double dphi;
    double du;
    field_rhs(ln_a, phi, u, dphi, du);
    sol.kg_ln_a.push_back(ln_a);
    sol.kg_phi.push_back(phi);
    sol.kg_u.push_back(u);
    sol.kg_dphi.push_back(dphi);
    sol.kg_du.push_back(du);
  };

  /* Start where the field is frozen (m/H = kFrozenMOverH from the rest of the universe), at
     the attractor u = -m^2 phi / (5H) of radiation domination. */
  const double ln_a_lo = pr.others->ln_a_min();
  const double ln_a_hi = pr.ln_a_end;
  auto frozen_m_over_H = [&](double ln_a) {  // without the field's own density
    double H2;
    double dH2;
    expansion(ln_a, 0., 0., H2, dH2);
    return m / std::sqrt(H2);
  };
  double ln_a = ln_a_lo;
  if (frozen_m_over_H(ln_a_lo) < kFrozenMOverH && frozen_m_over_H(ln_a_hi) > kFrozenMOverH) {
    ln_a = bisect_value(ln_a_lo, ln_a_hi, 1e-10, [&](double x) {
      return frozen_m_over_H(x) >= kFrozenMOverH;
    });
  }
  double phi = pr.phi_ini;
  double u   = -m2 * phi / (5. * field_H(ln_a, phi, 0.));
  push_field_node(ln_a, phi, u);

  bool switching = false;
  while (ln_a < ln_a_hi) {
    const double m_over_H = m / field_H(ln_a, phi, u);
    double h              = std::min(kMaxFieldStep, kPhasePerStep / std::max(m_over_H, 1e-300));
    h                     = std::min(h, ln_a_hi - ln_a);
    double phi_new        = phi;
    double u_new          = u;
    rk4_field(ln_a, h, phi_new, u_new);
    if (m / field_H(ln_a + h, phi_new, u_new) >= pr.m_over_H_switch) {
      /* The step crosses the switch: find the step that lands on it. */
      const double h_switch =
          bisect_value(0., h, 1e-14 * std::max(1., std::fabs(ln_a)), [&](double hh) {
            double p = phi;
            double v = u;
            rk4_field(ln_a, hh, p, v);
            return m / field_H(ln_a + hh, p, v) >= pr.m_over_H_switch;
          });
      rk4_field(ln_a, h_switch, phi, u);
      ln_a += h_switch;
      push_field_node(ln_a, phi, u);
      switching = true;
      break;
    }
    phi   = phi_new;
    u     = u_new;
    ln_a += h;
    push_field_node(ln_a, phi, u);
  }

  if (!switching) {
    /* Klein-Gordon to the end: a light field that has not reached m/H = m_over_H_switch. */
    sol.rho_today = sol.RhoAt(0.);
    return sol;
  }

  /* Passaglia & Hu's matching. */
  sol.ln_a_switch = ln_a;
  {
    /* With the instantaneous H, as TriggerCLASS: their cycle-averaged one (a second match with
       rho_ef in H) moved no spectrum, at a trigger share where H oscillates by 1e-3. */
    double H2;
    double dH2;
    expansion(ln_a, (u * u + m2 * phi * phi) / 6., -u * u, H2, dH2);
    const double H = std::sqrt(H2);
    MatchUlaBackground(m, H, dH2 / (2. * H), phi, u, sol);
  }
  class_test(!(sol.rho_ef_switch > 0.),
             "the ultra-light axion's effective fluid has rho = %g at its switch",
             sol.rho_ef_switch);

  /* The effective fluid: d ln rho / d ln a = -3 (1 + w) with w = -(3/4) (dH/dt)/m^2, the cycle
     average of the WKB field to O(H/m)^2: rho a^3 ~ 2m^2 - (3/2) dH/dt and p a^3 ~ -(3/2) dH/dt
     for phi = a^-3/2 chi, chi'' + (m^2 - 9H^2/4 - 3/2 dH/dt) chi = 0. In radiation domination it is
     Passaglia & Hu's (3/2)(H/m)^2 (their eq. 2.12, calibrated there); in matter domination it is
     (9/8)(H/m)^2, where theirs left 3.6e-3 in rho today for a switch at m/H = 10 against 5.7e-5
     (ultralight_axion_test.cpp, check 1). The fluid's own -3 (1 + w) rho is in dH^2/d ln a. */
  auto fluid_w = [&](double x, double ln_rho, double& w, double& H) {
    const double rho = std::exp(ln_rho);
    double H2;
    double dH2;
    expansion(x, rho, 0., H2, dH2);
    const double rho_self = pr.tracer ? 0. : rho;
    w                     = -0.375 * (dH2 - 3. * rho_self) / (m2 - 1.125 * rho_self);
    H                     = std::sqrt(H2);
  };
  double ln_rho        = std::log(sol.rho_ef_switch);
  auto push_fluid_node = [&](double x, double lr) {
    double w;
    double H;
    fluid_w(x, lr, w, H);
    sol.fl_H.push_back(H);
    sol.fl_ln_a.push_back(x);
    sol.fl_ln_rho.push_back(lr);
    sol.fl_w.push_back(w);
    sol.fl_dw.push_back(0.);  // by differences of the nodes below
  };
  auto fluid_rhs = [&](double x, double lr) {
    double w;
    double H;
    fluid_w(x, lr, w, H);
    return -3. * (1. + w);
  };
  push_fluid_node(ln_a, ln_rho);
  while (ln_a < ln_a_hi) {
    const double h   = std::min(kFluidStep, ln_a_hi - ln_a);
    const double k1  = fluid_rhs(ln_a, ln_rho);
    const double k2  = fluid_rhs(ln_a + 0.5 * h, ln_rho + 0.5 * h * k1);
    const double k3  = fluid_rhs(ln_a + 0.5 * h, ln_rho + 0.5 * h * k2);
    const double k4  = fluid_rhs(ln_a + h, ln_rho + h * k3);
    ln_rho          += h / 6. * (k1 + 2. * k2 + 2. * k3 + k4);
    ln_a            += h;
    push_fluid_node(ln_a, ln_rho);
  }
  if (sol.fl_ln_a.size() < 2) {
    /* Switched at the very end of the table. */
    push_fluid_node(ln_a + kFluidStep, ln_rho - 3. * kFluidStep);
  }
  {
    /* dw/d ln a by three-point differences on the nodes (the last step may be shorter) */
    const std::vector<double>& x = sol.fl_ln_a;
    const std::vector<double>& w = sol.fl_w;
    const std::size_t n          = x.size();
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t j = std::clamp<std::size_t>(i, 1, n - 2);
      if (n < 3) {
        sol.fl_dw[i] = (w[1] - w[0]) / (x[1] - x[0]);
        continue;
      }
      /* derivative at x[i] of the parabola through j - 1, j, j + 1 */
      const double x0 = x[j - 1];
      const double x1 = x[j];
      const double x2 = x[j + 1];
      const double t  = x[i];
      sol.fl_dw[i]    = w[j - 1] * (2. * t - x1 - x2) / ((x0 - x1) * (x0 - x2)) +
                        w[j] * (2. * t - x0 - x2) / ((x1 - x0) * (x1 - x2)) +
                        w[j + 1] * (2. * t - x0 - x1) / ((x2 - x0) * (x2 - x1));
    }
  }
  sol.rho_today = sol.RhoAt(0.);
  return sol;
}

// ── The species ───────────────────────────────────────────────────────────────

double UltraLightAxionSpecies::InverseMpcPerEv() {
  return _eV_ / (_h_P_ / (2. * _PI_) * _c_) * _Mpc_over_m_;
}

double UltraLightAxionSpecies::GuessPhiIni(UlaProblem problem, double Omega_target) {
  /* A tracer's density today scales as phi_ini^2. */
  problem.tracer          = true;
  problem.phi_ini         = 1.;
  const UlaSolution probe = SolveUla(problem);
  class_test(!(probe.rho_today > 0.),
             "the ultra-light axion's density today is %g for phi_ini = 1",
             probe.rho_today);
  return std::sqrt(Omega_target * problem.H0 * problem.H0 / probe.rho_today);
}

UlaSolution UltraLightAxionSpecies::Shoot(UlaProblem problem, double Omega_target) {
  /* From a tracer's guess; the field's own share of H, which makes it nonlinear, is iterated
     away. */
  const double rho_target = Omega_target * problem.H0 * problem.H0;
  problem.phi_ini         = GuessPhiIni(problem, Omega_target);
  for (int iteration = 0; iteration < kMaxShootingSteps; ++iteration) {
    UlaSolution sol    = SolveUla(problem);
    const double ratio = rho_target / sol.rho_today;
    class_test(!(ratio > 0.) || IsNonFinite(ratio),
               "the ultra-light axion's density today is %g",
               sol.rho_today);
    if (std::fabs(ratio - 1.) < kShootingTol) {
      return sol;
    }
    problem.phi_ini *= std::sqrt(ratio);
  }
  class_stop("the ultra-light axion found no initial field that gives Omega = %g today",
             Omega_target);
}

UltraLightAxionSpecies::UltraLightAxionSpecies(std::string name,
                                               std::string label,
                                               const background& pba,
                                               UlaSolution solution)
    : BaseSpecies(std::move(name), EnergyType::Other), label_(std::move(label)), pba_(pba),
      solution_(std::move(solution)) {}

double UltraLightAxionSpecies::GetOmega0() const {
  return solution_.tracer ? 0. : solution_.rho_today / (pba_.H0 * pba_.H0);
}

std::optional<double> UltraLightAxionSpecies::GetParam(const std::string& name) const {
  if (solution_.tracer) {
    return std::nullopt;
  }
  if (name == "phi_ini") {
    return solution_.phi_ini;
  }
  if (name == "z_switch" && solution_.switched()) {
    return std::exp(-solution_.ln_a_switch) - 1.;
  }
  return std::nullopt;
}

double UltraLightAxionSpecies::BackgroundDensityOverH0Sq(double /*a*/, double /*H0*/) const {
  class_stop_severe(
      "species '%s' solved its background with the densities of the species built before it, "
      "so a species that needs its density before the background is solved (NEDE) cannot be "
      "combined with it",
      name().c_str());
}

void UltraLightAxionSpecies::WarnIfNonlinearUnreliable(double /*m_ev_threshold*/) const {
  if (solution_.tracer) {
    return;
  }
  printf(
      " -> [WARNING:] The nonlinear spectrum ignores the Jeans suppression of the ultra-light "
      "axion '%s' (m = %g eV).\n",
      name().c_str(),
      solution_.m / InverseMpcPerEv());
}

double UltraLightAxionSpecies::SourceSamplingRate(const double* pvecback) const {
  const double a = pvecback[bgm_->index_bg_a_];
  if (solution_.tracer || std::log(a) >= solution_.ln_a_switch) {
    return 0.;
  }
  return 2. * a * solution_.m / _PI_;
}

// ── Background ────────────────────────────────────────────────────────────────

void UltraLightAxionSpecies::RegisterBackgroundIndices(int& index_bg) {
  class_define_index(index_bg_rho_, true, index_bg, 1);
  class_define_index(index_bg_p_, true, index_bg, 1);
  class_define_index(index_bg_phi_, true, index_bg, 1);
  class_define_index(index_bg_phi_prime_, true, index_bg, 1);
  class_define_index(index_bg_w_, true, index_bg, 1);
}

void UltraLightAxionSpecies::ComputeBackground(double a,
                                               const double* /*pvecback_B*/,
                                               double* pvecback) {
  const double ln_a = std::log(a);
  const double m    = solution_.m;
  if (ln_a < solution_.ln_a_switch) {
    double phi;
    double u;
    solution_.FieldAt(ln_a, phi, u);
    pvecback[index_bg_phi_]       = phi;
    pvecback[index_bg_phi_prime_] = a * u;
    const double rho              = solution_.tracer ? 0. : (u * u + m * m * phi * phi) / 6.;
    const double p                = solution_.tracer ? 0. : (u * u - m * m * phi * phi) / 6.;
    pvecback[index_bg_rho_]       = rho;
    pvecback[index_bg_p_]         = p;
    pvecback[index_bg_w_]         = (rho > 0.) ? p / rho : 0.;
    return;
  }
  double ln_rho;
  double w;
  double dw;
  solution_.FluidAt(ln_a, ln_rho, w, dw);
  const double rho              = solution_.tracer ? 0. : std::exp(ln_rho);
  pvecback[index_bg_phi_]       = 0.;
  pvecback[index_bg_phi_prime_] = 0.;
  pvecback[index_bg_rho_]       = rho;
  pvecback[index_bg_p_]         = w * rho;
  pvecback[index_bg_w_]         = w;
}

void UltraLightAxionSpecies::FieldAt(double a, double& phi, double& phi_prime) const {
  double u;
  solution_.FieldAt(std::log(a), phi, u);
  phi_prime = a * u;
}

void UltraLightAxionSpecies::FluidAt(double a, double& w, double& ca2) const {
  double ln_rho;
  double dw;
  solution_.FluidAt(std::max(std::log(a), solution_.fl_ln_a.front()), ln_rho, w, dw);
  /* c_a^2 = p'/rho' = w - w'/(3 (1 + w) aH) */
  ca2 = w - dw / (3. * (1. + w));
}

double UltraLightAxionSpecies::PPrime(double a,
                                      double H,
                                      const double* /*pvecback_B*/,
                                      const double* pvecback) const {
  if (solution_.tracer) {
    return 0.;
  }
  const double ln_a = std::log(a);
  const double m    = solution_.m;
  if (ln_a < solution_.ln_a_switch) {
    /* p = (u^2/2 - m^2 phi^2/2)/3 with du/dt = -3Hu - m^2 phi */
    double phi;
    double u;
    solution_.FieldAt(ln_a, phi, u);
    return a * (-3. * H * u * u - 2. * m * m * phi * u) / 3.;
  }
  /* p = w rho with rho' = -3 aH (1 + w) rho */
  double ln_rho;
  double w;
  double dw;
  solution_.FluidAt(ln_a, ln_rho, w, dw);
  return a * H * pvecback[index_bg_rho_] * (dw - 3. * (1. + w) * w);
}

void UltraLightAxionSpecies::AddBackgroundOutput(OutputTable& row, const double* pvecback) const {
  /* A tracer has only a phase (its amplitude is arbitrary). */
  if (!solution_.tracer) {
    row.Set("(.)rho_" + label_, pvecback[index_bg_rho_]);
    row.Set("(.)p_" + label_, pvecback[index_bg_p_]);
  }
  row.Set("phi_" + label_, pvecback[index_bg_phi_]);
  row.Set("phi'_" + label_, pvecback[index_bg_phi_prime_]);
}

// ── Perturbations ─────────────────────────────────────────────────────────────

int UltraLightAxionSpecies::ApproximationRegimeAt(int /*which*/,
                                                  double /*k*/,
                                                  const double* pvecback) const {
  return (std::log(pvecback[bgm_->index_bg_a_]) < solution_.ln_a_switch) ? kField : kFluid;
}

void UltraLightAxionSpecies::RegisterTransferSourceIndices(int& index_tp,
                                                           const SourceRequestContext& ctx) {
  class_define_index(index_tp_delta_, ctx.wants_density && !solution_.tracer, index_tp, 1);
  class_define_index(index_tp_theta_, ctx.wants_velocity && !solution_.tracer, index_tp, 1);
}

void UltraLightAxionSpecies::RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                                         perturb_vector* /*pv*/,
                                                         const precision* /*ppr*/,
                                                         int& index_pt,
                                                         const perturb_workspace* ppw,
                                                         int /*gauge*/) {
  auto& layout = static_cast<PerturbLayout&>(base);
  if (ApproximationRegime(ppw) == kField) {
    class_define_index(layout.idx_delta_phi, true, index_pt, 1);
    class_define_index(layout.idx_delta_phi_prime, true, index_pt, 1);
  }
  else if (!solution_.tracer) {
    /* A tracer has nothing left to evolve: NEDE reads it at its transition only. */
    class_define_index(layout.idx_delta, true, index_pt, 1);
    class_define_index(layout.idx_theta, true, index_pt, 1);
  }
}

double UltraLightAxionSpecies::FluidCs2(double k, double a, double w) const {
  /* c_{s phi} = (am/k)(sqrt(1 + x^2) - 1) = x/(sqrt(1 + x^2) + 1) with x = k/(am), without the
     cancellation at small x. */
  const double x      = k / (a * solution_.m);
  const double cs_phi = x / (std::sqrt(1. + x * x) + 1.);
  return cs_phi * cs_phi + 5. / 6. * w;
}

void UltraLightAxionSpecies::PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                                           double /*tau*/,
                                           const double* y,
                                           double* dy,
                                           const perturb_parameters_and_workspace& ppaw) const {
  const auto& layout              = static_cast<const PerturbLayout&>(base);
  const PerturbScalarContext& ctx = ppaw.ppw->scalar_ctx;

  if (layout.idx_delta_phi >= 0) {
    const double a2_m2 = ctx.a2 * solution_.m * solution_.m;
    double phi;
    double phi_prime;
    FieldAt(ctx.a, phi, phi_prime);
    dy[layout.idx_delta_phi_prime] = -2. * ctx.a_prime_over_a * y[layout.idx_delta_phi_prime] -
                                     (ctx.k2 + a2_m2) * y[layout.idx_delta_phi];
    if (ctx.gauge == static_cast<int>(possible_gauges::synchronous)) {
      /* delta_phi'' + 2 aH delta_phi' + (k^2 + a^2 m^2) delta_phi = -(h'/2) phi' */
      dy[layout.idx_delta_phi]        = y[layout.idx_delta_phi_prime];
      dy[layout.idx_delta_phi_prime] -= ctx.metric_continuity * phi_prime;
    }
    else {
      /* The state is q = delta_phi' - phi' (psi + 3 phi_N), as in ScalarFieldSpecies::PerturbDerivs. */
      const double phi_N       = y[ppaw.ppw->pv->index_pt_phi];
      const double psi         = ppaw.ppw->pvecmetric[ppaw.ppw->index_mt_psi];
      dy[layout.idx_delta_phi] = y[layout.idx_delta_phi_prime] + phi_prime * (psi + 3. * phi_N);
      dy[layout.idx_delta_phi_prime] += a2_m2 * phi * (3. * phi_N - psi);
    }
    return;
  }
  if (layout.idx_delta < 0) {
    return;
  }
  /* A generalised dark-matter fluid (Hu 1998; 2201.10238 eq. 3.9) with the rest-frame sound speed
     c_s^2 and the adiabatic one c_a^2 */
  double w;
  double ca2;
  FluidAt(ctx.a, w, ca2);
  const double cs2 = FluidCs2(ctx.k, ctx.a, w);
  const double aH  = ctx.a_prime_over_a;
  const double th  = y[layout.idx_theta];

  dy[layout.idx_delta] = -(1. + w) * (th + ctx.metric_continuity) -
                         3. * (cs2 - w) * aH * y[layout.idx_delta] -
                         9. * (1. + w) * (cs2 - ca2) * aH * aH * th / ctx.k2;
  dy[layout.idx_theta] = -(1. - 3. * cs2) * aH * th +
                         cs2 * ctx.k2 / (1. + w) * y[layout.idx_delta] + ctx.metric_euler;
}

double UltraLightAxionSpecies::DeltaPhiDot(const PerturbLayout& layout,
                                           const perturb_vector* pv,
                                           const double* y,
                                           double phi_prime,
                                           const perturb_workspace* ppw) const {
  if (ppw->scalar_ctx.gauge == static_cast<int>(possible_gauges::synchronous)) {
    return y[layout.idx_delta_phi_prime];
  }
  return y[layout.idx_delta_phi_prime] + 3. * phi_prime * y[pv->index_pt_phi];
}

BaseSpecies::StressEnergyContribution UltraLightAxionSpecies::StressEnergy(
    const BaseSpecies::PerturbLayout& base,
    const perturb_vector* pv,
    const double* y,
    const double* /*pvecback*/,
    const perturb_workspace* ppw) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  StressEnergyContribution se;
  if (solution_.tracer) {
    return se;
  }
  if (layout.idx_delta_phi >= 0) {
    /* CLASS's scalar-field convention (rho = (phi'^2/2a^2 + V)/3) */
    const double m = solution_.m;
    double phi;
    double phi_prime;
    FieldAt(ppw->scalar_ctx.a, phi, phi_prime);
    const double a2        = ppw->scalar_ctx.a2;
    const double kinetic   = phi_prime * DeltaPhiDot(layout, pv, y, phi_prime, ppw) / a2;
    const double potential = m * m * phi * y[layout.idx_delta_phi];
    se.rho                 = (phi_prime * phi_prime / a2 + m * m * phi * phi) / 6.;
    se.p                   = (phi_prime * phi_prime / a2 - m * m * phi * phi) / 6.;
    se.delta_rho           = (kinetic + potential) / 3.;
    se.delta_p             = (kinetic - potential) / 3.;
    se.rho_plus_p_theta    = ppw->scalar_ctx.k2 * phi_prime * y[layout.idx_delta_phi] / (3. * a2);
    return se;
  }
  if (layout.idx_delta >= 0) {
    double w;
    double ca2;
    FluidAt(ppw->scalar_ctx.a, w, ca2);
    const double k2  = ppw->scalar_ctx.k2;
    const double cs2 = FluidCs2(ppw->scalar_ctx.k, ppw->scalar_ctx.a, w);
    const double aH  = ppw->scalar_ctx.a_prime_over_a;
    se.rho = solution_.RhoAt(std::max(std::log(ppw->scalar_ctx.a), solution_.fl_ln_a.front()));
    se.p   = w * se.rho;
    se.delta_rho        = se.rho * y[layout.idx_delta];
    se.rho_plus_p_theta = (1. + w) * se.rho * y[layout.idx_theta];
    /* delta p in the gauge of the run from the rest-frame c_s^2 (2201.10238 eq. 3.12) */
    se.delta_p = cs2 * se.delta_rho + 3. * aH * (cs2 - ca2) * se.rho_plus_p_theta / k2;
  }
  return se;
}

void UltraLightAxionSpecies::ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                                                    double* y,
                                                    const PerturbIcContext& ctx) {
  if (ctx.index_ic != ctx.p_mod->index_ic_ad_) {
    return;
  }
  const auto& layout = static_cast<const PerturbLayout&>(base);
  if (layout.idx_delta_phi >= 0) {
    /* delta_phi vanishes at leading order in k tau in the synchronous gauge, frozen or not: the
       Newtonian adiabatic mode delta_phi = phi' psi tau/2 is cancelled by the gauge shift alpha phi'
       with alpha = psi tau/2 in radiation domination (Ma & Bertschinger eq. 96). */
    y[layout.idx_delta_phi]       = 0.;
    y[layout.idx_delta_phi_prime] = 0.;
    return;
  }
  if (layout.idx_delta >= 0) {
    /* Already a fluid (a heavy axion switches before the perturbations start): the adiabatic fluid
       of FluidSpecies with this w and c_s^2, which is CDM's 3/4 delta_g at w = c_s^2 = 0. Written
       on delta_g, as CDM's is, so that it keeps the matter-era correction (1 - om tau/5) of a
       mode that starts late. */
    double w;
    double ca2;
    FluidAt(ctx.a, w, ca2);
    const double cs2    = FluidCs2(ctx.k, ctx.a, w);
    y[layout.idx_delta] = 0.75 * ctx.delta_g_ic * (1. + w) * (4. - 3. * cs2) /
                          (4. - 6. * w + 3. * cs2);
    y[layout.idx_theta] = -ctx.k * ctx.ktau_three / 4. * cs2 / (4. - 6. * w + 3. * cs2) *
                          ctx.ppr->curvature_ini * ctx.s2_squared;
  }
}

void UltraLightAxionSpecies::PerturbSynchronousToNewtonian(const BaseSpecies::PerturbLayout& base,
                                                           double* y,
                                                           const PerturbIcContext& ctx) {
  const auto& layout     = static_cast<const PerturbLayout&>(base);
  const double* pvecback = ctx.ppw->pvecback.data();
  if (layout.idx_delta_phi >= 0) {
    /* As ScalarFieldSpecies: alpha' = psi - aH alpha takes psi out of q. */
    double phi;
    double phi_prime;
    FieldAt(ctx.a, phi, phi_prime);
    const double am                = ctx.a * solution_.m;
    y[layout.idx_delta_phi]       += ctx.alpha * phi_prime;
    y[layout.idx_delta_phi_prime] -= (3. * ctx.a_prime_over_a * phi_prime + am * am * phi) *
                                         ctx.alpha +
                                     3. * phi_prime * y[ctx.ppw->pv->index_pt_phi];
  }
  ApplyFluidLikeNewtonianShift(y, layout.idx_delta, layout.idx_theta, pvecback, ctx);
}

void UltraLightAxionSpecies::MatchPerturbations(double k,
                                                double a,
                                                double delta_phi,
                                                double delta_phi_prime,
                                                double h_prime,
                                                double& delta,
                                                double& theta) const {
  const UlaSolution& s = solution_;
  const double m       = s.m;
  const double am      = a * m;
  const double h       = s.h_switch;
  const double kappa   = s.kappa_switch;
  const double q2      = (k / am) * (k / am);
  /* In time T = m t: d/dT = d/dtau / (am). */
  const double ddphi_T = delta_phi_prime / am;
  const double hL_T    = h_prime / am;
  /* The metric sources of the auxiliary equations (2201.10238 eqs. 3.6-3.7). */
  const double S_c = -0.5 * hL_T * (s.dphi_c + s.phi_s);
  const double S_s = -0.5 * hL_T * (s.dphi_s - s.phi_c);
  /* With delta_phi_c = delta_phi, delta_phi_s = d delta_phi/dT - X and the constraints
     delta_phi_{c,s}'' = kappa delta_phi_{c,s}' (eq. 3.15), for X = delta_phi_c' and
     Y = delta_phi_s':
       kappa X + 2 Y            = S_c - 3h d delta_phi/dT - q^2 delta_phi
       -(2 + q^2) X + (kappa + 3h) Y = S_s + 3h delta_phi - q^2 d delta_phi/dT */
  const double r1  = S_c - 3. * h * ddphi_T - q2 * delta_phi;
  const double r2  = S_s + 3. * h * delta_phi - q2 * ddphi_T;
  const double det = kappa * (kappa + 3. * h) + 2. * (2. + q2);
  const double X   = (r1 * (kappa + 3. * h) - 2. * r2) / det;
  const double Y   = (kappa * r2 + (2. + q2) * r1) / det;
  const double dc  = delta_phi;
  const double ds  = ddphi_T - X;
  /* The effective fluid's delta rho and (rho + p) theta (eq. 3.8), CLASS units. */
  const double delta_rho = 0.5 * m * m *
                           (s.phi_s * X - s.phi_c * Y + X * s.dphi_c + Y * s.dphi_s +
                            ds * (2. * s.phi_s + s.dphi_c) + dc * (2. * s.phi_c - s.dphi_s)) /
                           3.;
  const double rho_plus_p_theta = k * k * m / (2. * a) *
                                  (dc * (s.phi_s + s.dphi_c) + ds * (-s.phi_c + s.dphi_s)) / 3.;
  const double w                = s.fl_w.front();
  delta                         = delta_rho / s.rho_ef_switch;
  theta                         = rho_plus_p_theta / ((1. + w) * s.rho_ef_switch);
}

void UltraLightAxionSpecies::CopyPerturbationsAcrossSwitch(
    const BaseSpecies::PerturbLayout& old_base,
    const BaseSpecies::PerturbLayout& new_base,
    const double* old_y,
    double* new_y,
    const PerturbSwitchContext& ctx) const {
  const auto& old_l = static_cast<const PerturbLayout&>(old_base);
  const auto& new_l = static_cast<const PerturbLayout&>(new_base);
  if (old_l.idx_delta_phi >= 0 && new_l.idx_delta_phi >= 0) {
    new_y[new_l.idx_delta_phi]       = old_y[old_l.idx_delta_phi];
    new_y[new_l.idx_delta_phi_prime] = old_y[old_l.idx_delta_phi_prime];
    return;
  }
  if (old_l.idx_delta >= 0 && new_l.idx_delta >= 0) {
    new_y[new_l.idx_delta] = old_y[old_l.idx_delta];
    new_y[new_l.idx_theta] = old_y[old_l.idx_theta];
    return;
  }
  if (old_l.idx_delta_phi >= 0 && new_l.idx_delta >= 0) {
    /* The switch. The workspace holds the state there, where the evolver ended its interval, so
       its metric and totals are the ones at the switch. The matching is written in a synchronous
       gauge, any of them. In a Newtonian run we take the one whose time slice at the switch is
       comoving with the total momentum (alpha = theta_tot/k^2), and move the result back. The
       matching is accurate to a power of H/m of what it is given; on that slice a super-horizon
       adiabatic mode has delta = O(k^2), as in a synchronous run, and so has the error. On the
       Newtonian slice itself (alpha = 0) delta = O(phi_N), and the error would swamp the
       comoving density. */
    const double* pvecback = ctx.pvecback;
    const double a         = std::exp(solution_.ln_a_switch);
    double phi;
    double phi_prime;
    FieldAt(a, phi, phi_prime);
    double alpha           = 0.;
    double delta_phi       = old_y[old_l.idx_delta_phi];
    double delta_phi_prime = DeltaPhiDot(old_l, ctx.ppw->pv.get(), old_y, phi_prime, ctx.ppw);
    double h_prime         = 2. * ctx.ppw->scalar_ctx.metric_continuity;
    double aH              = 0.;
    if (ctx.ppw->scalar_ctx.gauge == static_cast<int>(possible_gauges::newtonian)) {
      /* H on the field's side of the step of the density. The table's H is splined across the step
         and already holds an unknown part of it, while phi_step below is the whole. */
      const double rho_field =
          (phi_prime * phi_prime / (a * a) + solution_.m * solution_.m * phi * phi) / 6.;
      const double H_table = pvecback[bgm_->index_bg_H_];
      const double H       = std::sqrt(H_table * H_table - pvecback[index_bg_rho_] + rho_field);
      const double H_after = std::sqrt(H * H + solution_.rho_ef_switch - rho_field);
      const double k2      = ctx.k * ctx.k;
      const double am      = a * solution_.m;
      aH                   = a * H;
      alpha                = ctx.ppw->rho_plus_p_theta / ctx.ppw->rho_plus_p_tot / k2;
      /* delta_phi_S' = (delta_phi' - phi' psi) - alpha (phi'' - aH phi'), with alpha' = psi - aH
         alpha. */
      delta_phi       -= alpha * phi_prime;
      delta_phi_prime += alpha * (3. * aH * phi_prime + am * am * phi);
      /* h' = 2 k^2 alpha - 6 eta' with eta = phi_N + aH alpha. With phi_N' from the 0i Einstein
         equation and H' = -(3/2) a (rho + p) + K/a everything but this cancels, for this alpha. On
         super-horizon scales h' is k^2 smaller than the terms that cancel, and the table's H' is
         splined across the step of the axion's pressure. */
      h_prime = 2. * (k2 - 3. * pba_.K) * alpha;
      /* The density steps from the field's to rho_ef on that slice, and H with it. The Newtonian
         perturbations of every species hold the shift (d ln rho/d ln a) aH alpha, which steps too. */
      *ctx.phi_step -= a * (H_after - H) * alpha;
    }
    double& delta = new_y[new_l.idx_delta];
    double& theta = new_y[new_l.idx_theta];
    MatchPerturbations(ctx.k, a, delta_phi, delta_phi_prime, h_prime, delta, theta);
    delta -= 3. * aH * (1. + solution_.fl_w.front()) * alpha;
    theta += ctx.k * ctx.k * alpha;
  }
}

void UltraLightAxionSpecies::DeltaTheta(const PerturbLayout& layout,
                                        const double* y,
                                        const perturb_workspace* ppw,
                                        double k,
                                        double& delta,
                                        double& theta) const {
  delta = 0.;
  theta = 0.;
  if (layout.idx_delta >= 0) {
    delta = y[layout.idx_delta];
    theta = y[layout.idx_theta];
    return;
  }
  if (layout.idx_delta_phi >= 0) {
    const double a = ppw->pvecback[bgm_->index_bg_a_];
    const double m = solution_.m;
    double phi;
    double phi_prime;
    FieldAt(a, phi, phi_prime);
    const double rho = (phi_prime * phi_prime / (a * a) + m * m * phi * phi) / 6.;
    if (rho > 0.) {
      delta = (phi_prime * DeltaPhiDot(layout, ppw->pv.get(), y, phi_prime, ppw) / (a * a) +
               m * m * phi * y[layout.idx_delta_phi]) /
              (3. * rho);
    }
    if (phi_prime != 0.) {
      theta = k * k * y[layout.idx_delta_phi] / phi_prime;
    }
  }
}

void UltraLightAxionSpecies::FillSources(const BaseSpecies::PerturbLayout& base,
                                         const double* y,
                                         const double* /*dy*/,
                                         PerturbSourceContext& ctx) const {
  const auto& layout     = static_cast<const PerturbLayout&>(base);
  const double* pvecback = ctx.ppw->pvecback.data();
  const double w         = pvecback[index_bg_w_];
  double delta;
  double theta;
  DeltaTheta(layout, y, ctx.ppw, ctx.k, delta, theta);
  /* with the shift to the N-body gauge */
  ctx.SetSource(index_tp_delta_, delta + 3. * ctx.a_prime_over_a * (1. + w) * ctx.theta_over_k2);
  ctx.SetSource(index_tp_theta_, theta + ctx.theta_shift);
}

void UltraLightAxionSpecies::AddTransferOutput(OutputTable& row,
                                               const double* tk,
                                               const PerturbationsModule& /*mod*/,
                                               file_format fmt,
                                               BaseSpecies::TransferColumnSection section) const {
  AddDeltaThetaColumns(row, tk, fmt, section, index_tp_delta_, index_tp_theta_, label_);
}

void UltraLightAxionSpecies::AddPerturbationOutput(OutputTable& row,
                                                   const BaseSpecies::PerturbLayout& base,
                                                   double /*tau*/,
                                                   const double* y,
                                                   const PerturbationsModule& mod,
                                                   const perturb_workspace* ppw) const {
  if (solution_.tracer) {
    return;
  }
  const auto& layout = static_cast<const PerturbLayout&>(base);
  double delta;
  double theta;
  DeltaTheta(layout, y, ppw, ppw->scalar_ctx.k, delta, theta);
  ToNewtonianGauge(delta, theta, mod, ppw);
  row.Set("delta_" + label_, delta);
  row.Set("theta_" + label_, theta);
}

// ── Factory ───────────────────────────────────────────────────────────────────

std::vector<Named> UltraLightAxionSpecies::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;
  const auto m_eV  = ctx.pfc->get<double>("m_ula");
  const auto Omega = ctx.pfc->get<double>("Omega_ula");
  const auto omega = ctx.pfc->get<double>("omega_ula");
  if (!m_eV && !Omega && !omega) {
    return result;
  }
  class_test_severe(!m_eV, "an ultra-light axion needs 'm_ula', its mass in eV");
  class_test_severe(Omega.has_value() == omega.has_value(),
                    "an ultra-light axion needs exactly one of 'Omega_ula' and 'omega_ula'");
  RequireDensitiesInAdvance(*ctx.pfc, "an ultra-light axion");
  const double h            = ctx.pba->h;
  const double Omega_target = Omega ? *Omega : *omega / (h * h);
  class_test(!(*m_eV > 0.), "m_ula = %g must be positive", *m_eV);
  class_test(Omega_target < 0., "Omega_ula = %g must not be negative", Omega_target);
  const double m_over_H_switch = ctx.ppr->ula_switch_m_over_H;
  class_test(!(m_over_H_switch > 1.),
             "ula_switch_m_over_H = %g must exceed 1: the field must oscillate",
             m_over_H_switch);
  if (Omega_target == 0.) {
    return result;
  }
  UlaProblem problem;
  problem.m               = *m_eV * InverseMpcPerEv();
  problem.m_over_H_switch = m_over_H_switch;
  problem.H0              = ctx.pba->H0;
  const UlaOtherExpansion others(BuiltSpeciesH2(ctx, Omega_target),
                                 std::log(ctx.ppr->a_ini_over_a_today_default),
                                 problem.ln_a_end + UlaOtherExpansion::kStep);
  problem.others = &others;
  result.push_back({"ULA",
                    std::make_unique<UltraLightAxionSpecies>("ULA",
                                                             "ula",
                                                             *ctx.pba,
                                                             Shoot(problem, Omega_target))});
  return result;
}
