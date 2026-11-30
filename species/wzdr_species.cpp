#include "wzdr_species.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

#include "background.h"
#include "background_module.h"
#include "errors.h"
#include "output_table.h"
#include "parser.h"
#include "perturbations.h"
#include "perturbations_module.h"

// ── Thermodynamic integrals ───────────────────────────────────────────────────

namespace {

/* 16-point Gauss-Legendre nodes and weights on [-1, 1] (positive half). */
constexpr std::array<double, 8> kGLx = {0.0950125098376374,
                                        0.2816035507792589,
                                        0.4580167776572274,
                                        0.6178762444026438,
                                        0.7554044083550030,
                                        0.8656312023878318,
                                        0.9445750230732326,
                                        0.9894009349916499};
constexpr std::array<double, 8> kGLw = {0.1894506104550685,
                                        0.1826034150449236,
                                        0.1691565193950025,
                                        0.1495959888165767,
                                        0.1246289712555339,
                                        0.0951585116824928,
                                        0.0622535239386479,
                                        0.0271524594117541};

/* Upper end of the momentum integrals: beyond it every integrand is below 1e-16 of N_sigma. */
constexpr double kQMax = 60.;
/* Width of the momentum panels above q ~ 1 (see Integrate). */
constexpr double kPanel = 2.5;
/* Table spacing in ln x: coarse below x = 0.1, where the integrals differ from their x = 0 limits
   at O(x^2) only, fine above. With cubic Hermite and the exact derivatives the absolute error is
   about h^4 max|f^(4)|/384, and the integrals decay like e^-x, so a step proportional to x keeps it
   below 5e-9 everywhere (4.4e-9 near x = 5-10, measured in the unit test): N, w and c_s^2 to 5e-9,
   from 630 nodes built in ~4 ms. 2900 nodes gave 2e-10 in 12 ms. */
constexpr double kXSplit      = 0.1;
constexpr double kLogStepLow  = 0.1;
constexpr double kLogStepHigh = 0.012;

/* N_sigma = int q^3 / (e^q + sigma) dq. */
double NormSigma(int sigma) {
  switch (sigma) {
    case -1:
      return std::pow(_PI_, 4) / 15.;
    case 1:
      return 7. * std::pow(_PI_, 4) / 120.;
    default:
      return 6.;
  }
}

}  // namespace

WzdrThermoTable::Values WzdrThermoTable::Integrate(int sigma, double x) {
  /* The integrands at one momentum, with e = exp(-eps):
       f   = e/(1 + sigma e)                    the occupation number
       G   = -df/deps = e/(1 + sigma e)^2
       G'  = dG/deps  = -e (1 - sigma e)/(1 + sigma e)^3
     For bosons 1 + sigma e = -expm1(-eps), which keeps its digits at small eps. With
     d eps/dx = x/eps:
       rho_hat  = int q^2 eps f                  d rho_hat/dx = x int q^2 (f/eps - G)
       p_hat    = int q^4/eps f                  d p_hat/dx   = -x int q^4 (G/eps^2 + f/eps^3)
       c_hat    = int q^2 eps^2 G                d c_hat/dx   = x int q^2 (2 G + eps G')
     all over N_sigma. */
  Values sum{0., 0., 0., 0., 0., 0.};
  auto add = [&](double q, double w) {
    const double eps  = std::sqrt(q * q + x * x);
    const double e    = std::exp(-eps);
    const double den  = (sigma == -1) ? -std::expm1(-eps) : 1. + sigma * e;
    const double f    = e / den;
    const double G    = f / den;
    const double Gp   = -G * (1. - sigma * e) / den;
    const double q2   = q * q;
    sum.rho          += w * q2 * eps * f;
    sum.p            += w * q2 * q2 / eps * f;
    sum.c            += w * q2 * eps * eps * G;
    sum.drho         += w * q2 * (f / eps - G);
    sum.dp           += w * q2 * q2 * (G / (eps * eps) + f / (eps * eps * eps));
    sum.dc           += w * q2 * (2. * G + eps * Gp);
  };
  auto panel = [&](double lo, double hi) {
    const double mid  = 0.5 * (lo + hi);
    const double half = 0.5 * (hi - lo);
    /* GCC 14.2 and 14.3 crash vectorizing this loop (internal compiler error in
       vectorizable_simd_clone_call) under -ffast-math with glibc 2.28's vector math header, which
       declares exp, but not expm1, as a SIMD function (RHEL/Rocky 8, -march=x86-64-v3); GCC 15.2
       does not. The table takes ~4 ms either way. */
#if defined(__GNUC__) && !defined(__clang__) && __GNUC__ == 14
#pragma GCC novector
#endif
    for (size_t i = 0; i < kGLx.size(); ++i) {
      add(mid - half * kGLx[i], half * kGLw[i]);
      add(mid + half * kGLx[i], half * kGLw[i]);
    }
  };
  /* The integrands change on the scale x near q ~ x (through eps = sqrt(q^2 + x^2)), and on the
     scale 1 above: panels doubling from [0, x] up to 1, then of width kPanel. */
  double lo = 0.;
  if (x < 1.) {
    double hi = x;
    while (hi < 1.) {
      panel(lo, hi);
      lo  = hi;
      hi *= 2.;
    }
  }
  const int n        = static_cast<int>(std::ceil((kQMax - lo) / kPanel));
  const double width = (kQMax - lo) / n;
  for (int i = 0; i < n; ++i) {
    panel(lo + i * width, lo + (i + 1) * width);
  }
  const double norm = NormSigma(sigma);
  return Values{sum.rho / norm,
                sum.p / norm,
                sum.c / norm,
                x * sum.drho / norm,
                -x * sum.dp / norm,
                x * sum.dc / norm};
}

WzdrThermoTable::WzdrThermoTable(int sigma) {
  n_low_        = static_cast<int>(std::ceil(std::log(kXSplit / kXMin) / kLogStepLow));
  ln_ratio_low_ = std::log(kXSplit / kXMin) / n_low_;
  for (int i = 0; i < n_low_; ++i) {
    x_.push_back(kXMin * std::exp(i * ln_ratio_low_));
  }
  const int n_high = static_cast<int>(std::ceil(std::log(kXMax / kXSplit) / kLogStepHigh));
  ln_ratio_high_   = std::log(kXMax / kXSplit) / n_high;
  for (int j = 0; j <= n_high; ++j) {
    x_.push_back(kXSplit * std::exp(j * ln_ratio_high_));
  }
  v_.reserve(x_.size());
  for (double x : x_) {
    v_.push_back(Integrate(sigma, x));
  }
}

const WzdrThermoTable& WzdrThermoTable::For(int sigma) {
  /* One table per statistics and process, built on first use; C++11 makes the initialisation of
     function-local statics thread-safe. */
  switch (sigma) {
    case -1: {
      static const WzdrThermoTable bose(-1);
      return bose;
    }
    case 1: {
      static const WzdrThermoTable fermi(1);
      return fermi;
    }
    default: {
      static const WzdrThermoTable maxwell(0);
      return maxwell;
    }
  }
}

WzdrThermoTable::Values WzdrThermoTable::At(double x) const {
  if (x <= kXMin) {
    return Values{1., 1., 4., 0., 0., 0.};
  }
  if (x >= kXMax) {
    return Values{0., 0., 0., 0., 0., 0.};
  }
  int i;
  if (x < kXSplit) {
    i = std::clamp(static_cast<int>(std::log(x / kXMin) / ln_ratio_low_), 0, n_low_ - 1);
  }
  else {
    i = std::clamp(n_low_ + static_cast<int>(std::log(x / kXSplit) / ln_ratio_high_),
                   n_low_,
                   static_cast<int>(x_.size()) - 2);
  }
  /* cubic Hermite on [x_i, x_i+1] for each value with its derivative */
  const double h   = x_[i + 1] - x_[i];
  const double t   = (x - x_[i]) / h;
  const double t2  = t * t;
  const double t3  = t2 * t;
  const double h00 = 2. * t3 - 3. * t2 + 1.;
  const double h10 = t3 - 2. * t2 + t;
  const double h01 = -2. * t3 + 3. * t2;
  const double h11 = t3 - t2;
  /* and their t-derivatives, for the derivative of the interpolant */
  const double d00 = (6. * t2 - 6. * t) / h;
  const double d10 = 3. * t2 - 4. * t + 1.;
  const double d01 = (-6. * t2 + 6. * t) / h;
  const double d11 = 3. * t2 - 2. * t;
  const Values& a  = v_[i];
  const Values& b  = v_[i + 1];
  auto value       = [&](double ya, double da, double yb, double db) {
    return h00 * ya + h10 * h * da + h01 * yb + h11 * h * db;
  };
  auto slope = [&](double ya, double da, double yb, double db) {
    return d00 * ya + d10 * da + d01 * yb + d11 * db;
  };
  return Values{value(a.rho, a.drho, b.rho, b.drho),
                value(a.p, a.dp, b.p, b.dp),
                value(a.c, a.dc, b.c, b.dc),
                slope(a.rho, a.drho, b.rho, b.drho),
                slope(a.p, a.dp, b.p, b.dp),
                slope(a.c, a.dc, b.c, b.dc)};
}

// ── Species ───────────────────────────────────────────────────────────────────

WZDRSpecies::WZDRSpecies(const background& pba, double N_IR, double z_t, double r_g, int spinstat)
    : BaseSpecies("WZDR", EnergyType::Other), pba_(pba), N_IR_(N_IR), z_t_(z_t), r_g_(r_g),
      spinstat_(spinstat), Omega_IR_(N_IR * 7. / 8. * std::pow(4. / 11., 4. / 3.) * pba.Omega0_g) {}

WZDRSpecies::State WZDRSpecies::StateAt(double a) const {
  const WzdrThermoTable& table = WzdrThermoTable::For(spinstat_);
  /* Entropy conservation, (x a_t/a)^3 = 1 + r_g s_hat(x), with y = a/a_t: x lies between y (the
     massive species gone) and y (1 + r_g)^(1/3) (all relativistic). Newton in u = ln x on
     F(u) = 3 (u - ln y) - ln(1 + r_g s_hat), whose slope 3 - r_g x s_hat'/(1 + r_g s_hat) is at
     least 3 (s_hat' <= 0), kept inside the bracket. */
  const double y    = a * (1. + z_t_);
  const double ln_y = std::log(y);
  const double lo_0 = ln_y;
  const double hi_0 = ln_y + std::log1p(r_g_) / 3.;
  double x;
  if (std::exp(hi_0) <= WzdrThermoTable::kXMin) {
    x = std::exp(hi_0);
  }
  else if (y >= WzdrThermoTable::kXMax) {
    x = y;
  }
  else {
    double lo = lo_0;
    double hi = hi_0;
    double u  = 0.5 * (lo + hi);
    for (int it = 0; it < 100; ++it) {
      const double xu = std::exp(u);
      const auto v    = table.At(xu);
      const double s  = 0.75 * v.rho + 0.25 * v.p;
      const double ds = 0.75 * v.drho + 0.25 * v.dp;
      const double D  = 1. + r_g_ * s;
      const double F  = 3. * (u - ln_y) - std::log(D);
      if (F > 0.) {
        hi = u;
      }
      else {
        lo = u;
      }
      const double dF = 3. - r_g_ * xu * ds / D;
      double u_new    = u - F / dF;
      if (!(u_new > lo && u_new < hi)) {
        u_new = 0.5 * (lo + hi);
      }
      const bool done = std::fabs(u_new - u) < 1e-14 * std::max(1., std::fabs(u));
      u               = u_new;
      if (done) {
        break;
      }
    }
    x = std::exp(u);
  }
  const auto v    = table.At(x);
  const double s  = 0.75 * v.rho + 0.25 * v.p;
  const double D  = 1. + r_g_ * s;
  const double D4 = std::pow(D, 4. / 3.);
  return State{x,
               (1. + r_g_ * v.rho) / D4,
               (1. + r_g_ * v.p) / (3. * D4),
               4. / 3. * D / (4. + r_g_ * v.c)};
}

double WZDRSpecies::GetOmega0() const {
  return Omega_IR_ * StateAt(1.).F_rho;
}

double WZDRSpecies::GetRadiationOmega0() const {
  return Omega_IR_ * std::pow(1. + r_g_, -1. / 3.);
}

double WZDRSpecies::BackgroundDensityOverH0Sq(double a, double /*H0*/) const {
  return Omega_IR_ * StateAt(a).F_rho / (a * a * a * a);
}

double WZDRSpecies::NeffContribution(double z) const {
  return N_IR_ * StateAt(1. / (1. + z)).F_rho;
}

void WZDRSpecies::PrintNeffInfo() const {
  printf(
      " -> Wess-Zumino dark radiation: N_eff %g before the step at z_t = %g, %g after (r_g = %g)\n",
      N_IR_ * std::pow(1. + r_g_, -1. / 3.),
      z_t_,
      N_IR_,
      r_g_);
}

double WZDRSpecies::DeviationFromRadiation(const double* pvecback) const {
  return std::fabs(pvecback[index_bg_p_] / pvecback[index_bg_rho_] - 1. / 3.);
}

// ── Background ────────────────────────────────────────────────────────────────

void WZDRSpecies::RegisterBackgroundIndices(int& index_bg) {
  class_define_index(index_bg_rho_, true, index_bg, 1);
  class_define_index(index_bg_p_, true, index_bg, 1);
  class_define_index(index_bg_cs2_, true, index_bg, 1);
}

void WZDRSpecies::ComputeBackground(double a, const double* /*pvecback_B*/, double* pvecback) {
  const State s           = StateAt(a);
  const double rho_IR     = Omega_IR_ * pba_.H0 * pba_.H0 / (a * a * a * a);
  pvecback[index_bg_rho_] = rho_IR * s.F_rho;
  pvecback[index_bg_p_]   = rho_IR * s.F_p;
  pvecback[index_bg_cs2_] = s.cs2;
}

double WZDRSpecies::PPrime(double a,
                           double H,
                           const double* /*pvecback_B*/,
                           const double* pvecback) const {
  return -3. * a * H * (pvecback[index_bg_rho_] + pvecback[index_bg_p_]) * pvecback[index_bg_cs2_];
}

void WZDRSpecies::AddBackgroundOutput(OutputTable& row, const double* pvecback) const {
  const double rho = pvecback[index_bg_rho_];
  const double p   = pvecback[index_bg_p_];
  row.Set("(.)rho_wzdr", rho);
  row.Set("(.)p_wzdr", p);
  row.Set("(.)w_wzdr", p / rho);
  row.Set("(.)cs2_wzdr", pvecback[index_bg_cs2_]);
  /* N(z) = rho / rho of one neutrino at (4/11)^(1/3) T_cmb */
  const double a = pvecback[bgm_->index_bg_a_];
  row.Set("(.)N_wzdr", N_IR_ * rho / (Omega_IR_ * pba_.H0 * pba_.H0 / (a * a * a * a)));
}

// ── Perturbations ─────────────────────────────────────────────────────────────

void WZDRSpecies::RegisterTransferSourceIndices(int& index_tp, const SourceRequestContext& ctx) {
  class_define_index(index_tp_delta_, ctx.wants_density, index_tp, 1);
  class_define_index(index_tp_theta_, ctx.wants_velocity, index_tp, 1);
}

void WZDRSpecies::RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                              perturb_vector* /*pv*/,
                                              const precision* /*ppr*/,
                                              int& index_pt,
                                              const perturb_workspace* /*ppw*/,
                                              int /*gauge*/) {
  auto& layout = static_cast<PerturbLayout&>(base);
  class_define_index(layout.idx_delta, true, index_pt, 1);
  class_define_index(layout.idx_theta, true, index_pt, 1);
}

void WZDRSpecies::PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                                double /*tau*/,
                                const double* y,
                                double* dy,
                                const perturb_parameters_and_workspace& ppaw) const {
  /* A perfect fluid with an adiabatic sound speed (Ma and Bertschinger eqs. 30; 2206.11276
     eqs. 2.7-2.8): with w' = -3 aH (1 + w)(c_s^2 - w) the -w'/(1+w) theta term of the general
     Euler equation folds into -(1 - 3 c_s^2) aH theta. */
  const auto& layout              = static_cast<const PerturbLayout&>(base);
  const perturb_workspace* ppw    = ppaw.ppw;
  const PerturbScalarContext& ctx = ppw->scalar_ctx;
  const double* pvecback          = ppw->pvecback.data();
  const double w                  = pvecback[index_bg_p_] / pvecback[index_bg_rho_];
  const double cs2                = pvecback[index_bg_cs2_];
  const double aH                 = ctx.a_prime_over_a;

  dy[layout.idx_delta] = -(1. + w) * (y[layout.idx_theta] + ctx.metric_continuity) -
                         3. * (cs2 - w) * aH * y[layout.idx_delta];
  dy[layout.idx_theta] = -(1. - 3. * cs2) * aH * y[layout.idx_theta] +
                         cs2 * ctx.k2 / (1. + w) * y[layout.idx_delta] + ctx.metric_euler;
}

BaseSpecies::StressEnergyContribution WZDRSpecies::StressEnergy(
    const BaseSpecies::PerturbLayout& base,
    const perturb_vector* /*pv*/,
    const double* y,
    const double* pvecback,
    const perturb_workspace* /*ppw*/) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  StressEnergyContribution se;
  se.rho = pvecback[index_bg_rho_];
  se.p   = pvecback[index_bg_p_];
  if (layout.idx_delta >= 0) {
    se.delta_rho = se.rho * y[layout.idx_delta];
    /* p depends on T_d alone, so delta p = (dp/drho) delta rho in every gauge */
    se.delta_p = pvecback[index_bg_cs2_] * se.delta_rho;
  }
  if (layout.idx_theta >= 0) {
    se.rho_plus_p_theta = (se.rho + se.p) * y[layout.idx_theta];
  }
  return se;
}

void WZDRSpecies::ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                                         double* y,
                                         const PerturbIcContext& ctx) {
  /* Adiabatic: delta/(1 + w) is common to all species on super-horizon scales, and a perfect
     fluid moves with the photons at leading order in k tau. The start comes before the step
     (DeviationFromRadiation), so w = 1/3 to 1e-3 and this is delta_g there. */
  const auto& layout = static_cast<const PerturbLayout&>(base);
  if (ctx.index_ic != ctx.p_mod->index_ic_ad_) {
    return;
  }
  const double* pvecback = ctx.ppw->pvecback.data();
  const double w         = pvecback[index_bg_p_] / pvecback[index_bg_rho_];
  y[layout.idx_delta]    = 0.75 * (1. + w) * ctx.delta_g_ic;
  y[layout.idx_theta]    = ctx.theta_g_ic;
}

void WZDRSpecies::PerturbSynchronousToNewtonian(const BaseSpecies::PerturbLayout& base,
                                                double* y,
                                                const PerturbIcContext& ctx) {
  const auto& l = static_cast<const PerturbLayout&>(base);
  ApplyFluidLikeNewtonianShift(y, l.idx_delta, l.idx_theta, ctx.ppw->pvecback.data(), ctx);
}

void WZDRSpecies::CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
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

void WZDRSpecies::FillSources(const BaseSpecies::PerturbLayout& base,
                              const double* y,
                              const double* /*dy*/,
                              PerturbSourceContext& ctx) const {
  const auto& layout         = static_cast<const PerturbLayout&>(base);
  PerturbationsModule* p_mod = ctx.p_mod;
  if (ctx.index_md != p_mod->index_md_scalars_) {
    return;
  }
  const double* pvecback = ctx.ppw->pvecback.data();
  if (index_tp_delta_ >= 0) {
    const double w = pvecback[index_bg_p_] / pvecback[index_bg_rho_];
    p_mod->SetSourceValue(ctx.index_md,
                          ctx.index_ic,
                          index_tp_delta_,
                          ctx.index_tau,
                          ctx.index_k,
                          y[layout.idx_delta] + 3. * ctx.a_prime_over_a * (1. + w) *
                                                    ctx.theta_over_k2);  // N-body gauge
  }
  if (index_tp_theta_ >= 0) {
    p_mod->SetSourceValue(ctx.index_md,
                          ctx.index_ic,
                          index_tp_theta_,
                          ctx.index_tau,
                          ctx.index_k,
                          y[layout.idx_theta] + ctx.theta_shift);  // N-body gauge
  }
}

void WZDRSpecies::AddTransferOutput(OutputTable& row,
                                    const double* tk,
                                    const PerturbationsModule& mod,
                                    file_format fmt,
                                    BaseSpecies::TransferColumnSection section) const {
  if (fmt != file_format::class_format) {
    return;
  }
  const perturbs* ppt = mod.GetPerturbs();
  if (section != TransferColumnSection::velocity && ppt->has_density_transfers &&
      index_tp_delta_ >= 0) {
    row.Set("d_wzdr", tk[index_tp_delta_]);
  }
  if (section != TransferColumnSection::density && ppt->has_velocity_transfers &&
      index_tp_theta_ >= 0) {
    row.Set("t_wzdr", tk[index_tp_theta_]);
  }
}

void WZDRSpecies::AddPerturbationOutput(OutputTable& row,
                                        const BaseSpecies::PerturbLayout& base,
                                        double /*tau*/,
                                        const double* y,
                                        const PerturbationsModule& mod,
                                        const perturb_workspace* ppw) const {
  const auto& layout     = static_cast<const PerturbLayout&>(base);
  const double* pvecback = ppw->pvecback.data();
  double delta           = y[layout.idx_delta];
  double theta           = y[layout.idx_theta];
  /* in the Newtonian gauge, as the other species' columns */
  if (mod.GetPerturbs()->gauge == possible_gauges::synchronous) {
    const double alpha  = ppw->pvecmetric[ppw->index_mt_alpha];
    const double aH     = pvecback[mod.GetBackgroundModule()->index_bg_H_] *
                          pvecback[mod.GetBackgroundModule()->index_bg_a_];
    const double w      = pvecback[index_bg_p_] / pvecback[index_bg_rho_];
    const double k      = ppw->scalar_ctx.k;
    delta              -= 3. * (1. + w) * aH * alpha;
    theta              += k * k * alpha;
  }
  row.Set("delta_wzdr", delta);
  row.Set("theta_wzdr", theta);
}

// ── Factory ───────────────────────────────────────────────────────────────────

std::vector<Named> WZDRSpecies::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;
  const auto N_IR = ctx.pfc->get<double>("N_wzdr");
  if (!N_IR) {
    return result;
  }
  /* Read every key whenever N_wzdr is given, also N_wzdr = 0, so that an input switched off by
     N_wzdr = 0 is not refused for its other keys. */
  const auto zt       = ctx.pfc->get<double>("zt_wzdr");
  const auto log10_zt = ctx.pfc->get<double>("log10_zt_wzdr");
  const double r_g    = ctx.pfc->get<double>("rg_wzdr").value_or(kDefaultRg);
  const double stat   = ctx.pfc->get<double>("spinstat_wzdr").value_or(-1.);
  class_test_severe(zt.has_value() == log10_zt.has_value(),
                    "Wess-Zumino dark radiation (N_wzdr) needs exactly one of 'zt_wzdr' and "
                    "'log10_zt_wzdr'");
  const double z_t = zt ? *zt : std::pow(10., *log10_zt);
  class_test(*N_IR < 0., "N_wzdr = %g must not be negative", *N_IR);
  class_test(!(z_t > 0.), "the WZDR transition redshift z_t = %g must be positive", z_t);
  class_test(!(r_g > 0.), "rg_wzdr = %g must be positive", r_g);
  class_test(stat != -1. && stat != 0. && stat != 1.,
             "spinstat_wzdr = %g must be -1 (Bose-Einstein), 0 (Maxwell-Boltzmann) or +1 "
             "(Fermi-Dirac)",
             stat);
  if (*N_IR == 0.) {
    return result;
  }
  result.push_back(
      {"WZDR", std::make_unique<WZDRSpecies>(*ctx.pba, *N_IR, z_t, r_g, static_cast<int>(stat))});
  return result;
}
