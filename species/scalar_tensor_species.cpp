#include "scalar_tensor_species.h"

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <stdexcept>
#include <string>

#include "background.h"
#include "background_module.h"
#include "constants.h"
#include "errors.h"
#include "parser.h"
#include "perturbations.h"
#include "perturbations_module.h"

namespace {

/* The reduced Planck mass sqrt(hbar c / 8 pi G) as an inverse length, in 1/Mpc: the
   factor that turns the action's dimensionless lambda into CLASS units. */
double ReducedPlanckMassInverseMpc() {
  const double hbar = _h_P_ / (2. * _PI_);
  return sqrt(pow(_c_, 3) / (8. * _PI_ * _G_ * hbar)) * _Mpc_over_m_;
}

}  // namespace

ScalarTensorSpecies::ScalarTensorSpecies(const background& pba,
                                         double xi,
                                         double N,
                                         double lambda,
                                         double V_Lambda,
                                         double phi_ini,
                                         double phi_prime_ini)
    : BaseSpecies("ScalarTensor", EnergyType::DarkEnergy), pba_(pba), xi_(xi), phi_ini_(phi_ini),
      N_(N), lambda_class_(lambda * pow(ReducedPlanckMassInverseMpc(), 2)), V_Lambda_(V_Lambda),
      phi_prime_ini_(phi_prime_ini) {}

ScalarTensorSpecies::ScalarTensorSpecies(const char* name,
                                         const char* output_suffix,
                                         const background& pba,
                                         double xi,
                                         double N,
                                         double phi_ini,
                                         double phi_prime_ini)
    : BaseSpecies(name, EnergyType::DarkEnergy), pba_(pba), xi_(xi), phi_ini_(phi_ini),
      output_suffix_(output_suffix), N_(N), phi_prime_ini_(phi_prime_ini) {}

double ScalarTensorSpecies::V(double phi) const {
  return V_Lambda_ + 0.25 * lambda_class_ * pow(phi, 4);
}
double ScalarTensorSpecies::dV(double phi) const {
  return lambda_class_ * pow(phi, 3);
}
double ScalarTensorSpecies::ddV(double phi) const {
  return 3. * lambda_class_ * phi * phi;
}

// ── Budget, shooting, derived parameters ──────────────────────────────────────

double ScalarTensorSpecies::BackgroundDensityOverH0Sq(double /*a*/, double /*H0*/) const {
  class_stop_severe(
      "the scalar-tensor species has no density before the background is solved, since it "
      "changes H itself; a species that locates an event from the densities in advance (NEDE) "
      "cannot be combined with it");
}

std::optional<double> ScalarTensorSpecies::GetParam(const std::string& name) const {
  if (name == "G_eff_today") {
    return G_eff_today_;
  }
  if (name == "gamma_PPN_minus_1") {
    return gamma_PPN_minus_1_;
  }
  return std::nullopt;
}

std::vector<ShootingTarget> ScalarTensorSpecies::GetShootingTargets() const {
  if (needs_shooting_) {
    return {{"Omega_scalar_tensor", "Omega_Lambda_st", 0.}};
  }
  return {};
}

void ScalarTensorSpecies::ComputeShootingGuess(const SpeciesBuildContext& /*ctx*/,
                                               std::vector<double>& guess,
                                               std::vector<double>& dxdy) const {
  /* The unknown is the potential's constant in units of 3 H0^2, where Newton's step
     tolerance (1e-3) means something: in 1/Mpc^2 it declared convergence after one
     step. The effective density responds to it as 1/f; f at phi_ini stands in for f
     today. */
  guess.push_back(0.);
  dxdy.push_back(F(phi_ini_));
}

double ScalarTensorSpecies::ComputeShootingResidual(const ShootingResidualContext& ctx,
                                                    const ShootingTarget& target) const {
  return Rho(ctx.bg_today) / (ctx.pba->H0 * ctx.pba->H0) - target.target_value;
}

// ── Background ────────────────────────────────────────────────────────────────

void ScalarTensorSpecies::RegisterBackgroundIndices(int& index_bg) {
  class_define_index(index_bg_rho_, true, index_bg, 1);
  class_define_index(index_bg_p_, true, index_bg, 1);
  class_define_index(index_bg_phi_, true, index_bg, 1);
  class_define_index(index_bg_phi_prime_, true, index_bg, 1);
  class_define_index(index_bg_phi_prime_prime_, true, index_bg, 1);
  class_define_index(index_bg_trace_, true, index_bg, 1);
  class_define_index(index_bg_f_, true, index_bg, 1);
}

void ScalarTensorSpecies::RegisterIntegrationIndices(int& index_bi) {
  class_define_index(index_bi_phi_, true, index_bi, 1);
  class_define_index(index_bi_phi_prime_, true, index_bi, 1);
}

void ScalarTensorSpecies::SetBackgroundInitialConditions(const BackgroundICContext& ctx) {
  ctx.pvecback_integration[index_bi_phi_]       = phi_ini_;
  ctx.pvecback_integration[index_bi_phi_prime_] = phi_prime_ini_;
}

void ScalarTensorSpecies::ComputeBackground(double /*a*/,
                                            const double* pvecback_B,
                                            double* pvecback) {
  const double phi              = pvecback_B[index_bi_phi_];
  pvecback[index_bg_phi_]       = phi;
  pvecback[index_bg_phi_prime_] = pvecback_B[index_bi_phi_prime_];
  pvecback[index_bg_f_]         = F(phi);
  /* The effective density and pressure need H, and H needs every other species:
     CloseFriedmann writes them. Until then this species adds nothing to the totals. */
  pvecback[index_bg_rho_] = 0.;
  pvecback[index_bg_p_]   = 0.;
}

void ScalarTensorSpecies::CloseFriedmann(double a,
                                         double K,
                                         const double* pvecback_B,
                                         double* pvecback,
                                         double& rho_tot,
                                         double& p_tot,
                                         double& rho_r,
                                         double& rho_m) const {
  /* Jordan frame, M_pl = 1, densities in CLASS units (rho = rho_phys / 3), dots d/dt:
       (00)  f (H^2 + K/a^2) + f_dot H = rho_bare
       (ij)  -f (2 H_dot + 3 H^2 + K/a^2) = 3 p_bare + f_ddot + 2 H f_dot
     where the bare totals are every other species plus the canonical scalar. */
  const double phi       = pvecback_B[index_bi_phi_];
  const double phi_prime = pvecback_B[index_bi_phi_prime_];
  const double f         = F(phi);
  const double f_phi     = 2. * xi_ * phi;
  const double f_phiphi  = 2. * xi_;
  class_test(f <= 0.,
             "the effective Planck mass vanished: f(phi) = %g at phi = %g, a = %g",
             f,
             phi,
             a);

  const double phi_dot  = phi_prime / a;
  const double kinetic  = 0.5 * phi_dot * phi_dot;
  const double rho_bare = rho_tot + (kinetic + V(phi)) / 3.;
  const double p_bare   = p_tot + (kinetic - V(phi)) / 3.;
  const double f_dot    = f_phi * phi_dot;

  /* (00) is a quadratic in H; its positive root, in the form without cancellation.
     Without one, GR's sqrt(rho_tot) below would silently return |H|. */
  const double c     = rho_bare - f * K / (a * a);
  const double disc2 = f_dot * f_dot + 4. * f * c;
  class_test(disc2 < 0. || (f_dot >= 0. && c <= 0.),
             "the Jordan-frame Friedmann equation has no expanding solution at a = %g "
             "(bare density %g, f = %g, f_dot = %g)",
             a,
             rho_bare,
             f,
             f_dot);
  const double disc = sqrt(disc2);
  const double H    = (f_dot >= 0.) ? 2. * c / (f_dot + disc) : (disc - f_dot) / (2. * f);

  /* Klein-Gordon, box phi = V_phi - f_phi R/2, with R eliminated by the trace of the
     field equations, R = (3 box f - T)/f:  C box phi = S. box phi = -(phi_ddot + 3 H
     phi_dot) on the background, (d phi)^2 = -phi_dot^2, T is the total trace. */
  const double trace    = 3. * (-rho_bare + 3. * p_bare);
  const double C        = 1. + 1.5 * f_phi * f_phi / f;
  const double S        = dV(phi) - f_phi / (2. * f) * (3. * f_phiphi * (-2. * kinetic) - trace);
  const double phi_ddot = -S / C - 3. * H * phi_dot;
  const double f_ddot   = f_phi * phi_ddot + f_phiphi * phi_dot * phi_dot;
  const double H_dot = -(3. * p_bare + f_ddot + 2. * H * f_dot + f * (3. * H * H + K / (a * a))) /
                       (2. * f);

  pvecback[index_bg_phi_prime_prime_] = a * a * (phi_ddot + H * phi_dot);  // a' = a^2 H
  pvecback[index_bg_trace_]           = trace;

  /* The effective fluid: whatever GR's H^2 = rho_tot - K/a^2 and
     H_dot = -3/2 (rho_tot + p_tot) + K/a^2 need beyond the other species. */
  const double rho_eff     = H * H + K / (a * a) - rho_tot;
  const double p_eff       = -(2. * H_dot + 3. * H * H + K / (a * a)) / 3. - p_tot;
  pvecback[index_bg_rho_]  = rho_eff;
  pvecback[index_bg_p_]    = p_eff;
  rho_tot                 += rho_eff;
  p_tot                   += p_eff;
  /* Radiation and matter drive the expansion with G/f. */
  rho_r /= f;
  rho_m /= f;
}

void ScalarTensorSpecies::BackgroundDerivs(double /*tau*/,
                                           const double* y,
                                           double* dy,
                                           const double* pvecback) {
  dy[index_bi_phi_]       = y[index_bi_phi_prime_];
  dy[index_bi_phi_prime_] = pvecback[index_bg_phi_prime_prime_];
}

double ScalarTensorSpecies::PPrime(double a,
                                   double H,
                                   const double* pvecback_B,
                                   const double* pvecback) const {
  /* p_phi = (phi'^2/(2a^2) - V)/3, and (1/a^2)' = -2 aH / a^2. */
  const double phi       = pvecback_B[index_bi_phi_];
  const double phi_prime = pvecback_B[index_bi_phi_prime_];
  const double a_H       = a * H;
  return (phi_prime * (pvecback[index_bg_phi_prime_prime_] - a_H * phi_prime) / (a * a) -
          dV(phi) * phi_prime) /
         3.;
}

double ScalarTensorSpecies::MassSquared(const double* pvecback) const {
  /* S and C as in CloseFriedmann; their phi-derivatives as in DeltaPhiPrimePrime, at fixed
     trace and kinetic term. */
  const double a        = pvecback[bgm_->index_bg_a_];
  const double phi      = pvecback[index_bg_phi_];
  const double phi_dot  = pvecback[index_bg_phi_prime_] / a;
  const double f        = F(phi);
  const double f_phi    = 2. * xi_ * phi;
  const double f_phiphi = 2. * xi_;
  const double X2       = -phi_dot * phi_dot;
  const double T        = pvecback[index_bg_trace_];
  const double C        = 1. + 1.5 * f_phi * f_phi / f;
  const double C_phi    = 3. * f_phi * f_phiphi / f - 1.5 * pow(f_phi, 3) / (f * f);
  const double S        = dV(phi) - f_phi / (2. * f) * (3. * f_phiphi * X2 - T);
  const double S_phi    = ddV(phi) - (f_phiphi / (2. * f) - f_phi * f_phi / (2. * f * f)) *
                                         (3. * f_phiphi * X2 - T);
  return (S_phi - C_phi * S / C) / C;
}

double ScalarTensorSpecies::SlipSamplingRate(const double* pvecback) const {
  /* Inside the horizon delta phi oscillates at the frequency k, and through the slip
     psi - phi = -delta f/f the metric does too, as long as f_phi = 2 xi phi is not 0. The
     late ISW then aliases at the default source sampling: thawing gravity at the H0 World
     Cup's posterior mean (xi = -1, phi = 0.28 today) put TT 7e-3 off at l = 40-50 against
     a 8x finer sampling, Brans-Dicke 6e-3 at l < 200 (#446), against LambdaCDM's 1.1e-3.
     A rate of 20 aH |f_phi|/sqrt(f) brings it to LambdaCDM's floor at no measurable cost;
     10 leaves 2e-3. Measured: benchmarks/thawing_gravity/slip_rate.py. */
  constexpr double kSlipSamplingFactor = 20.;
  const double a                       = pvecback[bgm_->index_bg_a_];
  const double phi                     = pvecback[index_bg_phi_];
  return kSlipSamplingFactor * a * pvecback[bgm_->index_bg_H_] * fabs(2. * xi_ * phi) /
         sqrt(F(phi));
}

double ScalarTensorSpecies::QuarticOscillationRate(const double* pvecback) const {
  /* phi'' = -lambda phi^3 (per unit cosmic time) oscillates with period 7.4163/(sqrt(lambda) A)
     at amplitude A, and the energy lambda A^4/4 = phi_dot^2/2 + lambda phi^4/4 gives A. */
  if (lambda_class_ <= 0.) {
    return 0.;
  }
  const double a       = pvecback[bgm_->index_bg_a_];
  const double phi     = pvecback[index_bg_phi_];
  const double phi_dot = pvecback[index_bg_phi_prime_] / a;
  const double energy  = 0.5 * phi_dot * phi_dot + 0.25 * lambda_class_ * pow(phi, 4);
  const double A       = pow(4. * energy / lambda_class_, 0.25);
  return 2. * a * sqrt(lambda_class_) * A / 7.4163;
}

double ScalarTensorSpecies::SourceSamplingRate(const double* pvecback) const {
  /* Twice the frequency: twenty source samples per period. */
  return std::max(QuarticOscillationRate(pvecback), SlipSamplingRate(pvecback));
}

double ScalarTensorSpecies::BackgroundTableStep(const double* pvecback) const {
  /* The perturbations read phi, phi' and phi'' from the background table's spline. A quartic
     field's conformal frequency stays constant once it oscillates (a phi is a cn function of
     tau), so per e-fold it rises as 1/(aH): at the World Cup's lambda = 10^(2 alpha)/Mpc^2,
     alpha = 3.2 and sigma_i = 0.3, 150 rad per e-fold today, 6 rows per period at the default
     step, and TT 9e-3 off at low l (EMG at alpha = 3: 38x). From 12 rows per period on the
     spectra agree with 100 rows to 1e-4 (2e-3 in TT at low l for EMG, which 100 rows does not
     move further until it changes the LambdaCDM floor as well). Twenty rows: the period in ln a
     is 2 aH/rate. */
  constexpr double kRowsPerPeriod = 20.;
  const double rate               = QuarticOscillationRate(pvecback);
  if (rate <= 0.) {
    return 0.;
  }
  return 2. * pvecback[bgm_->index_bg_a_] * pvecback[bgm_->index_bg_H_] / (kRowsPerPeriod * rate);
}

void ScalarTensorSpecies::AddBackgroundOutput(OutputTable& row, const double* pvecback) const {
  row.Set("(.)rho_" + output_suffix_, pvecback[index_bg_rho_]);
  row.Set("(.)p_" + output_suffix_, pvecback[index_bg_p_]);
  row.Set("phi_" + output_suffix_, pvecback[index_bg_phi_]);
  row.Set("phi'_" + output_suffix_, pvecback[index_bg_phi_prime_]);
  row.Set("f_" + output_suffix_, pvecback[index_bg_f_]);
}

void ScalarTensorSpecies::ProcessBackgroundTable(const double* background_table,
                                                 int n_rows,
                                                 int row_stride,
                                                 const double* /*z_table*/) {
  /* Today's Newton constant in a Cavendish experiment, and gamma_PPN - 1, for a
     massless field (Boisseau et al., gr-qc/0001066), with G the constant of the action. */
  const double phi   = background_table[(n_rows - 1) * row_stride + index_bg_phi_];
  const double f     = F(phi);
  const double f_phi = 2. * xi_ * phi;
  const double f2    = f_phi * f_phi;
  G_eff_today_       = (2. * f + 4. * f2) / (f * (2. * f + 3. * f2));
  gamma_PPN_minus_1_ = -f2 / (f + 2. * f2);

  /* The centre of the unstable band of RefuseResonance, k^2/(lambda a^2 A^2) = (3/2 + sqrt(3))/2, at
     omega = 0.8472 sqrt(lambda) a A = pi QuarticOscillationRate. It stands still once the field
     oscillates, since a A is constant. */
  const double* today   = &background_table[(n_rows - 1) * row_stride];
  const double k_centre = sqrt((1.5 + sqrt(3.)) / 2.) / 0.8472 * _PI_ *
                          QuarticOscillationRate(today);
  const double aH       = today[bgm_->index_bg_a_] * today[bgm_->index_bg_H_];
  k_resonance_          = (k_centre > kResonanceMinKOverAH * aH) ? k_centre : 0.;
}

// ── Perturbations ─────────────────────────────────────────────────────────────
//
// Ma & Bertschinger's gauges, M_pl = 1, perturbations of the CLASS-unit totals
// delta_rho, (rho+p)theta, delta_p, (rho+p)sigma, which include the canonical scalar.
// Perturbing G_mu^nu = [T_mu^nu + nabla^nu nabla_mu f - delta_mu^nu box f]/f, the
// Einstein equations (four in synchronous gauge, two in Newtonian) gain the terms in
// delta f = f_phi delta phi below, and reduce to CLASS's GR lines at f = 1, delta f = 0.
// Derivations in the design specs.

double ScalarTensorSpecies::DeltaPhiDot(const PerturbLayout& layout,
                                        const perturb_vector* pv,
                                        const double* y,
                                        const double* pvecback,
                                        const perturb_workspace* ppw) const {
  if (ppw->scalar_ctx.gauge == static_cast<int>(possible_gauges::synchronous)) {
    return y[layout.idx_phi_prime];
  }
  return y[layout.idx_phi_prime] + 3. * pvecback[index_bg_phi_prime_] * y[pv->index_pt_phi];
}

double ScalarTensorSpecies::DeltaPhiPrime(const PerturbLayout& layout,
                                          const double* y,
                                          const perturb_workspace* ppw) const {
  if (ppw->scalar_ctx.gauge == static_cast<int>(possible_gauges::synchronous)) {
    return y[layout.idx_phi_prime];
  }
  return y[layout.idx_phi_prime] +
         ppw->pvecback[index_bg_phi_prime_] *
             (ppw->pvecmetric[ppw->index_mt_psi] + 3. * y[ppw->pv->index_pt_phi]);
}

ScalarTensorSpecies::Coupling ScalarTensorSpecies::CouplingAt(const double* y,
                                                              const perturb_workspace* ppw) const {
  const auto& layout = static_cast<const PerturbLayout&>(
      *ppw->pv->species_layouts[collection_index_]);
  const double* pvecback = ppw->pvecback.data();
  const double phi       = pvecback[index_bg_phi_];
  const double phi_prime = pvecback[index_bg_phi_prime_];
  const double f_phi     = 2. * xi_ * phi;
  const double f_phiphi  = 2. * xi_;

  Coupling c;
  c.a        = pvecback[bgm_->index_bg_a_];
  c.aH       = c.a * pvecback[bgm_->index_bg_H_];
  c.f        = F(phi);
  c.f_prime  = f_phi * phi_prime;
  c.dphi     = y[layout.idx_phi];
  c.dphi_dot = DeltaPhiDot(layout, ppw->pv.get(), y, pvecback, ppw);
  c.df       = f_phi * c.dphi;
  c.df_dot   = f_phi * c.dphi_dot + f_phiphi * phi_prime * c.dphi;
  return c;
}

double ScalarTensorSpecies::DeltaPhiPrimePrime(double k,
                                               const double* y,
                                               const perturb_workspace* ppw) const {
  /* Perturbed Klein-Gordon in trace form, C box phi = S (see CloseFriedmann), with
       box phi -> -[delta phi'' + 2 aH delta phi' + k^2 delta phi + h' phi'/2] / a^2,
       (d phi)^2 = -phi'^2/a^2 -> -2 phi' dphi_dot/a^2, delta T = 3 (-delta rho + 3 delta p),
     and in Newtonian gauge, with q = delta phi' - phi' (psi + 3 phi_N),
       box phi -> -[q' + 2 aH q + k^2 delta phi]/a^2 - (psi - 3 phi_N) box phi,
     which has no derivative of psi or phi_N. It needs only the metric and the totals, both
     ready before the species' derivatives run. */
  const Coupling c       = CouplingAt(y, ppw);
  const double* pvecback = ppw->pvecback.data();
  const double phi       = pvecback[index_bg_phi_];
  const double phi_prime = pvecback[index_bg_phi_prime_];
  const double a2        = c.a * c.a;
  const double f_phi     = 2. * xi_ * phi;
  const double f_phiphi  = 2. * xi_;
  const double f         = c.f;

  const double C     = 1. + 1.5 * f_phi * f_phi / f;
  const double C_phi = 3. * f_phi * f_phiphi / f - 1.5 * pow(f_phi, 3) / (f * f);
  const double X2    = -phi_prime * phi_prime / a2;
  const double dX2   = -2. * phi_prime * c.dphi_dot / a2;
  const double T     = pvecback[index_bg_trace_];
  const double dT    = 3. * (-ppw->delta_rho + 3. * ppw->delta_p);
  const double S     = dV(phi) - f_phi / (2. * f) * (3. * f_phiphi * X2 - T);
  const double dS    = ddV(phi) * c.dphi -
                       (f_phiphi / (2. * f) - f_phi * f_phi / (2. * f * f)) * c.dphi *
                           (3. * f_phiphi * X2 - T) -
                       f_phi / (2. * f) * (3. * f_phiphi * dX2 - dT);

  const auto& layout = static_cast<const PerturbLayout&>(
      *ppw->pv->species_layouts[collection_index_]);
  const double field = -2. * c.aH * y[layout.idx_phi_prime] - k * k * c.dphi -
                       a2 / C * (dS - C_phi * c.dphi * S / C);
  if (ppw->scalar_ctx.gauge == static_cast<int>(possible_gauges::synchronous)) {
    return field - 0.5 * ppw->pvecmetric[ppw->index_mt_h_prime] * phi_prime;
  }
  return field - a2 * S / C * (ppw->pvecmetric[ppw->index_mt_psi] - 3. * y[ppw->pv->index_pt_phi]);
}

double ScalarTensorSpecies::HPrime(double k, const double* y, const perturb_workspace* ppw) const {
  /* 00: k^2 eta - aH h'/2 = [-1.5 a^2 delta rho + (3 aH df' + k^2 df + 3 aH^2 df + f' h'/2)/2]/f */
  const Coupling c = CouplingAt(y, ppw);
  const double k2  = k * k;
  const double eta = y[ppw->pv->index_pt_eta];
  return (k2 * eta + (1.5 * c.a * c.a * ppw->delta_rho -
                      0.5 * (3. * c.aH * c.df_dot + k2 * c.df + 3. * c.aH * c.aH * c.df)) /
                         c.f) /
         (0.5 * c.aH + 0.25 * c.f_prime / c.f);
}

double ScalarTensorSpecies::EtaPrime(double k,
                                     const double* y,
                                     const perturb_workspace* ppw) const {
  /* 0i: k^2 eta' = [1.5 a^2 (rho+p) theta + k^2 (df' - aH df)/2]/f */
  const Coupling c = CouplingAt(y, ppw);
  const double k2  = k * k;
  return (1.5 * c.a * c.a * ppw->rho_plus_p_theta + 0.5 * k2 * (c.df_dot - c.aH * c.df)) /
         (c.f * k2);
}

double ScalarTensorSpecies::HPrimePrime(double k,
                                        const double* y,
                                        const perturb_workspace* ppw) const {
  /* ii: h'' = -2 aH h' + 2 k^2 eta
               - [9 a^2 delta p + 3 df'' + 3 aH df' + 2 k^2 df + f' h' + 3 (2 aH' + aH^2) df]/f,
     with (aH)' = a^2 H^2 + a H'. */
  const Coupling c       = CouplingAt(y, ppw);
  const double* pvecback = ppw->pvecback.data();
  const double k2        = k * k;
  const double eta       = y[ppw->pv->index_pt_eta];
  const double phi       = pvecback[index_bg_phi_];
  const double phi_prime = pvecback[index_bg_phi_prime_];
  const double f_phi     = 2. * xi_ * phi;
  const double f_phiphi  = 2. * xi_;
  const double aH_prime  = c.aH * c.aH + c.a * pvecback[bgm_->index_bg_H_prime_];
  const double h_prime   = ppw->pvecmetric[ppw->index_mt_h_prime];
  const double ddf       = f_phi * DeltaPhiPrimePrime(k, y, ppw) +
                           2. * f_phiphi * phi_prime * c.dphi_dot +
                           f_phiphi * pvecback[index_bg_phi_prime_prime_] * c.dphi;
  return -2. * c.aH * h_prime + 2. * k2 * eta -
         (9. * c.a * c.a * ppw->delta_p + 3. * ddf + 3. * c.aH * c.df_dot + 2. * k2 * c.df +
          c.f_prime * h_prime + 3. * (2. * aH_prime + c.aH * c.aH) * c.df) /
             c.f;
}

double ScalarTensorSpecies::AlphaPrime(double k,
                                       const double* y,
                                       const perturb_workspace* ppw) const {
  /* Traceless ij: alpha' = -2 aH alpha + eta - [4.5 (a^2/k^2)(rho+p) sigma + df + f' alpha]/f.
     In Newtonian gauge this is the scalar's gravitational slip, psi - phi = -df/f. */
  const Coupling c   = CouplingAt(y, ppw);
  const double eta   = y[ppw->pv->index_pt_eta];
  const double alpha = ppw->pvecmetric[ppw->index_mt_alpha];
  const double a2_k2 = c.a * c.a / (k * k);
  return -2. * c.aH * alpha + eta -
         (4.5 * a2_k2 * ppw->rho_plus_p_shear + c.df + c.f_prime * alpha) / c.f;
}

double ScalarTensorSpecies::Psi(double k, const double* y, const perturb_workspace* ppw) const {
  /* Traceless ij: psi = phi_N - [4.5 (a^2/k^2)(rho+p) sigma + df]/f */
  const Coupling c = CouplingAt(y, ppw);
  return y[ppw->pv->index_pt_phi] -
         (4.5 * c.a * c.a / (k * k) * ppw->rho_plus_p_shear + c.df) / c.f;
}

double ScalarTensorSpecies::PhiPrime(double k,
                                     const double* y,
                                     const perturb_workspace* ppw) const {
  /* 0i: phi_N' = -aH psi + [1.5 (a^2/k^2)(rho+p) theta + (df' - f' psi - aH df)/2]/f */
  const Coupling c = CouplingAt(y, ppw);
  return -c.aH * ppw->pvecmetric[ppw->index_mt_psi] +
         (1.5 * c.a * c.a / (k * k) * ppw->rho_plus_p_theta + 0.5 * (c.df_dot - c.aH * c.df)) / c.f;
}

double ScalarTensorSpecies::InitialAlpha(double k,
                                         double eta,
                                         double delta_rho,
                                         double rho_plus_p_theta,
                                         const double* y,
                                         const perturb_workspace* ppw) const {
  /* The constraints of HPrime and EtaPrime, solved for alpha. With aH_f = aH + f'/(2f),
       k^2 eta - aH_f h'/2 = [-1.5 a^2 delta rho + (3 aH df' + k^2 df + 3 aH^2 df)/2]/f. */
  const Coupling c    = CouplingAt(y, ppw);
  const double k2     = k * k;
  const double a2     = c.a * c.a;
  const double aH_f   = c.aH + 0.5 * c.f_prime / c.f;
  const double field  = 0.5 * (3. * c.aH * c.df_dot + k2 * c.df + 3. * c.aH * c.aH * c.df);
  const double f_etap = 1.5 * a2 * rho_plus_p_theta / k2 + 0.5 * (c.df_dot - c.aH * c.df);
  return (eta + (1.5 * a2 * delta_rho - field + 3. * aH_f * f_etap) / (c.f * k2)) / aH_f;
}

void ScalarTensorSpecies::RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                                      perturb_vector* /*pv*/,
                                                      const precision* /*ppr*/,
                                                      int& index_pt,
                                                      const perturb_workspace* /*ppw*/,
                                                      int /*gauge*/) {
  auto& layout         = static_cast<PerturbLayout&>(base);
  layout.idx_phi       = index_pt++;
  layout.idx_phi_prime = index_pt++;
}

void ScalarTensorSpecies::PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                                        double /*tau*/,
                                        const double* y,
                                        double* dy,
                                        const perturb_parameters_and_workspace& ppaw) const {
  const auto& layout           = static_cast<const PerturbLayout&>(base);
  const perturb_workspace* ppw = ppaw.ppw;
  dy[layout.idx_phi]           = DeltaPhiPrime(layout, y, ppw);
  dy[layout.idx_phi_prime]     = DeltaPhiPrimePrime(ppw->scalar_ctx.k, y, ppw);
  if (lambda_class_ > 0.) {
    RefuseResonance(ppw->scalar_ctx.k, y, ppw);
  }
}

void ScalarTensorSpecies::RefuseResonance(double k,
                                          const double* y,
                                          const perturb_workspace* ppw) const {
  /* Once oscillating, a phi is a cn function of conformal time with frequency
     omega = 0.8472 sqrt(lambda) a A, and the fluctuations obey Lame's equation, whose band
     3/2 < k^2/(lambda a^2 A^2) < sqrt(3) is unstable: they grow as exp(0.036 sqrt(lambda) a A tau)
     (Greene, Kofman, Linde and Starobinsky, hep-ph/9705347). These equations reproduce the band
     and that rate to 6%. Nothing in linear theory stops the growth: within the H0 World Cup's
     priors the field's perturbation in the band comes to outweigh everything else in the metric
     by up to 1e10 today, where the real field would long have fragmented into radiation at a
     fraction of its energy density, about 1e-5 of the total today.

     The growth is exponential in 10^(alpha/2), and how soon it shows depends on how strongly
     the coupling seeds it (a background estimate of the growth, mu times the integral of
     sqrt(lambda) a A, broke at 14.5 e-folds for EMG at sigma_i = 0.2 and was harmless at 17.7 for
     sigma_i = 0.4), so the point is judged by what the resonance does: once the field's terms in
     the 00 Einstein equation exceed a tenth of everything else's in a mode after z = 3, linear
     theory no longer gives the late metric that the ISW effect and lensing read. Measured over the
     calendar's priors (benchmarks/calendar_bugs/rnr/): low-l TT moves 2e-3 from its trend at a
     share of 0.07, 1.5e-2 at 0.16 and 15% at 0.37, where cosmic variance there is 10-30%; the
     share grows tenfold within 0.1 in alpha. (This throws at the first step past the limit, so the
     share it reports is always about 0.1, however far the resonance would go.)

     The band is 7% wide in k, and a run's modes may step over it, so the module puts one mode at its
     centre (ResonantWavenumber; #569,
     docs/superpowers/specs/2026-12-27-majoron-fluid-emg-guard-design.md).

     In the band the growth per e-fold is 0.03 k/aH, so only modes well inside the horizon can
     resonate. The others are left alone: near the horizon the field's share depends on the gauge
     and reaches a tenth with no resonance at all (Brans-Dicke with omega = 50 today, at
     k = 2e-4/Mpc). */
  constexpr double kCheckFromA        = 0.25;
  constexpr double kMaxResonanceShare = 0.1;
  const Coupling c                    = CouplingAt(y, ppw);
  if (c.a < kCheckFromA || k < kResonanceMinKOverAH * c.aH) {
    return;
  }
  const double* pvecback = ppw->pvecback.data();
  const double phi       = pvecback[index_bg_phi_];
  const double phi_prime = pvecback[index_bg_phi_prime_];
  const double a2        = c.a * c.a;
  const double delta_rho = (phi_prime * c.dphi_dot / a2 + dV(phi) * c.dphi) / 3.;
  const double field     = 1.5 * a2 * delta_rho +
                           0.5 * (3. * c.aH * c.df_dot + k * k * c.df + 3. * c.aH * c.aH * c.df);
  const double rest      = 1.5 * a2 * (ppw->delta_rho - delta_rho);
  class_test(fabs(field) > kMaxResonanceShare * fabs(rest),
             "the quartic field's perturbation at k = %g/Mpc sources %.3g times the rest of the "
             "00 Einstein equation at z = %.3g (more than %g): its parametric resonance has "
             "grown it beyond linear perturbation theory (lambda_st too large for phi_ini_st, "
             "or xi_st)",
             k,
             fabs(field / rest),
             1. / c.a - 1.,
             kMaxResonanceShare);
}

BaseSpecies::StressEnergyContribution ScalarTensorSpecies::StressEnergy(
    const BaseSpecies::PerturbLayout& base,
    const perturb_vector* pv,
    const double* y,
    const double* pvecback,
    const perturb_workspace* ppw) const {
  /* The canonical scalar, in CLASS units; the coupling acts through the Einstein
     equations, not here. */
  const auto& layout     = static_cast<const PerturbLayout&>(base);
  const double phi       = pvecback[index_bg_phi_];
  const double phi_prime = pvecback[index_bg_phi_prime_];
  const double a2        = ppw->scalar_ctx.a2;
  const double dphi      = y[layout.idx_phi];
  const double dphi_dot  = DeltaPhiDot(layout, pv, y, pvecback, ppw);
  const double kinetic   = 0.5 * phi_prime * phi_prime / a2;

  StressEnergyContribution se;
  se.rho              = (kinetic + V(phi)) / 3.;
  se.p                = (kinetic - V(phi)) / 3.;
  se.delta_rho        = (phi_prime * dphi_dot / a2 + dV(phi) * dphi) / 3.;
  se.rho_plus_p_theta = ppw->scalar_ctx.k2 * phi_prime * dphi / (3. * a2);
  se.delta_p          = (phi_prime * dphi_dot / a2 - dV(phi) * dphi) / 3.;
  return se;
}

void ScalarTensorSpecies::ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                                                 double* y,
                                                 const PerturbIcContext& /*ctx*/) {
  /* Adiabatic: the field is frozen by Hubble friction, so delta phi = -phi' delta tau
     vanishes at leading order. */
  const auto& layout      = static_cast<const PerturbLayout&>(base);
  y[layout.idx_phi]       = 0.;
  y[layout.idx_phi_prime] = 0.;
}

void ScalarTensorSpecies::PerturbSynchronousToNewtonian(const BaseSpecies::PerturbLayout& base,
                                                        double* y,
                                                        const PerturbIcContext& ctx) {
  /* delta phi += phi' alpha, and delta phi' into q: with psi = alpha' + aH alpha, both alpha'
     and psi drop out. */
  const auto& layout       = static_cast<const PerturbLayout&>(base);
  const double* pvecback   = ctx.ppw->pvecback.data();
  const double phi_prime   = pvecback[index_bg_phi_prime_];
  const double phi_pp      = pvecback[index_bg_phi_prime_prime_];
  y[layout.idx_phi]       += phi_prime * ctx.alpha;
  y[layout.idx_phi_prime] += (phi_pp - ctx.a_prime_over_a * phi_prime) * ctx.alpha -
                             3. * phi_prime * y[ctx.ppw->pv->index_pt_phi];
}

void ScalarTensorSpecies::CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                                        const BaseSpecies::PerturbLayout& new_base,
                                                        const double* old_y,
                                                        double* new_y,
                                                        const PerturbSwitchContext& /*ctx*/) const {
  const auto& old_layout          = static_cast<const PerturbLayout&>(old_base);
  const auto& new_layout          = static_cast<const PerturbLayout&>(new_base);
  new_y[new_layout.idx_phi]       = old_y[old_layout.idx_phi];
  new_y[new_layout.idx_phi_prime] = old_y[old_layout.idx_phi_prime];
}

void ScalarTensorSpecies::AddPerturbationOutput(OutputTable& row,
                                                const BaseSpecies::PerturbLayout& base,
                                                double /*tau*/,
                                                const double* y,
                                                const PerturbationsModule& /*mod*/,
                                                const perturb_workspace* ppw) const {
  /* In Newtonian gauge whatever the gauge of the run, like the other species' columns. */
  const auto& layout     = static_cast<const PerturbLayout&>(base);
  const double* pvecback = ppw->pvecback.data();
  const double phi_prime = pvecback[index_bg_phi_prime_];
  double dphi            = y[layout.idx_phi];
  double dphi_prime      = DeltaPhiPrime(layout, y, ppw);
  if (ppw->scalar_ctx.gauge == static_cast<int>(possible_gauges::synchronous)) {
    const double alpha  = ppw->pvecmetric[ppw->index_mt_alpha];
    dphi               += phi_prime * alpha;
    dphi_prime         += pvecback[index_bg_phi_prime_prime_] * alpha +
                          phi_prime * ppw->pvecmetric[ppw->index_mt_alpha_prime];
  }
  row.Set("delta_phi_" + output_suffix_, dphi);
  row.Set("delta_phi_prime_" + output_suffix_, dphi_prime);
}

// ── Factory ───────────────────────────────────────────────────────────────────

void ScalarTensorSpecies::RefuseUnsupportedSetups(const SpeciesBuildContext& ctx, const char* who) {
  /* Implemented for scalar modes, adiabatic initial conditions and a flat universe. Anything
     else would run GR's equations or unchecked ones. (N-body-gauge sources are refused by the
     perturbations module, which knows every route.) */
  auto key_has = [&](const char* key, std::initializer_list<const char*> needles) {
    const auto value = ctx.pfc->get<std::string>(key);
    if (!value) {
      return false;
    }
    return std::any_of(needles.begin(), needles.end(), [&value](const char* needle) {
      return value->find(needle) != std::string::npos;
    });
  };
  class_test_severe(key_has("modes", {"t", "T", "v", "V"}),
                    "%s is implemented for scalar modes only (its tensor modes would need the "
                    "friction f'/f)",
                    who);
  class_test_severe(key_has("ic", {"bi", "BI", "cdi", "CDI", "nid", "NID", "niv", "NIV"}),
                    "%s is implemented for adiabatic initial conditions only",
                    who);
  /* Severe although Omega_k is numeric: this is a structural limit, and as a computation
     error a sampler varying Omega_k would reject every point instead of reporting it. */
  class_test_severe(ctx.pba->Omega0_k != 0., "%s is implemented for a flat universe only", who);
}

std::vector<Named> ScalarTensorSpecies::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;
  const auto xi = ctx.pfc->get<double>("xi_st");
  if (!xi) {
    return result;
  }

  const auto phi_ini = ctx.pfc->get<double>("phi_ini_st");
  class_test_severe(!phi_ini,
                    "the scalar-tensor species (xi_st) needs 'phi_ini_st', the field at the "
                    "start of the integration in units of the reduced Planck mass");
  const double N             = ctx.pfc->get_or("N_st", 1.);
  const double lambda        = ctx.pfc->get_or("lambda_st", 0.);
  const double phi_prime_ini = ctx.pfc->get_or("phi_prime_ini_st", 0.);
  const auto Omega_Lambda    = ctx.pfc->get<double>("Omega_Lambda_st");

  RefuseUnsupportedSetups(ctx, "the scalar-tensor species");

  auto species = std::make_unique<ScalarTensorSpecies>(*ctx.pba,
                                                       *xi,
                                                       N,
                                                       lambda,
                                                       3. * ctx.pba->H0 * ctx.pba->H0 *
                                                           Omega_Lambda.value_or(0.),
                                                       *phi_ini,
                                                       phi_prime_ini);
  /* Shoot the potential's constant unless given: DoShooting writes the resolved value
     back as Omega_Lambda_st for the final build. */
  species->needs_shooting_ = !Omega_Lambda.has_value();
  result.push_back({"ScalarTensor", std::move(species)});
  return result;
}
