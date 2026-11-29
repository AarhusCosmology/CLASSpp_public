#include "thawing_gravity_species.h"

#include <algorithm>
#include <cmath>

#include "background.h"
#include "background_module.h"
#include "constants.h"
#include "errors.h"
#include "parser.h"

ThawingGravitySpecies::ThawingGravitySpecies(const background& pba,
                                             double xi,
                                             double lambda,
                                             double Omega_V0,
                                             double phi_ini,
                                             double phi_prime_ini,
                                             double Omega_closure)
    : ScalarTensorSpecies("ThawingGravity", "tg", pba, xi, 1., phi_ini, phi_prime_ini),
      lambda_(lambda), V0_(3. * pba.H0 * pba.H0 * Omega_V0), Omega_closure_(Omega_closure) {}

double ThawingGravitySpecies::V(double phi) const {
  return V0_ * exp(-lambda_ * phi);
}
double ThawingGravitySpecies::dV(double phi) const {
  return -lambda_ * V(phi);
}
double ThawingGravitySpecies::ddV(double phi) const {
  return lambda_ * lambda_ * V(phi);
}

std::optional<double> ThawingGravitySpecies::GetParam(const std::string& name) const {
  if (name == "Omega_V0_tg") {
    return V0_ / (3. * pba_.H0 * pba_.H0);
  }
  return ScalarTensorSpecies::GetParam(name);
}

std::vector<ShootingTarget> ThawingGravitySpecies::GetShootingTargets() const {
  if (needs_shooting_) {
    return {{"Omega_tg", "Omega_V0_tg", Omega_closure_}};
  }
  return {};
}

void ThawingGravitySpecies::ComputeShootingGuess(const SpeciesBuildContext& /*ctx*/,
                                                 std::vector<double>& guess,
                                                 std::vector<double>& dxdy) const {
  /* The frozen field's: V(phi_ini) = 3 H0^2 Omega_closure. The residual (inherited: the
     effective density today minus the target) then moves by Omega_closure per unit change
     of V0 relative to the guess. */
  const double frozen = exp(lambda_ * phi_ini_);
  guess.push_back(Omega_closure_ * frozen);
  dxdy.push_back(frozen);
}

double ThawingGravitySpecies::ComputeShootingResidual(const ShootingResidualContext& ctx,
                                                      const ShootingTarget& /*target*/) const {
  /* The closure value 1 - Omega_k - (all other species) depends on h through every
     omega_X/h^2: with 100*theta_s shot alongside, the value recorded at discovery is stale
     after the first step, and H(0) came out 0.6% off H0. This build's own value is current. */
  return Rho(ctx.bg_today) / (ctx.pba->H0 * ctx.pba->H0) - Omega_closure_;
}

double ThawingGravitySpecies::SourceSamplingRate(const double* pvecback) const {
  const double m2   = MassSquared(pvecback);
  const double slip = SlipSamplingRate(pvecback);
  if (m2 <= 0.) {
    return slip;
  }
  return std::max(pvecback[bgm_->index_bg_a_] * sqrt(m2) / _PI_, slip);
}

// ── Factory ───────────────────────────────────────────────────────────────────

std::vector<Named> ThawingGravitySpecies::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;
  const auto lambda = ctx.pfc->get<double>("lambda_tg");
  if (!lambda) {
    return result;
  }
  /* It closes the budget (InputModule sets ClosureSpecies::ThawingGravity whenever lambda_tg
     is given), so it is built in Pass 2 of ConstructSpecies, from the closure value. */
  if (!ctx.omega0_closure_override.has_value()) {
    return result;
  }

  /* The World Cup samples xi phi_ini^2; Ye's PRL starts at phi = 0, where only xi itself
     can be given. */
  const auto xi_given     = ctx.pfc->get<double>("xi_tg");
  const auto xi_phi_ini2  = ctx.pfc->get<double>("xi_phi_ini2_tg");
  const double phi_ini    = ctx.pfc->get_or("phi_ini_tg", 0.);
  const double phi_prime  = ctx.pfc->get_or("phi_prime_ini_tg", 0.);
  const auto Omega_V0     = ctx.pfc->get<double>("Omega_V0_tg");
  const double Omega_clos = *ctx.omega0_closure_override;
  class_test_severe(xi_given && xi_phi_ini2,
                    "In input file, you can only enter one of xi_tg or xi_phi_ini2_tg, choose one");
  ScalarTensorSpecies::RefuseUnsupportedSetups(ctx, "thawing gravity");

  /* NUMERIC errors (class_test): a sampler rejects the point */
  double xi = xi_given.value_or(0.);
  if (xi_phi_ini2) {
    class_test(phi_ini == 0. && *xi_phi_ini2 != 0.,
               "xi_phi_ini2_tg = %g at phi_ini_tg = 0 leaves xi undefined",
               *xi_phi_ini2);
    xi = (phi_ini == 0.) ? 0. : *xi_phi_ini2 / (phi_ini * phi_ini);
  }
  class_test(1. + xi * phi_ini * phi_ini <= 0.,
             "the effective Planck mass is not positive at the start: 1 + xi phi_ini^2 = %g",
             1. + xi * phi_ini * phi_ini);
  class_test(Omega_clos <= 0.,
             "thawing gravity closes the budget but the other species leave it %g",
             Omega_clos);
  /* The shooting steps here when no V0 closes the budget: a steep potential (lambda = 5
     from phi_ini = -20) rolls onto its tracker, whose density today (0.04-0.24 of the
     critical one, for any V0 over five decades) cannot reach the closure value. */
  class_test(Omega_V0.has_value() && *Omega_V0 <= 0.,
             "Omega_V0_tg = %g: the potential must be positive. If the shooting for V0 stepped "
             "here, no V0 closes the budget, as when a steep potential rolls onto its tracker",
             Omega_V0.value_or(0.));

  /* Until DoShooting has resolved Omega_V0_tg, the build carries the shooting guess. */
  auto species = std::make_unique<ThawingGravitySpecies>(*ctx.pba,
                                                         xi,
                                                         *lambda,
                                                         Omega_V0.value_or(Omega_clos *
                                                                           exp(*lambda * phi_ini)),
                                                         phi_ini,
                                                         phi_prime,
                                                         Omega_clos);
  species->needs_shooting_ = !Omega_V0.has_value();
  result.push_back({"ThawingGravity", std::move(species)});
  return result;
}
