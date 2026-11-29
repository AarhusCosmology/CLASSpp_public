#pragma once

#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "scalar_tensor_species.h"

/**
 * Thawing gravity (H0 World Cup, arXiv:2607.13283 sec. "Thawing gravity"; Ye 2411.11743;
 * Ye, Martinelli, Hu and Silvestri 2407.15832): the scalar-tensor theory of
 * ScalarTensorSpecies with an exponential potential and no cosmological constant,
 *
 *   S = ∫ d^4x √-g [ (1 + ξ φ²) R/2 − (∂φ)²/2 − V0 exp(−λ φ) ] + S_m ,   M_pl = 1.
 *
 * ξ is the World Cup's, minus Ye's: ξ < −3/16 is Ye's GR attractor (φ oscillates around 0
 * in matter domination), −3/16 < ξ < 0 his scaling solution. The background closure and
 * every perturbation equation are ScalarTensorSpecies'; this class supplies the potential,
 * the closure of the budget and the source-sampling rate.
 *
 * The model has no Λ, so this species closes the budget (ClosureSpecies::ThawingGravity,
 * whenever lambda_tg is given): V0 is shot so that the effective density today is the
 * closure value, i.e. H(z = 0) = H0.
 *
 * Design: docs/superpowers/specs/2026-11-29-thawing-gravity-design.md
 */
class ThawingGravitySpecies : public ScalarTensorSpecies {
 public:
  static constexpr std::string_view kTypeName = "thawing_gravity";

  ThawingGravitySpecies(const background& pba,
                        double xi,
                        double lambda,
                        double Omega_V0,
                        double phi_ini,
                        double phi_prime_ini,
                        double Omega_closure);

  static std::vector<Named> CreateAll(const SpeciesBuildContext& ctx);

  /** V0 exp(−λ φ), with V0 = 3 H0² Omega_V0_tg, in CLASS units (1/Mpc²). */
  double V(double phi) const override;
  double dV(double phi) const override;
  double ddV(double phi) const override;

  /** The closure value: the effective density today is shot to it. */
  double GetOmega0() const override {
    return Omega_closure_;
  }
  /** Omega_V0_tg, the shot V0 in units of 3 H0^2 (Ye quotes it), and ScalarTensorSpecies'. */
  std::optional<double> GetParam(const std::string& name) const override;
  std::vector<ShootingTarget> GetShootingTargets() const override;
  void ComputeShootingGuess(const SpeciesBuildContext& ctx,
                            std::vector<double>& guess,
                            std::vector<double>& dxdy) const override;
  /** The effective density today minus this build's closure value, not the target recorded
   *  at discovery: the closure moves with h when 100*theta_s is shot alongside. */
  double ComputeShootingResidual(const ShootingResidualContext& ctx,
                                 const ShootingTarget& target) const override;

  /** omega/pi for the field's oscillation in conformal time, a sqrt(m^2)/pi with m^2 from
   *  ScalarTensorSpecies::MassSquared (0 where m^2 <= 0), or the slip's rate if larger. In
   *  matter domination at small phi, m^2 = -3 xi H^2: the GR attractor oscillates about
   *  sqrt(48|xi| - 9)/4 radians per e-fold. */
  double SourceSamplingRate(const double* pvecback) const override;

 private:
  double lambda_        = 0.;
  double V0_            = 0.;  // 3 H0^2 Omega_V0_tg, 1/Mpc^2
  double Omega_closure_ = 0.;
  bool needs_shooting_  = false;
};
