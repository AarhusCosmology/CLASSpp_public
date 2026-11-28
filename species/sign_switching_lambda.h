#pragma once

#include "lambda.h"

/**
 * Sign-switching cosmological constant (Lambda_s CDM; Akarsu et al., arXiv:2108.09239, 2211.05742;
 * H0 World Cup, arXiv:2607.13283): an AdS vacuum -Lambda before z_t and the dS vacuum +Lambda after
 * it, Lambda sgn(z_t - z).
 *
 * The step is smoothed by a tanh in ln a,
 *
 *   rho_Lambda(a) = rho_Lambda,0 S(a) / S(1),
 *   S(a) = tanh[eta (ln a - ln a_t)],   a_t = 1/(1 + z_t),
 *
 * with the pressure of the continuity equation, p = -rho - (1/3) d rho/d ln a. The normalisation by
 * S(1) keeps rho_Lambda,0 today's density, so the species closes the budget as a constant Lambda
 * does. The width is in ln a so that the background table, uniform in ln a, resolves it equally at
 * every z_t. This is a smooth model by choice: a true step makes H jump, and the line-of-sight
 * integrals would need the boundary term of the pressure's delta function. The sharp limit is
 * reached by brute force (eta = 200 with a finer background table and integration; see
 * explanatory.ini 8c3). Lambda has no perturbations here either, as in the papers. Since rho + p
 * is not zero, that holds in one gauge only: the synchronous one, the only one allowed.
 *
 * Built by LambdaSpecies::CreateAll under the name "Lambda" when 'z_switch_lambda' is given.
 * See docs/superpowers/specs/2026-11-28-sign-switching-lambda-design.md.
 */
class SignSwitchingLambdaSpecies : public LambdaSpecies {
 public:
  /** Default sharpness, per unit ln a; see the spec for the convergence measurement that set it. */
  static constexpr double kDefaultEta = 20.;

  SignSwitchingLambdaSpecies(const background& pba,
                             double omega0_lambda,
                             double z_switch,
                             double eta);

  void RegisterBackgroundIndices(int& index_bg) override;
  void ComputeBackground(double a, const double* pvecback_B, double* pvecback) override;
  void AddBackgroundOutput(OutputTable& row, const double* pvecback) const override;

  /** p = -rho - (1/3) d rho/d ln a: a Lambda that varies obeys the continuity equation, as the
   *  Bianchi identity demands (2211.05742 sec. II). With p = -rho the background's H' (from rho +
   *  p) is not dH/dtau around the switch, and HMcode 2020's growth, which takes a''/a from rho +
   *  3p, was 4% off the background's D. */
  double P(const double* pvecback) const override;

  /** p varies, so p' = a H dp/d ln a (the base class's 0 holds for a constant only). */
  double PPrime(double a,
                double H,
                const double* pvecback_B,
                const double* pvecback) const override;

  std::optional<double> GetParam(const std::string& name) const override;

  void SetBackgroundModule(const BackgroundModule* bgm) override {
    bgm_ = bgm;
  }

  /** a'/a / max(|ln a - ln a_t|, 1/eta), in 1/Mpc of conformal time. At the default
   *  perturb_sampling_stepsize each source step covers a tenth of the distance left to the switch,
   *  and within the switch 1/(10 eta) in ln a. The sampling reads the rate where it stands, so the
   *  rate of the switch itself (eta a'/a sech^2) would be seen too late: the step just before a
   *  sharp switch (eta = 200, 0.005 wide) is the late-ISW one, 0.1 in ln a, and stepped over it
   *  (one extra sample in 600). */
  double SourceSamplingRate(const double* pvecback) const override;

 private:
  double z_switch_;
  double eta_;
  double ln_a_switch_;
  double S_today_;
  const BackgroundModule* bgm_ = nullptr;
  int index_bg_p_lambda_       = -1;
};
