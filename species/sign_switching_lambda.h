#pragma once

#include <vector>

#include "lambda.h"
#include "ppf_component.h"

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
 * every z_t. The sharp limit is reached by brute force (eta = 200 with a finer background table and
 * integration; see explanatory.ini 8c3).
 *
 * Around the switch rho + p is not zero, so the perturbations must conserve stress-energy too: an
 * unperturbed Lambda_s breaks the perturbed continuity equation there, and the Einstein equations
 * then disagree with each other (the late-ISW source saw a kick that the potentials did not have).
 * The perturbations are those of the PPF closure (PpfComponent): on large scales Lambda_s comoves
 * with the rest of the universe, inside c_Gamma k_H it is smooth. The closure reads rho, p and p'
 * only, so rho crossing zero (w = p/rho infinite) does not trouble it. Both gauges are allowed.
 *
 * Built by LambdaSpecies::CreateAll under the name "Lambda" when 'z_switch_lambda' is given.
 * See docs/superpowers/specs/2026-11-28-sign-switching-lambda-design.md and
 * docs/superpowers/specs/2026-12-16-sign-switching-lambda-ppf-design.md.
 */
class SignSwitchingLambdaSpecies : public LambdaSpecies, public PpfComponent {
 public:
  /** Default sharpness, per unit ln a; see the spec for the convergence measurement that set it. */
  static constexpr double kDefaultEta = 20.;

  /** Safe under rkdp45 for any input, for a structural reason: the PPF closure caps Gamma's
   *  stiffness at aH (1 + c_gamma_k_H_square_max), as for the PPF fluid, and for Lambda_s rho + p
   *  <= 0, so Gamma's coupling through alpha adds a growing mode, never a stiff one. The switch is
   *  sharp in time only, which the step control resolves (accuracy, not stability). Measured on
   *  2026-12-16 (z_t = 1.2, 1.7, 3, default eta): at the default tolerance rkdp45 is as close to
   *  ndf15 at 1e-6 as ndf15 at the default tolerance (TT <= 4e-5 of its peak, TE <= 6e-6, P(k) <=
   *  3e-5, against ndf15's 7e-5, 6e-5, 5e-5) and 30% faster. See
   *  BaseSpecies::SupportsExplicitPerturbationEvolver(). */
  bool SupportsExplicitPerturbationEvolver() const override {
    return true;
  }

  /** The PPF transition scale c_Gamma = c_gamma_over_c (Fang, Hu & Lewis 0808.3125). */
  static constexpr double kDefaultCGammaOverC = 0.4;

  SignSwitchingLambdaSpecies(const background& pba,
                             double omega0_lambda,
                             double z_switch,
                             double eta,
                             double c_gamma_over_c);

  // ── Perturbations: the PPF closure's Gamma ───────────────────────────────────
  struct PerturbLayout : BaseSpecies::PerturbLayout {
    int idx_Gamma = -1;
  };
  std::unique_ptr<BaseSpecies::PerturbLayout> CreatePerturbLayout() const override {
    return std::make_unique<PerturbLayout>();
  }
  void RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                   perturb_vector* pv,
                                   const precision* ppr,
                                   int& index_pt,
                                   const perturb_workspace* ppw,
                                   possible_gauges gauge) override;
  void PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                     double tau,
                     const double* y,
                     double* dy,
                     const perturb_parameters_and_workspace& ppaw) const override;
  void CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                     const BaseSpecies::PerturbLayout& new_base,
                                     const double* old_y,
                                     double* new_y,
                                     const PerturbSwitchContext& ctx) const override;
  void AddPerturbationOutput(OutputTable& row,
                             const BaseSpecies::PerturbLayout& base,
                             double tau,
                             const double* y,
                             const PerturbationsModule& mod,
                             const perturb_workspace* ppw) const override;
  void ComputePpf(double k,
                  double a,
                  double a_prime_over_a,
                  const precision* ppr,
                  const double* y,
                  perturb_workspace* ppw) const override;

  double BackgroundDensityOverH0Sq(double a, double H0) const override;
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

  /** Every 1/eta from 6/eta before the switch, where the pressure's spike is 2e-5 of its height, to
   *  6/eta after it. Wider pieces leave P(k) 0.02% (every 2/eta) to 0.5% (one piece of 6/eta) off. */
  std::vector<double> PerturbationBreaks() const override;

 private:
  double z_switch_;
  double eta_;
  double c_gamma_over_c_;
  double ln_a_switch_;
  double S_today_;
  const BackgroundModule* bgm_ = nullptr;
  int index_bg_p_lambda_       = -1;
};
