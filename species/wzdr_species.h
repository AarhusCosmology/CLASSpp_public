#pragma once

#include <string_view>
#include <vector>

#include "background.h"
#include "base_species.h"
#include "species_build_context.h"

class BackgroundModule;

/**
 * Wess-Zumino dark radiation (WZDR; Aloni, Berlin, Joseph, Schmaltz and Weiner, arXiv:2111.00014,
 * app. A; Schöneberg and Franco Abellán, 2206.11276, sec. 2; the H0 World Cup, 2607.13283): a dark
 * sector of massless particles and one massive species of mass m, in kinetic and chemical
 * equilibrium at one temperature T_d with zero chemical potentials, coupled to the rest only through
 * gravity. As T_d drops below m the massive particles annihilate into the massless ones, whose
 * temperature rises, so that the sector's N_eff steps from N_IR (1 + r_g)^(-1/3) up to N_IR around
 * z_t. The sector is a perfect fluid throughout.
 *
 * With x = m/T_d, the massive species' density and pressure per relativistic boson degree of
 * freedom rho_hat(x), p_hat(x) (both 1 at x = 0), s_hat = (3 rho_hat + p_hat)/4 and
 * a_t = 1/(1 + z_t), entropy conservation fixes x(a) algebraically,
 *
 *   (x a_t / a)^3 = 1 + r_g s_hat(x),
 *
 * and then
 *
 *   rho = rho_IR(a) (1 + r_g rho_hat) / (1 + r_g s_hat)^(4/3),    rho_IR(a) = Omega_IR rho_crit a^-4,
 *   p   = rho_IR(a) (1 + r_g p_hat) / [3 (1 + r_g s_hat)^(4/3)],
 *   c_s^2 = dp/drho = (4/3)(1 + r_g s_hat) / (4 + r_g c_hat),
 *
 * with c_hat the massive species' T d rho/dT in the same units. Continuity holds identically. The
 * perturbations are those of a perfect fluid with these w and c_s^2, and delta p = c_s^2 delta rho
 * exactly, since p depends on T_d alone. There is no streaming approximation: the fluid evolves to
 * today, as in the reference code and as the SIDR fluid does by default.
 *
 * The integrals over the massive species' phase space are exact for Bose-Einstein, Fermi-Dirac or
 * Maxwell-Boltzmann statistics (spinstat_wzdr = -1, +1, 0; the WZ model's massive particle is a
 * scalar, -1). They are tabulated once per statistics and process (WzdrThermoTable).
 *
 * Input: N_wzdr (N_IR), zt_wzdr or log10_zt_wzdr, rg_wzdr (default 8/7, the WZ model's
 * massive complex scalar over its massless Weyl fermion), spinstat_wzdr (default -1).
 * See docs/superpowers/specs/2026-11-29-wess-zumino-dark-radiation-design.md.
 */
class WZDRSpecies : public BaseSpecies {
 public:
  static constexpr std::string_view kTypeName = "wzdr";
  /** The Wess-Zumino model's step: a massive complex scalar (g = 2) over a massless Weyl fermion
   *  (g_* = 2 x 7/8). */
  static constexpr double kDefaultRg = 8. / 7.;

  struct PerturbLayout : BaseSpecies::PerturbLayout {
    int idx_delta = -1;
    int idx_theta = -1;
  };

  std::unique_ptr<BaseSpecies::PerturbLayout> CreatePerturbLayout() const override {
    return std::make_unique<PerturbLayout>();
  }

  WZDRSpecies(const background& pba, double N_IR, double z_t, double r_g, int spinstat);

  static std::vector<Named> CreateAll(const SpeciesBuildContext& ctx);

  /** A perfect fluid with c_s^2 <= 1/3 and no collision rate: it oscillates at k c_s, but has
   *  nothing stiff. */
  bool SupportsExplicitPerturbationEvolver() const override {
    return true;
  }
  /** The neutrino isocurvature modes are defined by a free-streaming hierarchy, which a perfect
   *  fluid does not have. */
  bool SupportsIsocurvatureInitialConditions() const override {
    return false;
  }

  void SetBackgroundModule(const BackgroundModule* bgm) override {
    bgm_ = bgm;
  }

  /** Today's density, Omega_IR to e^-(1 + z_t). */
  double GetOmega0() const override;
  /** The early-time a^4 rho / rho_crit,0 = Omega_IR (1 + r_g)^(-1/3). */
  double GetRadiationOmega0() const override;
  double BackgroundDensityOverH0Sq(double a, double H0) const override;
  /** N(z), from N_UV at early times to N_IR today. */
  double NeffContribution(double z) const override;
  void PrintNeffInfo() const override;
  /** |w - 1/3|: the perturbations must start before the step. */
  double DeviationFromRadiation(const double* pvecback) const override;
  /** None: today the sector is radiation, which HMcode 2020's cosmology without radiation drops
   *  as it drops the photons and ur, not a field like quintessence that it must refuse. */
  double NonClusteringOmega0() const override {
    return 0.;
  }

  void RegisterBackgroundIndices(int& index_bg) override;
  void ComputeBackground(double a, const double* pvecback_B, double* pvecback) override;
  double Rho(const double* pvecback) const override {
    return pvecback[index_bg_rho_];
  }
  double P(const double* pvecback) const override {
    return pvecback[index_bg_p_];
  }
  /** p' = c_s^2 rho' = -3 aH (rho + p) c_s^2. */
  double PPrime(double a,
                double H,
                const double* pvecback_B,
                const double* pvecback) const override;
  void AddBackgroundOutput(OutputTable& row, const double* pvecback) const override;

  void RegisterTransferSourceIndices(int& index_tp, const SourceRequestContext& ctx) override;
  void RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                   perturb_vector* pv,
                                   const precision* ppr,
                                   int& index_pt,
                                   const perturb_workspace* ppw,
                                   int gauge) override;
  void PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                     double tau,
                     const double* y,
                     double* dy,
                     const perturb_parameters_and_workspace& ppaw) const override;
  StressEnergyContribution StressEnergy(const BaseSpecies::PerturbLayout& base,
                                        const perturb_vector* pv,
                                        const double* y,
                                        const double* pvecback,
                                        const perturb_workspace* ppw) const override;
  void ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                              double* y,
                              const PerturbIcContext& ctx) override;
  void PerturbSynchronousToNewtonian(const BaseSpecies::PerturbLayout& base,
                                     double* y,
                                     const PerturbIcContext& ctx) override;
  void CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                     const BaseSpecies::PerturbLayout& new_base,
                                     const double* old_y,
                                     double* new_y,
                                     const PerturbSwitchContext& ctx) const override;
  void FillSources(const BaseSpecies::PerturbLayout& base,
                   const double* y,
                   const double* dy,
                   PerturbSourceContext& ctx) const override;
  void AddTransferOutput(OutputTable& row,
                         const double* tk,
                         const PerturbationsModule& mod,
                         file_format fmt,
                         TransferColumnSection section = TransferColumnSection::all) const override;
  void AddPerturbationOutput(OutputTable& row,
                             const BaseSpecies::PerturbLayout& base,
                             double tau,
                             const double* y,
                             const PerturbationsModule& mod,
                             const perturb_workspace* ppw) const override;

  /** The sector's state at scale factor a. Public for the unit test. */
  struct State {
    double x;      ///< m/T_d
    double F_rho;  ///< rho a^4 / (Omega_IR rho_crit,0) = (1 + r_g rho_hat)/(1 + r_g s_hat)^(4/3)
    double F_p;    ///< p a^4 / (Omega_IR rho_crit,0)
    double cs2;    ///< dp/drho along the adiabat
  };
  State StateAt(double a) const;

 private:
  const background& pba_;
  double N_IR_;
  double z_t_;
  double r_g_;
  int spinstat_;
  double Omega_IR_;
  const BackgroundModule* bgm_ = nullptr;
  int index_bg_p_              = -1;
  int index_bg_cs2_            = -1;
  int index_tp_delta_          = -1;
  int index_tp_theta_          = -1;
};

/**
 * The massive species' thermodynamic integrals for one statistics sigma (f = 1/(e^eps + sigma),
 * eps = sqrt(q^2 + x^2)), normalised by N_sigma = int q^3 f(q) dq:
 *
 *   rho_hat = int q^2 eps f dq / N_sigma,   p_hat = int q^4/eps f dq / N_sigma,
 *   c_hat   = int q^2 eps^2 (-df/deps) dq / N_sigma   (T d rho/dT; c_hat(0) = 4),
 *
 * with rho_hat(0) = p_hat(0) = 1. Tabulated with their x-derivatives on a grid geometric in x
 * (coarse below x = 0.1, fine above), and interpolated by cubic Hermite polynomials. rho_hat' and p_hat'
 * follow from the integrals themselves (x rho_hat' = 4 rho_hat - c_hat, x p_hat' = -3 (rho_hat -
 * p_hat)); c_hat' has its own integral. Below x = 1e-6 the values are their x = 0 limits (off by
 * < 1e-12), above x = 45 the massive species is gone (r_g rho_hat < 1e-15).
 */
class WzdrThermoTable {
 public:
  struct Values {
    double rho, p, c;     ///< rho_hat, p_hat, c_hat
    double drho, dp, dc;  ///< their derivatives in x
  };

  /** The table for spinstat sigma in {-1, 0, +1}, built on first use (thread-safe). */
  static const WzdrThermoTable& For(int sigma);

  Values At(double x) const;

  /** The integrals at x by quadrature, without the table (for the unit test). */
  static Values Integrate(int sigma, double x);

  static constexpr double kXMin = 1e-6;
  static constexpr double kXMax = 45.;

 private:
  explicit WzdrThermoTable(int sigma);
  std::vector<double> x_;
  std::vector<Values> v_;
  int n_low_;             ///< nodes below x = 0.1
  double ln_ratio_low_;   ///< ln of the node ratio below x = 0.1
  double ln_ratio_high_;  ///< and above
};
