#pragma once
#include <string>
#include <string_view>

#include "../species/base_species.h"
#include "background.h"
#include "perturbations.h"
#include "scalar_field_potential.h"
#include "species_build_context.h"

class BackgroundModule;

/**
 * Scalar field: phi and phi' integrated via ODE.
 * The potential is injectable via the ScalarFieldPotential bundle; the default
 * is V(phi) = exp(-lambda*phi) * ((phi-B)^alpha + A). Composites and callers
 * may supply their own potential at construction time.
 */
class ScalarFieldSpecies : public BaseSpecies {
 public:
  static constexpr std::string_view kTypeName = "scalar_field";

  ScalarFieldSpecies(const background& pba,
                     double omega0_scf,
                     std::vector<double> scf_parameters,
                     int scf_tuning_index,
                     bool attractor_ic_scf,
                     double phi_ini_scf,
                     double phi_prime_ini_scf,
                     ScalarFieldPotential potential = DefaultScalarFieldPotential(),
                     double beta                    = 0.,
                     std::string instance_name      = {});

  /** The input keys one field is configured by: the legacy *_scf spelling, or the
   *  "<N>.<field>" spelling of a dot-syntax instance N. */
  struct InputKeys {
    std::string instance_name;  // empty for the legacy field
    std::string Omega;
    std::string potential;
    std::string parameters;
    std::string tuning_index;
    std::string shooting_parameter;
    std::string attractor_ic;
    std::string m_axion;
    std::string f_axion;
    std::string n_axion;
    std::string Theta_initial;
    // The axion field by its peak (AxiCLASS, the H0 World Cup): the largest
    // rho/rho_crit and where it sits. The shoot writes its unknowns, ln m, ln f and
    // the density today, to keys of their own, so the user's keys read the same in
    // every build.
    std::string f_peak;
    std::string z_peak;
    std::string log10_z_peak;
    std::string shooting_ln_m;
    std::string shooting_ln_f;
    std::string shooting_Omega;

    static InputKeys Legacy();
    static InputKeys Instance(const std::string& name);
  };

  double GetOmega0() const override {
    return Omega0_scf_;
  }

  const std::vector<double>& scf_parameters() const {
    return scf_parameters_;
  }
  int scf_tuning_index() const {
    return scf_tuning_index_;
  }
  bool attractor_ic_scf() const {
    return attractor_ic_scf_;
  }
  double phi_ini_scf() const {
    return phi_ini_scf_;
  }
  double phi_prime_ini_scf() const {
    return phi_prime_ini_scf_;
  }
  double beta() const {
    return beta_;
  }

  // ── Background ──────────────────────────────────────────────────────────
  void SetBackgroundModule(const BackgroundModule* bgm) override {
    bgm_ = bgm;
  }
  void RegisterBackgroundIndices(int& index_bg) override {
    index_bg_phi_scf_       = index_bg++;
    index_bg_phi_prime_scf_ = index_bg++;
    index_bg_V_scf_         = index_bg++;
    index_bg_dV_scf_        = index_bg++;
    index_bg_ddV_scf_       = index_bg++;
    index_bg_rho_           = index_bg++;
    index_bg_p_             = index_bg++;
    index_bg_p_prime_scf_   = index_bg++;
  }

  void RegisterIntegrationIndices(int& index_bi) override {
    index_bi_phi_scf_       = index_bi++;
    index_bi_phi_prime_scf_ = index_bi++;
  }

  void SetBackgroundInitialConditions(const BackgroundICContext& ctx) override;

  void ComputeBackground(double a, const double* pvecback_B, double* pvecback) override;

  void BackgroundDerivs(double tau, const double* y, double* dy, const double* pvecback) override;

  double P(const double* pvecback) const override {
    return pvecback[index_bg_p_];
  }

  /** Twenty samples of the sources, and twenty rows of the background table, per period of a field
   *  that oscillates (the axion). */
  double SourceSamplingRate(const double* pvecback) const override;
  double BackgroundTableStep(const double* pvecback) const override;
  void ProcessBackgroundTable(const double* background_table,
                              int n_rows,
                              int row_stride,
                              const double* z_table) override;
  /** The centre of the band in which the oscillating field's perturbation grows, 0 without one. */
  double ResonantWavenumber() const override {
    return k_resonance_;
  }

  void AddBackgroundOutput(OutputTable& row, const double* pvecback) const override;
  void PrintBackgroundDetails(const double* pvecback_today, double rho_crit_today) const override;

  // ── Perturbations ────────────────────────────────────────────────────────
  struct PerturbLayout : BaseSpecies::PerturbLayout {
    int idx_phi = -1;  // delta_phi
    // Synchronous: delta_phi'. Newtonian: q = delta_phi' - phi'_bg (psi + 3 phi).
    int idx_phi_prime = -1;
    // The velocity of the dark matter the field exchanges momentum with (beta != 0), set by the
    // composite that couples them.
    int idx_theta_coupled = -1;
  };

  std::unique_ptr<BaseSpecies::PerturbLayout> CreatePerturbLayout() const override {
    return std::make_unique<PerturbLayout>();
  }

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

  void FillSources(const BaseSpecies::PerturbLayout& base,
                   const double* y,
                   const double* dy,
                   PerturbSourceContext& ctx) const override;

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

  static std::vector<Named> CreateAll(const SpeciesBuildContext& ctx);

  // Axion factory branch: scf_potential = axion. params = [m, f, n, Theta_ini],
  // frozen ICs (phi = Theta*f, phi' = 0), always shoots m (tuning index 0)
  // against Omega_scf / the closure value; m_axion is an optional Newton seed.
  static std::vector<Named> CreateAxion(const SpeciesBuildContext& ctx,
                                        const InputKeys& keys,
                                        double omega0_scf);

  // The axion field by its peak: f_peak and z_peak (or log10_z_peak) in place of
  // Omega and f. Shoots ln m, ln f and the field's density today, so that its peak
  // sits where asked and the budget closes. Design:
  // docs/superpowers/specs/2026-12-04-axion-field-peak-shooting-design.md
  static std::vector<Named> CreateAxionFromPeak(const SpeciesBuildContext& ctx,
                                                const InputKeys& keys);

  // Shared build body for both the standalone factory (beta = 0) and the Type3
  // composite (beta = scf_veta). Constructs the configured ScalarFieldSpecies with
  // its shooting state set; CreateAll wraps it with the scf_veta suppression guard.
  static std::vector<Named> CreateAllForComposite(const SpeciesBuildContext& ctx, double beta);

  // ── Shooting hooks ───────────────────────────────────────────────────────
  std::vector<ShootingTarget> GetShootingTargets() const override;
  void ComputeShootingGuess(const SpeciesBuildContext& ctx,
                            std::vector<double>& guess,
                            std::vector<double>& dxdy) const override;
  double ComputeShootingResidual(const ShootingResidualContext& ctx,
                                 const ShootingTarget& target) const override;

  /** delta_phi' - phi'_bg psi, the perturbation of the field's derivative along proper time, in
   *  either gauge. In the Newtonian gauge the state is q = delta_phi' - phi'_bg (psi + 3 phi), so
   *  this is q + 3 phi'_bg phi: psi, and with it the total shear, drops out of the stress-energy.
   *  The scalar field can then be summed in any order, also as the child of a composite. See
   *  docs/superpowers/specs/2026-12-26-newtonian-gauge-remaining-species-design.md */
  double DeltaPhiDot(const PerturbLayout& layout,
                     const perturb_vector* pv,
                     const double* y,
                     const double* pvecback,
                     const perturb_workspace* ppw) const;
  StressEnergyContribution StressEnergy(const BaseSpecies::PerturbLayout& base,
                                        const perturb_vector* pv,
                                        const double* y,
                                        const double* pvecback,
                                        const perturb_workspace* ppw) const override;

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

  double PPrime(double a,
                double H,
                const double* pvecback_B,
                const double* pvecback) const override;
  void FinalizeBackground(double a, double H, const double* pvecback_B, double* pvecback) override;

  int bi_phi_index() const {
    return index_bi_phi_scf_;
  }
  int bi_phi_prime_index() const {
    return index_bi_phi_prime_scf_;
  }

  // Background pvecback slot accessors (used by the Type3 composite to replicate
  // the scalar-field AddPerturbationOutput / coupling against its own nested layout).
  int index_bg_phi_prime_scf() const {
    return index_bg_phi_prime_scf_;
  }
  int index_bg_dV_scf() const {
    return index_bg_dV_scf_;
  }

  // Suffix of this field's output columns: "scf" for the legacy field (so
  // "phi_scf", "d_scf" are unchanged), the instance name N otherwise ("phi_N").
  const std::string& column_tag() const {
    return column_tag_;
  }

 private:
  // One field from its keys, Omega already resolved: the body CreateAll runs for
  // the legacy field and for each dot-syntax instance.
  static std::vector<Named> CreateConfigured(const SpeciesBuildContext& ctx,
                                             const InputKeys& keys,
                                             double omega0_scf);

  /** omega/H of the oscillating field, 0 for a potential in which it does not oscillate. */
  double OscillationsOverH(double a, double H, double phi, double phi_prime) const;
  double OscillationsOverH(const double* pvecback) const;
  /** Refuses the point once the oscillating field's parametric resonance has grown its perturbation
   *  beyond linear theory. */
  void RefuseResonance(const PerturbLayout& layout,
                       const double* y,
                       const perturb_workspace* ppw) const;

  double V_scf(double phi) const;
  double dV_scf(double phi) const;
  double ddV_scf(double phi) const;

  ScalarFieldPotential potential_;

  std::vector<ShootingTarget> shooting_targets_;
  bool needs_shooting_ = false;  // true iff the direct unknowns were absent (we guessed)
  // The peak shoot: its unknowns' keys (which route a target to its residual, in every
  // build), and its seeds and inverse slopes, in the units of the unknowns.
  std::string peak_ln_m_key_;
  std::string peak_ln_f_key_;
  std::string peak_Omega_key_;
  std::vector<double> peak_guess_;
  std::vector<double> peak_dxdF_;

  const background& pba_;
  const BackgroundModule* bgm_ = nullptr;
  int index_tp_delta_          = -1;  // #309 transfer-source slot
  int index_tp_theta_          = -1;

  int index_bg_phi_scf_       = -1;
  int index_bg_phi_prime_scf_ = -1;
  int index_bg_V_scf_         = -1;
  int index_bg_dV_scf_        = -1;
  int index_bg_ddV_scf_       = -1;
  int index_bg_p_prime_scf_   = -1;
  int index_bi_phi_scf_       = -1;
  int index_bi_phi_prime_scf_ = -1;
  double Omega0_scf_          = 0.;
  std::vector<double> scf_parameters_;
  int scf_tuning_index_     = 0;
  bool attractor_ic_scf_    = true;
  double phi_ini_scf_       = 1.;
  double phi_prime_ini_scf_ = 1.;
  double beta_              = 0.;
  double k_resonance_       = 0.;  ///< centre of the resonance's band, 1/Mpc; 0 without one
  std::string column_tag_;
};
