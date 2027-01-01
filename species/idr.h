#pragma once
#include <cmath>
#include <cstdio>
#include <vector>

#include "background.h"
#include "base_species.h"
#include "perturbations.h"

class ThermodynamicsModule;  // forward declaration

/**
 * IDR: Interacting Dark Radiation.
 * Coupled to IDM_DR.
 */
class IDRSpecies : public BaseSpecies {
 public:
  IDRSpecies(const background& pba,
             double omega0_idr,
             bool has_sibling_idm_dr          = false,
             double T_idr                     = 0.,
             int l_max_idr                    = 0,
             double b_idr                     = 0.,
             int idr_nature                   = 0,
             std::vector<double> alpha_idm_dr = {},
             std::vector<double> beta_idr     = {})
      : BaseSpecies("IDR", EnergyType::Radiation), pba_(pba), Omega0_idr_(omega0_idr),
        has_sibling_idm_dr_(has_sibling_idm_dr), T_idr_(T_idr), l_max_idr_(l_max_idr),
        b_idr_(b_idr), idr_nature_(idr_nature), alpha_idm_dr_(std::move(alpha_idm_dr)),
        beta_idr_(std::move(beta_idr)) {}

  double T_idr() const {
    return T_idr_;
  }

  /** Derived parameters (Cosmology::GetDerivedParameter): N_dg, the effective number of
   *  dark-radiation species, and xi_idr = T_idr/T_cmb. */
  std::optional<double> GetParam(const std::string& name) const override {
    if (name == "N_dg") {
      return GetOmega0() / pba_.Omega0_g * 8. / 7. * std::pow(11. / 4., 4. / 3.);
    }
    if (name == "xi_idr") {
      return T_idr_ / pba_.T_cmb;
    }
    return std::nullopt;
  }
  int l_max_idr() const {
    return l_max_idr_;
  }

  double b_idr() const {
    return b_idr_;
  }
  /** Only a free-streaming IDR carries a hierarchy; a fluid IDR does not. */
  int MaxMultipole(const precision* ppr, PerturbMode mode) const override {
    return (mode == PerturbMode::scalar && idr_nature_ == idr_free_streaming) ? ppr->l_max_idr : 0;
  }

  int idr_nature() const {
    return idr_nature_;
  }
  const std::vector<double>& alpha_idm_dr() const {
    return alpha_idm_dr_;
  }
  const std::vector<double>& beta_idr() const {
    return beta_idr_;
  }

  void SetThermodynamicsModule(const ThermodynamicsModule* thm) override {
    thm_ = thm;
  }
  void SetPerturbs(const perturbs* ppt) override {
    ppt_ = ppt;
  }

  double GetOmega0() const override {
    return Omega0_idr_;
  }

  /** IDR is dark radiation: contributes its Omega0 to the early-time radiation density. */
  double GetRadiationOmega0() const override {
    return Omega0_idr_;
  }

  /** The number of decoupled neutrinos with the same density. */
  double NeffContribution(double /*z*/) const override {
    return Omega0_idr_ / 7. * 8. / pow(4. / 11., 4. / 3.) / pba_.Omega0_g;
  }
  void PrintNeffInfo() const override {
    if (Omega0_idr_ != 0.) {
      printf(" -> dark radiation Delta Neff %e\n", NeffContribution(0.));
    }
  }

  bool IsFreestreaming() const override {
    return true;
  }

  void RegisterBackgroundIndices(int& index_bg) override {
    index_bg_rho_ = index_bg++;
  }

  void ComputeBackground(double a, const double* /*pvecback_B*/, double* pvecback) override {
    pvecback[index_bg_rho_] = Omega0_idr_ * pba_.H0 * pba_.H0 / (a * a * a * a);
  }

  double P(const double* pvecback) const override {
    return pvecback[index_bg_rho_] / 3.;
  }
  double PPrime(double a,
                double H,
                const double* /*pvecback_B*/,
                const double* pvecback) const override {
    return a * H * (-4. / 3. * pvecback[index_bg_rho_]);
  }

  // ── PerturbLayout ──────────────────────────────────────────────────────────

  /**
   * Per-species perturbation slot layout for IDR.
   *
   * When idr_nature == idr_free_streaming AND TCA is off:
   *   idx_delta, idx_theta, idx_shear, idx_l3 are set; l_max == IDRSpecies::l_max_idr().
   * When idr_nature == idr_fluid OR TCA is on (shear not registered):
   *   idx_delta, idx_theta set; idx_shear == idx_l3 == -1; l_max == -1.
   * When RSA is on (nothing registered):
   *   all fields are -1.
   */
  struct PerturbLayout : BaseSpecies::PerturbLayout {
    int idx_delta = -1;  ///< index_pt_delta_idr
    int idx_theta = -1;  ///< index_pt_theta_idr
    int idx_shear = -1;  ///< index_pt_shear_idr (free-streaming + tca_off only)
    int idx_l3    = -1;  ///< index_pt_l3_idr    (free-streaming + tca_off + l_max>=3)
    int l_max     = -1;  ///< IDRSpecies::l_max_idr() when full hierarchy, else -1
  };

  std::unique_ptr<BaseSpecies::PerturbLayout> CreatePerturbLayout() const override {
    return std::make_unique<PerturbLayout>();
  }

  /**
   * IDR shear under TCA with IDM_DR. Returns the TCA shear prediction if all
   * TCA guards are satisfied; otherwise returns 0. For where shear_idr is not in the
   * y-vector: StressEnergy or, in synchronous gauge, perturb_einstein once alpha is known;
   * AddPerturbationOutput; and perturb_vector_init, which seeds it.
   *
   * `layout` must be the IDR child's PerturbLayout (nested inside the
   * IDM_DR_IDR composite layout). We read layout.idx_shear / layout.idx_theta
   * to drive the "shear not in y" detection and the theta_idr value.
   */
  double TcaShearIdr(const PerturbLayout& layout,
                     const double* y,
                     const perturb_workspace* ppw) const;

  // ── Perturbation index registration ────────────────────────────────────────

  void RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                   perturb_vector* pv,
                                   const precision* ppr,
                                   int& index_pt,
                                   const perturb_workspace* ppw,
                                   possible_gauges gauge) override;

  // ── PerturbDerivs ──────────────────────────────────────────────────────────

  void PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                     double tau,
                     const double* y,
                     double* dy,
                     const perturb_parameters_and_workspace& ppaw) const override;

  // ── Stress-energy observables ───────────────────────────────────────────────

  StressEnergyContribution StressEnergy(const BaseSpecies::PerturbLayout& base,
                                        const perturb_vector* pv,
                                        const double* y,
                                        const double* pvecback,
                                        const perturb_workspace* ppw) const override;

  void PerturbSynchronousToNewtonian(const BaseSpecies::PerturbLayout& base,
                                     double* y,
                                     const PerturbIcContext& ctx) override;

  /** The slots present on both sides of the switch. Where the dark tight coupling ends, the module
   *  seeds shear_idr from TcaShearIdr. */
  void CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                     const BaseSpecies::PerturbLayout& new_base,
                                     const double* old_y,
                                     double* new_y,
                                     const PerturbSwitchContext& ctx) const override;

  void RegisterTransferSourceIndices(int& index_tp, const SourceRequestContext& ctx) override;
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

 private:
  const background& pba_;
  double Omega0_idr_;
  bool has_sibling_idm_dr_;
  double T_idr_                    = 0.;
  int l_max_idr_                   = 0;
  const ThermodynamicsModule* thm_ = nullptr;
  const perturbs* ppt_             = nullptr;
  double b_idr_                    = 0.;
  int idr_nature_                  = 0;
  std::vector<double> alpha_idm_dr_;
  std::vector<double> beta_idr_;
  int index_tp_delta_ = -1;  // transfer-source slots
  int index_tp_theta_ = -1;
};
