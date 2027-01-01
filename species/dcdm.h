#pragma once
#include <memory>
#include <string>

#include "background.h"
#include "delta_theta_species.h"

class BackgroundModule;

/**
 * Decaying Cold Dark Matter (DCDM).
 * Background density stored in the ODE integration vector.
 */
class DCDMSpecies : public DeltaThetaSpecies {
 public:
  /** The label names the output columns: delta_dcdm, d_dcdm and so on with the default one. */
  DCDMSpecies(const background& pba,
              double omega0_dcdmdr,
              double Gamma_dcdm,
              double Omega_ini_dcdm,
              std::string label = "dcdm");

  /** The budget of DCDM and its daughter radiation; DCDM's own density today is known only
   *  once the background is integrated. */
  double GetOmega0() const override {
    return Omega0_dcdmdr_;
  }

  double Gamma_dcdm() const {
    return Gamma_dcdm_;
  }
  double Omega_ini_dcdm() const {
    return Omega_ini_dcdm_;
  }

  // ── Background ─────────────────────────────────────────────────────────────
  void SetBackgroundModule(const BackgroundModule* bgm) override {
    bgm_ = bgm;
  }
  void RegisterBackgroundIndices(int& index_bg) override;
  void RegisterIntegrationIndices(int& index_bi) override;
  void SetBackgroundInitialConditions(const BackgroundICContext& ctx) override;
  void ComputeBackground(double a, const double* pvecback_B, double* pvecback) override;

  int bi_rho_index() const {
    return index_bi_rho_dcdm_;
  }
  void BackgroundDerivs(const double* y, double* dy, const double* pvecback) override;
  double P(const double* pvecback) const override;
  double RhoPrimeOverRho(const double* pvecback, double a_prime_over_a) const override;

  // ── Perturbations ──────────────────────────────────────────────────────────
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

 private:
  const background& pba_;
  const BackgroundModule* bgm_ = nullptr;
  double Omega0_dcdmdr_;
  double Gamma_dcdm_     = 0.;
  double Omega_ini_dcdm_ = 0.;

  // Integration indices
  int index_bi_rho_dcdm_ = -1;
};
