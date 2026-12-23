#pragma once
#include "background.h"
#include "delta_theta_species.h"
#include "perturbations.h"

/**
 * IDM_DRMD: Interacting Dark Matter in the DRMD model.
 */
class IDM_DRMDSpecies : public DeltaThetaSpecies {
 public:
  IDM_DRMDSpecies(const background& pba, double omega0_idm_drmd)
      : DeltaThetaSpecies("IDM_DRMD", EnergyType::Matter, "idm_drmd"), pba_(pba),
        Omega0_idm_drmd_(omega0_idm_drmd) {}

  double GetOmega0() const override {
    return Omega0_idm_drmd_;
  }

  void RegisterBackgroundIndices(int& index_bg) override {
    index_bg_rho_ = index_bg++;
  }

  void ComputeBackground(double a, const double* /*pvecback_B*/, double* pvecback) override {
    pvecback[index_bg_rho_] = Omega0_idm_drmd_ * pba_.H0 * pba_.H0 / (a * a * a);
  }

  double P(const double* /*pvecback*/) const override {
    return 0.;
  }
  /** Pressureless. The base formula divides by Rho, which is zero for dark radiation alone. */
  double RhoPrimeOverRho(const double* /*pvecback*/, double a_prime_over_a) const override {
    return -3. * a_prime_over_a;
  }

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

 private:
  const background& pba_;
  double Omega0_idm_drmd_;
};
