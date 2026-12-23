#pragma once
#include "background.h"
#include "delta_theta_species.h"
#include "perturbations.h"

/**
 * IDR_DRMD: Dark Radiation in the DRMD model.
 */
class IDR_DRMDSpecies : public DeltaThetaSpecies {
 public:
  IDR_DRMDSpecies(const background& pba, double omega0_idr_drmd)
      : DeltaThetaSpecies("IDR_DRMD", EnergyType::Radiation, "idr_drmd"), pba_(pba),
        Omega0_idr_drmd_(omega0_idr_drmd) {}

  double GetOmega0() const override {
    return Omega0_idr_drmd_;
  }

  /** IDR_DRMD is dark radiation: contributes its Omega0 to the early-time radiation density. */
  double GetRadiationOmega0() const override {
    return Omega0_idr_drmd_;
  }

  bool IsFreestreaming() const override {
    return true;
  }

  void RegisterBackgroundIndices(int& index_bg) override {
    index_bg_rho_ = index_bg++;
  }

  void ComputeBackground(double a, const double* /*pvecback_B*/, double* pvecback) override {
    pvecback[index_bg_rho_] = Omega0_idr_drmd_ * pba_.H0 * pba_.H0 / (a * a * a * a);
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
  double Omega0_idr_drmd_;
};
