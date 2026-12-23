#pragma once
#include "background.h"
#include "delta_theta_species.h"
#include "perturbations.h"

/**
 * IDM_DR: Dark matter interacting with dark radiation.
 * Similar to CDM but with interaction terms in perturbations.
 */
class IDM_DRSpecies : public DeltaThetaSpecies {
 public:
  IDM_DRSpecies(const background& pba,
                double omega0_idm_dr,
                double a_idm_dr      = 0.,
                double nindex_idm_dr = 4.,
                double m_idm         = 1.e11)
      : DeltaThetaSpecies("IDM_DR", EnergyType::Matter, "idm_dr"), pba_(pba),
        Omega0_idm_dr_(omega0_idm_dr), a_idm_dr_(a_idm_dr), nindex_idm_dr_(nindex_idm_dr),
        m_idm_(m_idm) {}

  double a_idm_dr() const {
    return a_idm_dr_;
  }
  double nindex_idm_dr() const {
    return nindex_idm_dr_;
  }
  double m_idm() const {
    return m_idm_;
  }

  double GetOmega0() const override {
    return Omega0_idm_dr_;
  }

  void RegisterBackgroundIndices(int& index_bg) override {
    index_bg_rho_ = index_bg++;
  }

  void ComputeBackground(double a, const double* /*pvecback_B*/, double* pvecback) override {
    pvecback[index_bg_rho_] = Omega0_idm_dr_ * pba_.H0 * pba_.H0 / (a * a * a);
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

  void AddTransferOutput(OutputTable& row,
                         const double* tk,
                         const PerturbationsModule& mod,
                         file_format fmt,
                         TransferColumnSection section = TransferColumnSection::all) const override;

 private:
  const background& pba_;
  double Omega0_idm_dr_;
  double a_idm_dr_      = 0.;
  double nindex_idm_dr_ = 4.;
  double m_idm_         = 1.e11;
};
