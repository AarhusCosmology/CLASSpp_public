#pragma once
#include <memory>
#include <string_view>
#include <vector>

#include "dark_radiation_species.h"
#include "dcdm_wdm_species.h"

/**
 * DCDM_WDM_DR_Species: cold dark matter decaying into one massive particle, which
 * behaves as warm dark matter, and one massless particle, dark radiation
 * (Blackadder and Koushiappas, arXiv:1410.0683; Abellán, Murgia, Poulin and
 * Lavalle, arXiv:2008.09615; the H0 Olympics' model 2.5.5, arXiv:2107.10291).
 *
 * epsilon = (1 - m_wdm^2/m_dcdm^2)/2 in [0, 1/2] is the share of the parent's
 * rest energy that the DR carries: epsilon -> 0 is cold dark matter, epsilon = 1/2
 * a decay to radiation only. The input takes epsilon in [1e-8, 1/2] (below that,
 * use cold dark matter). Both products leave with momentum epsilon*m_dcdm, so
 * the WDM receives 1 - epsilon of the decay energy at v = epsilon/(1 - epsilon).
 * This is NOT dcdm_wdm (arXiv:2606.14849: two identical massive daughters, no DR,
 * epsilon their mass retention, epsilon -> 1 cold), whose daughter and closure it
 * reuses as a subclass: the WDM is that daughter with this model's kinematics, and
 * the DR is the DarkRadiationSpecies of dcdm_dr with epsilon of dcdm_dr's source.
 * Design and validation: docs/superpowers/specs/2026-12-03-dcdm-wdm-dr-design.md.
 *
 * Children: DCDM parent (kDcdm), WDM daughter (kWdm), DR (kDr). The sector's
 * density today, which `Omega_dcdmwdm` names and the shooting closes, includes
 * the DR. Synchronous gauge and adiabatic initial conditions only.
 */
class DCDM_WDM_DR_Species : public DCDM_WDM_Species {
 public:
  static constexpr std::string_view kTypeName = "dcdm_wdm_dr";

  enum ChildIndexDr { kDr = 2 };
  static const DarkRadiationSpecies::PerturbLayout& dr_layout(
      const BaseSpecies::PerturbLayout& my) {
    return static_cast<const DarkRadiationSpecies::PerturbLayout&>(
        *static_cast<const CompositeSpecies::PerturbLayout&>(my).child_layouts[kDr]);
  }

  /** The DR's share of the decay energy is what the daughter does not receive. */
  DCDM_WDM_DR_Species(std::unique_ptr<WdmDecayProductSpecies> wdm,
                      const background* pba,
                      const BackgroundModule* bgm,
                      double omega0_combined,
                      double Omega_ini_dcdm);

  static std::vector<Named> CreateAll(const SpeciesBuildContext& ctx);

  bool SupportsNewtonianGauge() const override {
    return false;
  }
  bool SupportsIsocurvatureInitialConditions() const override {
    return false;
  }

  void SetBackgroundInitialConditions(const BackgroundICContext& ctx) override;
  void BackgroundDerivs(double tau, const double* y, double* dy, const double* pvecback) override;
  void AddBackgroundOutput(OutputTable& row, const double* pvecback) const override;

  double dr_share() const {
    return dr_share_;
  }
  DarkRadiationSpecies& dr() {
    return *dr_;
  }
  const DarkRadiationSpecies& dr() const {
    return *dr_;
  }

 protected:
  void AddCouplingDerivs(double tau,
                         const double* y,
                         double* dy,
                         const perturb_parameters_and_workspace& ppaw) const override;

 private:
  DarkRadiationSpecies* dr_ = nullptr;  // non-owning pointer into children_
  double dr_share_          = 0.;       // epsilon: the DR's share of a*Gamma*rho_dcdm
};
