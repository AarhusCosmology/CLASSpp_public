#pragma once

#include <cmath>
#include <memory>
#include <string_view>

#include "base_species.h"
#include "composite_species.h"
#include "species_build_context.h"
#include "ultralight_axion.h"

struct background;

/**
 * NEDE's vacuum energy and, after its transition, its fluid (a child of NEDESpecies):
 *
 *   a <  a_*:  rho = f_NEDE H_*^2,                            w = -1
 *   a >= a_*:  rho = f_NEDE H_*^2 (a_* / a)^{3(1+w_NEDE)},   w = c_s^2 = w_NEDE
 *
 * It has no perturbations before the transition and a fluid's delta and theta after it, which
 * the composite seeds from the trigger.
 */
class NEDEFluidSpecies : public BaseSpecies {
 public:
  enum Regime { kBeforeTransition = 0, kAfterTransition = 1 };

  NEDEFluidSpecies(
      const background& pba, double f_NEDE, double w_NEDE, double H_star, double a_star);

  double GetOmega0() const override;
  /** z_star, the transition redshift. */
  std::optional<double> GetParam(const std::string& name) const override;
  double RhoAt(double a) const {
    return (a < a_star_) ? rho_star_ : rho_star_ * std::pow(a_star_ / a, 3. * (1. + w_NEDE_));
  }
  double w_NEDE() const {
    return w_NEDE_;
  }

  // ── Background ─────────────────────────────────────────────────────────────
  void SetBackgroundModule(const BackgroundModule* bgm) override {
    bgm_ = bgm;
  }
  void RegisterBackgroundIndices(int& index_bg) override;
  void ComputeBackground(double a, const double* pvecback_B, double* pvecback) override;
  double Rho(const double* pvecback) const override {
    return pvecback[index_bg_rho_];
  }
  double P(const double* pvecback) const override;
  double PPrime(double a,
                double H,
                const double* pvecback_B,
                const double* pvecback) const override;
  void AddBackgroundOutput(OutputTable& row, const double* pvecback) const override;

  // ── Perturbations ──────────────────────────────────────────────────────────
  int ApproximationCount() const override {
    return 1;
  }
  int ApproximationRegimeAt(int which, double k, const double* pvecback) const override;
  bool SupportsNewtonianGauge() const override {
    return false;
  }

  struct PerturbLayout : BaseSpecies::PerturbLayout {
    int idx_delta = -1;  ///< after the transition
    int idx_theta = -1;
  };
  std::unique_ptr<BaseSpecies::PerturbLayout> CreatePerturbLayout() const override {
    return std::make_unique<PerturbLayout>();
  }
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
  /** Carries delta and theta across the later switches; the transition is the composite's. */
  void CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                     const BaseSpecies::PerturbLayout& new_base,
                                     const double* old_y,
                                     double* new_y,
                                     const PerturbSwitchContext& ctx) const override;
  StressEnergyContribution StressEnergy(const BaseSpecies::PerturbLayout& base,
                                        const perturb_vector* pv,
                                        const double* y,
                                        const double* pvecback,
                                        const perturb_workspace* ppw) const override;

 private:
  double WAt(double a) const {
    return (a < a_star_) ? -1. : w_NEDE_;
  }

  const background& pba_;
  const BackgroundModule* bgm_ = nullptr;
  double w_NEDE_;    ///< equation of state and sound speed after the transition
  double rho_star_;  ///< rho before the transition, f_NEDE H_*^2
  double a_star_;    ///< scale factor of the transition
};

/**
 * Cold New Early Dark Energy (Niedermann & Sloth, arXiv:1910.10739 and 2006.06686; the H0 Olympics,
 * 2107.10291 sec. 2.4.5, and the H0 World Cup, 2607.13283), following TriggerCLASS: a composite of
 * NEDE's vacuum energy and fluid (NEDEFluidSpecies) and its trigger, an ultra-light axion of mass
 * m_NEDE (UltraLightAxionSpecies).
 *
 * The vacuum decays in a first-order phase transition once the expansion rate falls to
 * H_* = H_over_m_NEDE m_NEDE; f_NEDE is its share of the total density there, where rho_tot = H_*^2.
 * The transition happens on a surface of constant trigger field, and the junction conditions of
 * 2006.06686 seed the fluid from it:
 *
 *   delta = -3 (1+w) aH delta_phi/phi',   theta = k^2 delta_phi/phi',   shear = 0.
 *
 * The trigger keeps oscillating after the transition and is fuzzy dark matter of density
 * Omega_trigger_NEDE today, the World Cup's fourth parameter. At Omega_trigger_NEDE = 0 it is a
 * tracer: its equations are linear, delta_phi/phi' does not depend on its amplitude, and it is
 * left out of the budget and dropped at the transition (the three-parameter model of #443).
 * Otherwise its background is solved privately with NEDE's (the composite's private solve), and
 * it becomes Passaglia & Hu's effective fluid at m/H = ula_switch_m_over_H.
 *
 * The composite owns the approximations of both children: the transition, which the tracer
 * shares, and the trigger's switch. Synchronous gauge only.
 *
 * Input: f_NEDE, w_NEDE (default 2/3), H_over_m_NEDE (default 0.2), exactly one of m_NEDE [1/Mpc],
 * z_c_NEDE and log10_z_c_NEDE (the transition redshift, which then sets m_NEDE), and
 * Omega_trigger_NEDE (default 0). Derived: NEDE.z_star, NEDE.m_NEDE, and the trigger's
 * NEDE.phi_ini and NEDE.z_switch. Design:
 * docs/superpowers/specs/2026-11-29-nede-trigger-dark-matter-design.md.
 */
class NEDESpecies : public CompositeSpecies {
 public:
  static constexpr std::string_view kTypeName = "nede";
  enum ChildIndex { kFluid = 0, kTrigger = 1 };

  NEDESpecies(std::unique_ptr<NEDEFluidSpecies> fluid,
              std::unique_ptr<UltraLightAxionSpecies> trigger);

  static std::vector<Named> CreateAll(const SpeciesBuildContext& ctx);

  /** m_NEDE, then the children's z_star, phi_ini and z_switch. */
  std::optional<double> GetParam(const std::string& name) const override;

  void SetBackgroundModule(const BackgroundModule* bgm) override {
    bgm_ = bgm;
    CompositeSpecies::SetBackgroundModule(bgm);
  }

  /** The fluid's (.)rho_NEDE, and the trigger's columns. */
  void AddBackgroundOutput(OutputTable& row, const double* pvecback) const override {
    fluid_->AddBackgroundOutput(row, pvecback);
    trigger_->AddBackgroundOutput(row, pvecback);
  }

  bool SupportsNewtonianGauge() const override {
    return false;
  }
  /** The tracer is as #443's trigger, which started at 0 in every mode; a trigger with a
   *  density has adiabatic initial conditions only. */
  bool SupportsIsocurvatureInitialConditions() const override {
    return trigger_->solution().tracer;
  }
  double SourceSamplingRate(const double* pvecback) const override {
    return trigger_->SourceSamplingRate(pvecback);
  }

  /** Slot 0 is the transition, slot 1 the trigger's switch to the effective fluid (none for a
   *  tracer, which ends at the transition). */
  int ApproximationCount() const override {
    return trigger_->solution().tracer ? 1 : 2;
  }
  int ApproximationRegimeAt(int which, double k, const double* pvecback) const override;
  /** The children's own copies, then the junction conditions at the transition. */
  void CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                     const BaseSpecies::PerturbLayout& new_base,
                                     const double* old_y,
                                     double* new_y,
                                     const PerturbSwitchContext& ctx) const override;

  const NEDEFluidSpecies& fluid() const {
    return *fluid_;
  }
  const UltraLightAxionSpecies& trigger() const {
    return *trigger_;
  }

 private:
  NEDEFluidSpecies* fluid_;
  UltraLightAxionSpecies* trigger_;
  const BackgroundModule* bgm_ = nullptr;
};
