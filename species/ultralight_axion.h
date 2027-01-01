#pragma once

#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

#include "base_species.h"
#include "species_build_context.h"

struct background;
class BackgroundModule;

/**
 * H^2(a)/H0^2 of the universe without the species being built, before the background is solved:
 * the species built so far (BackgroundDensityOverH0Sq) and the curvature. The closure species, if
 * there is one, joins them only later, so a copy of it is built here, with the density that closes
 * the budget around Omega_target, the density today of the species being built. ctx must outlive
 * the result.
 */
std::function<double(double a)> BuiltSpeciesH2(const SpeciesBuildContext& ctx, double Omega_target);

/** H^2 and its derivative in ln a. */
struct UlaExpansion {
  double H2;
  double dH2_dlna;
};

/** The field and u = dphi/dt. */
struct UlaField {
  double phi;
  double u;
};

/** The effective fluid: ln rho, w and dw/dln a. */
struct UlaFluid {
  double ln_rho;
  double w;
  double dw;
};

/**
 * H^2/H0^2 without an ultra-light axion (BuiltSpeciesH2), tabulated once in ln a, as a cubic spline
 * in ln(H^2/H0^2), for the many private solves of a shooting.
 */
class UlaOtherExpansion {
 public:
  UlaOtherExpansion(const std::function<double(double a)>& H2_over_H02,
                    double ln_a_min,
                    double ln_a_max);

  /** H^2/H0^2 at ln a, and its derivative in ln a. */
  UlaExpansion At(double ln_a) const;

  double ln_a_min() const {
    return ln_a_min_;
  }

  static constexpr double kStep = 0.025;  ///< in ln a

 private:
  double ln_a_min_ = 0.;
  double step_     = kStep;
  std::vector<double> ln_H2_;
  std::vector<double> dd_ln_H2_;
};

/** What the private background solve of an ultra-light axion needs. */
struct UlaProblem {
  double m       = 0.;  ///< mass [1/Mpc]
  double phi_ini = 1.;  ///< initial field, frozen by Hubble friction [reduced Planck mass]
  /** A tracer is left out of H: only its phase matters (NEDE's trigger at Omega_trigger_NEDE = 0). */
  bool tracer                     = false;
  double m_over_H_switch          = 10.;  ///< where it becomes Passaglia & Hu's effective fluid
  double H0                       = 0.;   ///< [1/Mpc]
  const UlaOtherExpansion* others = nullptr;
  /** What a density beside the others adds to H^2 [1/Mpc^2]: NEDE's fluid, for its trigger. Empty
   *  for none. */
  std::function<UlaExpansion(double ln_a)> extra;
  double ln_a_end = 0.05;  ///< tabulated to here, a little past today
};

/**
 * The background of an ultra-light axion, V = m^2 phi^2 / 2, from its private solve: the
 * Klein-Gordon equation in ln a until m/H reaches m_over_H_switch, then Passaglia & Hu's effective
 * fluid (arXiv:2201.10238 sec. 2.1) with w = (3/2)(H/m)^2. Densities in CLASS units (H^2 = rho),
 * u = dphi/dt in cosmic time.
 */
struct UlaSolution {
  double m       = 0.;
  bool tracer    = false;
  double phi_ini = 0.;

  /** Klein-Gordon nodes, ln a ascending, the last one at the switch (or ln_a_end). */
  std::vector<double> kg_ln_a, kg_phi, kg_u, kg_dphi, kg_du;
  /** Effective-fluid nodes from the switch on: ln rho, w and dw/dln a, and the private H. */
  std::vector<double> fl_ln_a, fl_ln_rho, fl_w, fl_dw, fl_H;

  double ln_a_switch = std::numeric_limits<double>::max();  ///< never, unless it switches
  /** At the switch, in Passaglia & Hu's variables (time in units of 1/m): H/m, the matching
   *  constraint kappa = phi_{c,s}''/phi_{c,s}', and the auxiliary fields and their derivatives. */
  double h_switch = 0., kappa_switch = 0.;
  double phi_c = 0., phi_s = 0., dphi_c = 0., dphi_s = 0.;
  double rho_ef_switch = 0.;  ///< the effective fluid's density at the switch
  /** Its density today, also for a tracer (which leaves it out of H and the stress-energy). */
  double rho_today = 0.;

  bool switched() const {
    return fl_ln_a.size() > 1;
  }

  /** The field and u = dphi/dt before the switch (frozen before the first node). */
  UlaField FieldAt(double ln_a) const;
  /** The fluid's ln rho, w and dw/dln a after the switch (w constant past the last node). */
  UlaFluid FluidAt(double ln_a) const;
  /** The density at ln a: the field's before the switch, the fluid's after it. */
  double RhoAt(double ln_a) const;
};

/** Solves the background once, for problem.phi_ini. */
UlaSolution SolveUla(const UlaProblem& problem);

/** Passaglia & Hu's matching of the background at the switch (2201.10238 eqs. 2.3-2.5 and 2.9),
 *  from the field phi, u = dphi/dt, H and dH/d ln a there: fills h_switch, kappa_switch, the
 *  auxiliary fields and rho_ef_switch of @p sol. */
void MatchUlaBackground(double m, double H, double dH_dlna, double phi, double u, UlaSolution& sol);

/**
 * An ultra-light axion with V = m^2 phi^2 / 2 (Passaglia and Hu, arXiv:2201.10238): fuzzy dark matter
 * if heavy, early or late dark energy if light, and NEDE's trigger (see NEDESpecies).
 *
 * Its background depends on H(a), and the background module integrates every species in one
 * pass with no point at which a species may replace its variables. So it is solved privately at
 * construction, with H^2 from the densities of the species built before it plus its own (and
 * NEDE's, for the trigger), and that of the closure species (whose density today is known in
 * advance because this species' present density is an input). The main background
 * then reads the table like a closed form.
 *
 * The field obeys the Klein-Gordon equation until m/H = ula_switch_m_over_H (10, Passaglia & Hu's
 * reference scheme). There it becomes their effective fluid: phi = phi_c cos(m(t - t_*)) +
 * phi_s sin(m(t - t_*)), with the free conditions phi_{c,s}''/phi_{c,s}' = kappa that suppress the
 * fast modes to O(m/H_*)^-3, gives rho_ef, which then evolves with w = (3/2)(H/m)^2. The density
 * steps at the switch from the field's to rho_ef, which differs from it by up to (3/2)(H/m) of
 * it: the cycle average that rho_ef is.
 *
 * Perturbations: delta_phi and delta_phi' before the switch, sourced by -(h'/2) phi' (in the
 * Newtonian gauge the second is ScalarFieldSpecies' q); after it a generalised-dark-matter fluid with c_s^2 = c_{s phi}^2 + (5/4)(H/m)^2,
 * c_{s phi} = (am/k)(sqrt(1 + (k/am)^2) - 1), and c_a^2 from w, seeded by the same matching of
 * delta_phi_{c,s} (their eqs. 3.6-3.8 and 3.15-3.16). Adiabatic initial conditions only: the
 * field is shifted in time with the photons, delta_phi = -phi' delta_g/(4 aH), which is 0 while it
 * is frozen. It clusters as (warm) matter: it is in P_m, not in P_cb.
 *
 * Input: m_ula [eV] and one of Omega_ula / omega_ula, its density today; the initial field is shot
 * to it. Design: docs/superpowers/specs/2026-11-29-nede-trigger-dark-matter-design.md.
 */
class UltraLightAxionSpecies : public BaseSpecies {
 public:
  static constexpr std::string_view kTypeName = "ula";
  /** 1 eV in 1/Mpc: m c^2 / (hbar c). */
  static double InverseMpcPerEv();

  enum Regime { kField = 0, kFluid = 1 };

  /** @p label names its output columns ("ula" gives (.)rho_ula, d_ula, ...). */
  UltraLightAxionSpecies(std::string name,
                         std::string label,
                         const background& pba,
                         UlaSolution solution);

  static std::vector<Named> CreateAll(const SpeciesBuildContext& ctx);

  /** The initial field that gives Omega_target today (in units of the critical density) if the
   *  field is a tracer: the shooting's first guess. */
  static double GuessPhiIni(UlaProblem problem, double Omega_target);
  /** The solution whose density today is Omega_target, from GuessPhiIni. */
  static UlaSolution Shoot(UlaProblem problem, double Omega_target);

  const UlaSolution& solution() const {
    return solution_;
  }
  /** The field and its conformal derivative before the switch, from the private solution. The
   *  perturbations read them here and not in the background table: the columns change from the
   *  field to the fluid at the switch, and the table's splines mix the two in the interval that
   *  holds it (0.01 in ln a). */
  struct Field {
    double phi;
    double phi_prime;
  };
  Field FieldAt(double a) const;

  double GetOmega0() const override;
  /** phi_ini, and z_switch once it switches. */
  std::optional<double> GetParam(const std::string& name) const override;
  /** Refuses: its own solve did not see a species built after it. */
  double BackgroundDensityOverH0Sq(double a, double H0) const override;

  bool SupportsIsocurvatureInitialConditions() const override {
    return false;
  }
  /** Fuzzy dark matter clusters, but not as cold matter: it is in P_m, not in P_cb. A tracer
   *  does not count. */
  bool ClustersAsMatter() const override {
    return !solution_.tracer;
  }
  bool IsColdMatterSpecies() const override {
    return false;
  }
  void WarnIfNonlinearUnreliable(double m_ev_threshold) const override;
  /** While the field oscillates its density rings at 2m: twenty samples per period. */
  double SourceSamplingRate(const double* pvecback) const override;

  // ── Background ─────────────────────────────────────────────────────────────
  void SetBackgroundModule(const BackgroundModule* bgm) override {
    bgm_ = bgm;
  }
  void RegisterBackgroundIndices(int& index_bg) override;
  void ComputeBackground(double a, const double* pvecback_B, double* pvecback) override;
  double P(const double* pvecback) const override {
    return pvecback[index_bg_p_];
  }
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

  struct PerturbLayout : BaseSpecies::PerturbLayout {
    int idx_delta_phi       = -1;  ///< field, before the switch
    int idx_delta_phi_prime = -1;
    int idx_delta           = -1;  ///< effective fluid, after it
    int idx_theta           = -1;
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
                                   possible_gauges gauge) override;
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

  /** The effective fluid's rest-frame sound speed at wavenumber k: c_{s phi}^2 + (5/4)(H/m)^2,
   *  with (H/m)^2 = 2w/3 as the fluid defines it. */
  double FluidCs2(double k, double a, double w) const;

  /** Passaglia & Hu's matching of the perturbations at the switch (their eqs. 3.6-3.8 with the
   *  constraints 3.15): from delta_phi and its conformal derivative, the metric's h' and the
   *  scale factor there, the fluid's delta and theta. Public for the unit test. */
  struct DeltaTheta {
    double delta;
    double theta;
  };
  DeltaTheta MatchPerturbations(
      double k, double a, double delta_phi, double delta_phi_prime, double h_prime) const;

 private:
  /** delta_phi' - phi'_bg psi in either gauge, before the switch (ScalarFieldSpecies::DeltaPhiDot). */
  double DeltaPhiDot(const PerturbLayout& layout,
                     const perturb_vector* pv,
                     const double* y,
                     double phi_prime,
                     const perturb_workspace* ppw) const;
  /** The effective fluid's w and adiabatic c_a^2, from the private solution as FieldAt. */
  struct Fluid {
    double w;
    double ca2;
  };
  Fluid FluidAt(double a) const;

  /** The density contrast and velocity divergence in either regime (theta 0 where phi' = 0). */
  DeltaTheta DeltaThetaAt(const PerturbLayout& layout,
                          const double* y,
                          const perturb_workspace* ppw,
                          double k) const;

  std::string label_;
  const background& pba_;
  UlaSolution solution_;
  const BackgroundModule* bgm_ = nullptr;

  int index_bg_phi_       = -1;
  int index_bg_phi_prime_ = -1;
  int index_bg_w_         = -1;  ///< p/rho (the fluid's w after the switch)
  int index_tp_delta_     = -1;
  int index_tp_theta_     = -1;
};
