#pragma once
#include <algorithm>
#include <memory>
#include <string>
#include <vector>

#include "base_species.h"

/**
 * CompositeSpecies: a BaseSpecies that owns N child species and acts as a
 * single all_species_ entry for a physically coupled sector.
 *
 * Background methods sum over children. The perturbation interface (layout
 * signatures) is implemented by each concrete composite: its PerturbLayout
 * nests one sub-layout per child, and every method forwards the matching
 * sub-layout to the child, e.g. child->Delta(my.child_layout, ...).
 *
 * Conventions concrete composites must follow so the Einstein equations
 * get the right totals:
 *   Delta  = rho-weighted average:      Rho() * Delta() == sum_i(rho_i * delta_i)
 *   Theta  = (rho+p)-weighted average:  (Rho()+P()) * Theta() == sum_i((rho_i+p_i) * theta_i)
 *   delta_p / rho_plus_p_shear = summed inside StressEnergy.
 * PerturbDerivs runs a two-phase dispatch:
 *   1. Each child's PerturbDerivs (free-streaming terms)
 *   2. AddCouplingDerivs (coupling terms — override in concrete subclasses)
 */
class CompositeSpecies : public BaseSpecies {
 public:
  CompositeSpecies(std::string name, EnergyType energy_type)
      : BaseSpecies(std::move(name), energy_type) {
    delegates_tally_ = true;
  }

  /** Generic composite layout: one owning sub-layout per child, aligned 1:1 with
   *  children_ (construction order). Concrete composites that need a typed child
   *  field cast child_layouts[k] to the concrete child layout. */
  struct PerturbLayout : BaseSpecies::PerturbLayout {
    std::vector<std::unique_ptr<BaseSpecies::PerturbLayout>> child_layouts;
  };

  std::unique_ptr<BaseSpecies::PerturbLayout> CreatePerturbLayout() const override;

  void RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                   perturb_vector* pv,
                                   const precision* ppr,
                                   int& index_pt,
                                   const perturb_workspace* ppw,
                                   int gauge) override;
  void ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                              double* y,
                              const PerturbIcContext& ctx) override;
  StressEnergyContribution StressEnergy(const BaseSpecies::PerturbLayout& base,
                                        const perturb_vector* pv,
                                        const double* y,
                                        const double* pvecback,
                                        const perturb_workspace* ppw) const override;
  void DelegateTally(const BaseSpecies::PerturbLayout& base,
                     const perturb_vector* pv,
                     const double* y,
                     const double* pvecback,
                     const perturb_workspace* ppw,
                     StressEnergyContribution& total,
                     StressEnergyContribution& total_cold,
                     StressEnergyContribution& total_warm) const override;
  void PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                     double tau,
                     const double* y,
                     double* dy,
                     const perturb_parameters_and_workspace& ppaw) const override;
  void PerturbDerivsDiagonal(const BaseSpecies::PerturbLayout& base,
                             double tau,
                             const double* y,
                             double* diag,
                             const perturb_parameters_and_workspace& ppaw) const override;
  void FillSources(const BaseSpecies::PerturbLayout& base,
                   const double* y,
                   const double* dy,
                   PerturbSourceContext& ctx) const override;
  /** Names every child's transfer columns, in children_ order. Chained like every
   *  other per-species hook so that a composite which allocates a child's source
   *  slot (RegisterTransferSourceIndices) and fills it (FillSources) also names
   *  it — without this the columns are computed every step and thrown away, and
   *  d_tot is not reconstructible from the d_i (issue #391). Composites that own
   *  slots at composite level override and chain to this first. */
  void AddTransferOutput(OutputTable& row,
                         const double* tk,
                         const PerturbationsModule& mod,
                         file_format fmt,
                         TransferColumnSection section = TransferColumnSection::all) const override;
  /** Chains each child's k_output_values columns, in children_ order. Composites
   *  that publish sector-level aggregates their children cannot form (the DNCDM
   *  a4Pi decomposition) override and add those on top. */
  void AddPerturbationOutput(OutputTable& row,
                             const BaseSpecies::PerturbLayout& base,
                             double tau,
                             const double* y,
                             const PerturbationsModule& mod,
                             const perturb_workspace* ppw) const override;

  void PerturbSynchronousToNewtonian(const BaseSpecies::PerturbLayout& base,
                                     double* y,
                                     const PerturbIcContext& ctx) override;
  void CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                     const BaseSpecies::PerturbLayout& new_base,
                                     const double* old_y,
                                     double* new_y,
                                     const PerturbSwitchContext& ctx) const override;

  // ── Registration ────────────────────────────────────────────────────────
  void RegisterBackgroundIndices(int& index_bg) override;
  void RegisterIntegrationIndices(int& index_bi) override;
  void RegisterTransferSourceIndices(int& index_tp, const SourceRequestContext& ctx) override;
  // ── Omega0 (closure) ────────────────────────────────────────────────────
  /** Sums GetOmega0() over all children. */
  double GetOmega0() const override {
    double sum = 0.0;
    for (const auto& c : children_) {
      sum += c->GetOmega0();
    }
    return sum;
  }

  /** Append one budget line per child (label = child name(), omega = today
   *  Rho/rho_crit, bucket = BudgetBucketOf(child)) for background_output_budget().
   *  The composite owns its sector breakdown; children_ is never exposed. */
  void AppendBudgetLines(const double* pvecback_today,
                         double rho_crit,
                         std::vector<BudgetLine>& out) const {
    for (const auto& c : children_) {
      out.push_back({c->name(), c->Rho(pvecback_today) / rho_crit, BudgetBucketOf(*c)});
    }
  }

  /** A composite is explicit-evolver safe only if every child is. Unlike
   *  HasNcdm() this DOES scan children: the question is about the stiffness of
   *  the merged system, to which each child contributes its own equations. */
  bool SupportsExplicitPerturbationEvolver() const override {
    for (const auto& c : children_) {
      if (!c->SupportsExplicitPerturbationEvolver()) {
        return false;
      }
    }
    return true;
  }

  /** s_l must cover the deepest hierarchy anywhere in the subtree, so this DOES
   *  scan children -- a composite owns no multipoles of its own, and the whole
   *  point of #421 is that the daughter's requirement must reach the module. */
  int MaxMultipole(const precision* ppr, PerturbMode mode) const override {
    int l_max = 0;
    for (const auto& c : children_) {
      l_max = std::max(l_max, c->MaxMultipole(ppr, mode));
    }
    return l_max;
  }

  /** A composite benefits from `etd` if ANY child does -- the exponential step
   *  is chosen for the whole system, so one stiff diagonal in the subtree is
   *  enough to make it worth taking. */
  bool PrefersExponentialPerturbationEvolver() const override {
    for (const auto& c : children_) {
      if (c->PrefersExponentialPerturbationEvolver()) {
        return true;
      }
    }
    return false;
  }

  /** ...but it is only SAFE under etd if EVERY child is, which is why this
   *  scans rather than combining the two answers above; see
   *  BaseSpecies::SupportsExponentialPerturbationEvolver(). */
  bool SupportsExponentialPerturbationEvolver() const override {
    for (const auto& c : children_) {
      if (!c->SupportsExponentialPerturbationEvolver()) {
        return false;
      }
    }
    return true;
  }

  /** Sums GetRadiationOmega0() over all children (dark-radiation children
   *  contribute their Omega0; matter children contribute 0). */
  double GetRadiationOmega0() const override {
    double sum = 0.0;
    for (const auto& c : children_) {
      sum += c->GetRadiationOmega0();
    }
    return sum;
  }

  /** Sums DarkRadiationRhoToday() over all children. */
  double DarkRadiationRhoToday(const double* pvecback_integration) const override {
    double sum = 0.0;
    for (const auto& c : children_) {
      sum += c->DarkRadiationRhoToday(pvecback_integration);
    }
    return sum;
  }

  /** Sums NeutrinoOmega0() over children (matter NCDM children contribute). */
  double NeutrinoOmega0() const override {
    double sum = 0.0;
    for (const auto& c : children_) {
      sum += c->NeutrinoOmega0();
    }
    return sum;
  }

  /** Sums NeffContribution() over children. */
  double NeffContribution(double z) const override {
    double sum = 0.0;
    for (const auto& c : children_) {
      sum += c->NeffContribution(z);
    }
    return sum;
  }

  void PrintNeffInfo() const override {
    for (const auto& c : children_) {
      c->PrintNeffInfo();
    }
  }
  void PrintMassInfo() const override {
    for (const auto& c : children_) {
      c->PrintMassInfo();
    }
  }
  void PrintBackgroundDetails(const double* pvecback_today, double rho_crit_today) const override {
    for (const auto& c : children_) {
      c->PrintBackgroundDetails(pvecback_today, rho_crit_today);
    }
  }

  double MasslessRelativisticRho(const double* pvecback) const override {
    double sum = 0.0;
    for (const auto& c : children_) {
      sum += c->MasslessRelativisticRho(pvecback);
    }
    return sum;
  }
  double DeviationFromRadiation(const double* pvecback) const override {
    double deviation = 0.;
    for (const auto& c : children_) {
      deviation = std::max(deviation, c->DeviationFromRadiation(pvecback));
    }
    return deviation;
  }
  void WarnIfNonlinearUnreliable(double m_ev_threshold) const override {
    for (const auto& c : children_) {
      c->WarnIfNonlinearUnreliable(m_ev_threshold);
    }
  }
  std::vector<double> FreeStreamingWavenumbers() const override {
    std::vector<double> k_fs;
    for (const auto& c : children_) {
      const std::vector<double> child = c->FreeStreamingWavenumbers();
      k_fs.insert(k_fs.end(), child.begin(), child.end());
    }
    return k_fs;
  }

  /** A composite answers for its children (IDR inside IDM_DR_IDR answers N_dg as a lone IDR
   *  would). A composite with names of its own, such as its coupling, answers those and
   *  falls back to this. Two children answering one name is an error: the caller could not
   *  tell which one it got. */
  std::optional<double> GetParam(const std::string& param) const override {
    std::optional<double> answer;
    for (const auto& c : children_) {
      if (const auto value = c->GetParam(param)) {
        class_test_severe(answer.has_value(),
                          "two parts of the composite species '%s' answer '%s'",
                          name().c_str(),
                          param.c_str());
        answer = value;
      }
    }
    return answer;
  }

  /** Looks the name up among the children only. */
  std::optional<double> ChildOmega0(const std::string& name) const override {
    for (const auto& c : children_) {
      if (c->name() == name) {
        return c->GetOmega0();
      }
    }
    return std::nullopt;
  }

  /** Threads a_proposed through all children (e.g. a wrapped DNCDM child
   *  may pull the earliest integration start earlier). */
  double BackgroundAIni(double a_proposed, double tol) const override {
    for (const auto& c : children_) {
      a_proposed = c->BackgroundAIni(a_proposed, tol);
    }
    return a_proposed;
  }

  // ── Background ──────────────────────────────────────────────────────────
  void SetBackgroundModule(const BackgroundModule* bgm) override;
  void SetThermodynamicsModule(const ThermodynamicsModule* thm) override;
  void SetPerturbs(const perturbs* ppt) override;
  void SetBackgroundInitialConditions(const BackgroundICContext& ctx) override;
  void ComputeBackground(double a, const double* pvecback_B, double* pvecback) override;
  void BackgroundDerivs(double tau, const double* y, double* dy, const double* pvecback) override;
  void BackgroundDerivsDiagonal(double tau,
                                const double* y,
                                double* diag,
                                const double* pvecback) override;
  void FinalizeBackground(double a, double H, const double* pvecback_B, double* pvecback) override;
  double Rho(const double* pvecback) const override;
  double P(const double* pvecback) const override;
  /** Each child adds itself, so that a sector whose children are of different kinds (dark
   *  matter and dark energy in IDM_IDE, CDM and quintessence in Type3) is split into both. With
   *  a single energy type of Other, the whole sector counted as dark energy while its pressure
   *  was negative. */
  void AddToEnergySplit(const double* pvecback, EnergySplit& split) const override {
    for (const auto& c : children_) {
      c->AddToEnergySplit(pvecback, split);
    }
  }
  double PPrime(double a,
                double H,
                const double* pvecback_B,
                const double* pvecback) const override;
  double FreestreamingRho(const double* pvecback) const override;

  // ── Matter tally ────────────────────────────────────────────────────────
  bool ClustersAsMatter() const override;
  bool IsColdMatterSpecies() const override;
  bool HasWarmMatter() const override;
  double NonClusteringOmega0() const override;
  double ColdMatterRho(const double* pvecback) const override;
  double ColdMatterOmega0() const override;
  void FinalizeMatterClassification() override;

 protected:
  std::vector<std::unique_ptr<BaseSpecies>> children_;

  /**
   * Override in concrete subclasses to add coupling terms to dy after
   * all children have written their free-streaming contributions.
   * Default: no-op.
   */
  virtual void AddCouplingDerivs(double tau,
                                 const double* y,
                                 double* dy,
                                 const perturb_parameters_and_workspace& ppaw) const;
};
