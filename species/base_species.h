#pragma once

#include <algorithm>
#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "../include/output_table.h"
#include "shooting_target.h"

// Forward declarations to avoid circular includes
struct background;
struct SpeciesBuildContext;
struct precision;
struct perturb_vector;

/** The three kinds of perturbation modes, for hooks whose answer depends on the mode. */
enum class PerturbMode { scalar, vector, tensor };
struct perturb_workspace;
struct perturb_parameters_and_workspace;

#include "background_ic_context.h"
#include "common.h"
#include "perturb_source_context.h"

class BackgroundModule;      // forward declaration
class ThermodynamicsModule;  // forward declaration

struct perturbs;  // forward declaration

/**
 * Abstract base class for all cosmological species.
 *
 * Each species:
 *  - claims slots in the background vector (pvecback) and integration vector (y)
 *    by implementing Register*Indices()
 *  - computes its background density/pressure in ComputeBackground()
 *  - optionally provides ODE contributions in BackgroundDerivs()
 *  - provides perturbation equations in PerturbDerivs()
 *  - exposes StressEnergy for the Einstein equations
 *
 * The collection in BaseModule is a const SpeciesCollection&. Use .at("CDM")
 * (throws if absent) or .find("CDM") (returns pointer-or-nullptr); iterate
 * with `for (auto& sp : all_species_)` and use sp.key / sp->name() as needed.
 */
class BaseSpecies {
 public:
  /** Classification used by background_functions() to accumulate rho_r, rho_m and the dark
      energy (Omega_de, w_de). Other is split by its pressure at each time: radiation (3p) and
      matter (rho - 3p) while p >= 0, dark energy while p < 0 (since 2026-10-27; a quintessence
      field near w = -1 used to put 4 rho into rho_m). */
  enum class EnergyType { Radiation, Matter, DarkEnergy, Other };
  enum class TransferColumnSection { all, density, velocity };

  // ── Perturbation layout (per-pv per-species index storage) ───────────────
  /**
   * Polymorphic layout base. Each concrete species defines its own subclass
   * holding the perturbation slot indices/sizes it needs. Layouts are owned by
   * perturb_vector::species_layouts (parallel to all_species_, lex-key order).
   * Per-thread isolation comes for free because each thread allocates its own pv.
   */
  struct PerturbLayout {
    virtual ~PerturbLayout() = default;
  };

  /**
   * Produce a fresh layout for this species. Called once per pv during
   * perturb_vector_init, before Register*PerturbationIndices.
   * Default: empty base PerturbLayout (suitable for species with no
   * perturbation slots, or as a placeholder during migration).
   */
  virtual std::unique_ptr<PerturbLayout> CreatePerturbLayout() const {
    return std::make_unique<PerturbLayout>();
  }

  /**
   * Per-workspace working memory: whatever a species needs to scribble on during a
   * perturbation RHS but must not share.
   *
   * perturb_init evolves k-modes concurrently, so hot-path scratch kept as a
   * `mutable` member is a data race — invisible in the physics, and surfacing far
   * from its cause. perturb_workspace is a stack local inside the per-k task, so
   * scratch hung here is private by construction: exactly one per k-mode
   * integration, for the whole integration.
   *
   * Scope differs from PerturbLayout, which lives on the perturb_vector and is
   * rebuilt at every approximation switch. Scratch survives tca/rsa switches, so a
   * species may cache setup work that does not depend on the vector's shape.
   *
   * Default: nullptr, for the species that need nothing.
   */
  struct PerturbScratch {
    virtual ~PerturbScratch() = default;
  };
  virtual std::unique_ptr<PerturbScratch> CreatePerturbScratch() const {
    return nullptr;
  }

  virtual ~BaseSpecies()                     = default;
  BaseSpecies(const BaseSpecies&)            = delete;
  BaseSpecies& operator=(const BaseSpecies&) = delete;

  const std::string& name() const {
    return name_;
  }
  EnergyType energy_type() const {
    return energy_type_;
  }

  /**
   * Called by BackgroundModule after construction to provide access to its
   * indices (index_bg_a_, index_bg_H_, etc.) and background state.
   * Species that need it override this; default is no-op.
   */
  virtual void SetBackgroundModule(const BackgroundModule* /*bgm*/) {}

  /**
   * Called by PerturbationsModule during construction to provide access to
   * the thermodynamics module (pvecthermo indices, etc.). Default: no-op.
   */
  virtual void SetThermodynamicsModule(const ThermodynamicsModule* /*thm*/) {}

  /**
   * Called by PerturbationsModule during construction to provide access to
   * the perturbs struct (alpha_idm_dr, gauge, etc.). Default: no-op.
   */
  virtual void SetPerturbs(const perturbs* /*ppt*/) {}

  /** The derived parameters this species answers, by name; std::nullopt for any other
   *  name. Overriding this is all it takes to offer a new one: Cosmology::GetDerivedParameter
   *  (classy's get_current_derived_parameters) asks every species for a name no module owns,
   *  and "<instance>.<name>" asks this instance alone. Two species answering one plain name
   *  is an error that tells the caller to use the dotted form. A name a module owns keeps the
   *  module's meaning: NEDE's z_star is reachable only as "NEDE.z_star". Every species also
   *  gives f_peak, a_peak and z_peak, the peak of its energy fraction, in the dotted form,
   *  from the background table. A composite answers for its children. */
  virtual std::optional<double> GetParam(const std::string& /*name*/) const {
    return std::nullopt;
  }

  // ── Background ────────────────────────────────────────────────────────────

  /**
   * Claim consecutive slots in pvecback. Called once during background_indices().
   * Implementation must assign index_bg_rho_ (and any other needed indices) and
   * increment index_bg accordingly.
   */
  virtual void RegisterBackgroundIndices(int& index_bg) = 0;

  /**
   * Claim slots in the ODE integration vector y. Called during background_indices().
   * Default: no integrated variables (analytic species do not need this).
   */
  virtual void RegisterIntegrationIndices(int& index_bi) {}

  /**
   * Set initial conditions for ODE-integrated background variables.
   * @param ctx Background initial-condition context (a_ini, rho_rad,
   *            and the integration vector to fill).
   */
  virtual void SetBackgroundInitialConditions(const BackgroundICContext& ctx) {}

  /**
   * Compute species background quantities at scale factor a.
   * pvecback_B is the current ODE integration vector.
   * Write density (and any other owned quantities) into pvecback.
   */
  virtual void ComputeBackground(double a, const double* pvecback_B, double* pvecback) = 0;

  /**
   * Contribute to dy/dtau for species with ODE-integrated background variables.
   * pvecback already contains all evaluated background quantities.
   * Default: nothing (species with analytic rho(a) don't override this).
   */
  virtual void BackgroundDerivs(double tau, const double* y, double* dy, const double* pvecback) {}

  /**
   * Contribute d(dy_i)/d(y_i) — the DIAGONAL of this species' background Jacobian —
   * for the slots it owns, in the same units and layout as BackgroundDerivs.
   *
   * For the exponential evolver, which integrates the diagonal exactly and carries
   * the remainder explicitly. ACCUMULATE (+=): the caller zeroes the buffer once, and
   * a composite's rungs each add their own slots.
   *
   * Default: nothing. That is the correct answer for a species without a stiff
   * self-coupling, not a fallback — at diag = 0 the exponential step degenerates
   * smoothly to its explicit counterpart.
   *
   * A diagonal that is not the true one costs efficiency and conditioning, never
   * correctness (the evolver forms N = f - Ly, so the fixed point is exact for any L).
   * A wrong SIGN is the dangerous case; pin any implementation against finite
   * differences of BackgroundDerivs.
   */
  virtual void BackgroundDerivsDiagonal(double tau,
                                        const double* y,
                                        double* diag,
                                        const double* pvecback) {}

  /** Energy density at current background state: the slot index_bg_rho_, which the species
   *  registers and fills. Composites sum over their children. */
  virtual double Rho(const double* pvecback) const {
    return pvecback[index_bg_rho_];
  }

  /** Pressure at current background state. */
  virtual double P(const double* pvecback) const = 0;

  /** The background's split of the content into radiation, matter and dark energy: Omega_r,
   *  Omega_m, Omega_de and w_de in the background table, and Omega0_m. */
  struct EnergySplit {
    double rho_r  = 0.;
    double rho_m  = 0.;
    double rho_de = 0.;
    double p_de   = 0.;
  };

  /** Adds this species to the split by its energy type: a species of type Other is radiation
   *  (3p) and matter (rho - 3p) while its pressure is positive, and dark energy while it is
   *  negative. A quintessence field near w = -1 would otherwise put 4 rho into rho_m and -3 rho
   *  into rho_r (Omega_m(z = 0) 0.486 instead of 0.312 for Omega_scf = 0.1 at w = -0.25), and so
   *  would the axion EDE fluid before it thaws. See
   *  docs/superpowers/specs/2026-10-27-halofit-dark-energy-design.md. CompositeSpecies adds its
   *  children instead, so that a sector of dark matter and dark energy is split into both. */
  virtual void AddToEnergySplit(const double* pvecback, EnergySplit& split) const;

  /**
   * Post-Friedmann. This species' conformal-time pressure derivative p'
   * (a' / a = a*H). pvecback_B is the ODE state (IN); pvecback is fully
   * populated through H. Default 0 (matter / Lambda).
   */
  virtual double PPrime(double a,
                        double H,
                        const double* pvecback_B,
                        const double* pvecback) const {
    return 0.;
  }

  /**
   * Post-Friedmann. Write this species' H-dependent owned output slots.
   * H passed explicitly so the hook need not re-read it. Default no-op.
   */
  virtual void FinalizeBackground(double a, double H, const double* pvecback_B, double* pvecback) {}

  // ── Background output ─────────────────────────────────────────────────────

  /**
   * True for species that are free-streaming and massless at IC time
   * (deep radiation domination). Used to accumulate rho_nu / fracnu in
   * perturbation IC setup. Static at construction time.
   * Default: false.
   */
  virtual bool IsFreestreaming() const {
    return false;
  }

  /**
   * Free-streaming radiation density contributed by this species at the current
   * background state. Plain species derive this from IsFreestreaming(); composites
   * override it to sum over their children.
   */
  virtual double FreestreamingRho(const double* pvecback) const {
    return IsFreestreaming() ? Rho(pvecback) : 0.;
  }

  /** Where this species' energy density sits in pvecback. Rho() is the way to read
   *  it; the index itself is for callers that must address the slot directly. */
  int bg_rho_index() const {
    return index_bg_rho_;
  }

  /**
   * This species' columns of the background table (background.dat, classy's
   * get_background()), for one row: row.Set(name, value) per column, and row.AddNote(...)
   * for a header line on their units. pvecback is the background at that row.
   * Called by BackgroundModule::GetOutputTable(). Default: no columns.
   */
  virtual void AddBackgroundOutput(OutputTable& /*row*/, const double* /*pvecback*/) const {}

  /**
   * Called once after the full background table is built. Lets a species run
   * table-scope analysis over its own columns. Default no-op.
   */
  virtual void ProcessBackgroundTable(const double* /*background_table*/,
                                      int /*n_rows*/,
                                      int /*row_stride*/,
                                      const double* /*z_table*/) {}

  // ── Perturbations ─────────────────────────────────────────────────────────

  // ── Per-species layout signatures ───────────────────────────────────────

  /**
   * Register this species' transfer-source (index_tp) slots. Set once in
   * perturb_indices_of_perturbs() before the k-loop; mirrors
   * RegisterBackgroundIndices (k-independent, cached in a plain species member).
   * Takes no PerturbLayout — that absence marks it as non-per-k state.
   * Default: no-op (species that emit no transfer functions).
   */
  virtual void RegisterTransferSourceIndices(int& /*index_tp*/,
                                             const SourceRequestContext& /*ctx*/) {}

  virtual void RegisterPerturbationIndices(PerturbLayout& /*layout*/,
                                           perturb_vector* /*pv*/,
                                           const precision* /*ppr*/,
                                           int& /*index_pt*/,
                                           const perturb_workspace* /*ppw*/,
                                           int /*gauge*/) {}

  virtual void RegisterVectorPerturbationIndices(PerturbLayout& /*layout*/,
                                                 perturb_vector* /*pv*/,
                                                 const precision* /*ppr*/,
                                                 int& /*index_pt*/,
                                                 const perturb_workspace* /*ppw*/,
                                                 int /*gauge*/) {}

  virtual void RegisterTensorPerturbationIndices(PerturbLayout& /*layout*/,
                                                 perturb_vector* /*pv*/,
                                                 const precision* /*ppr*/,
                                                 int& /*index_pt*/,
                                                 const perturb_workspace* /*ppw*/,
                                                 int /*gauge*/) {}

  /**
   * Contribute to dy for the scalar perturbation ODE at conformal time tau.
   * The PerturbScalarContext inside ppaw->ppw has pre-computed metric terms,
   * cross-species state (delta_g, theta_g, theta_b, ...), and approximation flags.
   * The layout is this species' PerturbLayout slot (ppw->pv->species_layouts[i]);
   * composites receive their own layout and pass nested sub-layouts to children.
   */
  virtual void PerturbDerivs(const PerturbLayout& layout,
                             double tau,
                             const double* y,
                             double* dy,
                             const perturb_parameters_and_workspace& ppaw) const = 0;

  /**
   * The same for the scalar perturbation ODE; see BackgroundDerivsDiagonal for the
   * accumulate contract, the zero default and the wrong-sign warning, which apply
   * verbatim here.
   */
  virtual void PerturbDerivsDiagonal(const PerturbLayout& /*layout*/,
                                     double /*tau*/,
                                     const double* /*y*/,
                                     double* /*diag*/,
                                     const perturb_parameters_and_workspace& /*ppaw*/) const {}

  /** Contribute to dy for the vector perturbation ODE. Default: no-op. */
  virtual void PerturbVectorDerivs(const PerturbLayout& /*layout*/,
                                   double /*tau*/,
                                   const double* /*y*/,
                                   double* /*dy*/,
                                   const perturb_parameters_and_workspace& /*ppaw*/) const {}

  /** Contribute to dy for the tensor perturbation ODE. Default: no-op. */
  virtual void PerturbTensorDerivs(const PerturbLayout& /*layout*/,
                                   double /*tau*/,
                                   const double* /*y*/,
                                   double* /*dy*/,
                                   const perturb_parameters_and_workspace& /*ppaw*/) const {}

  /** Tensor modes: set the monopole of this species' own hierarchy at the initial time. @p f0 is its
   *  value for a massless free-streaming species, \f$ F_0 = \sqrt{6}\,\delta h \f$, where
   *  \f$ \delta h \f$ is the term of order \f$ (k\tau)^2 \f$ of the gravitational wave (see
   *  PerturbationsModule::perturb_initial_conditions). Default: no-op, for a species without a tensor
   *  hierarchy of its own. */
  virtual void ApplyTensorInitialConditions(const PerturbLayout& /*layout*/,
                                            double* /*y*/,
                                            double /*f0*/,
                                            const double* /*pvecback*/) const {}

  /** Vector modes: start this species' own hierarchy at the initial time. @p F holds F_0^(1) ..
   *  F_3^(1) of a massless free-streaming species in the optimal basis, in the synchronous frame
   *  (see PerturbationsModule::perturb_initial_conditions); @p V_newtonian is V in the Newtonian
   *  gauge, whose frame moves by V, and 0 in the synchronous one. Default: no-op, for a species
   *  without a vector hierarchy of its own. */
  virtual void ApplyVectorInitialConditions(const PerturbLayout& /*layout*/,
                                            double* /*y*/,
                                            const double* /*F*/,
                                            double /*V_newtonian*/,
                                            const double* /*pvecback*/) const {}

  /** Vector modes: add this species' anisotropic stress, a^2 p pi^(1), to
   *  perturb_workspace::vector_source_pi (the source of V). @p ssqrt3 is sqrt(1 - 2K/k^2).
   *  Default: no-op. */
  virtual void ContributeVectorStress(const PerturbLayout& /*layout*/,
                                      double /*a*/,
                                      double /*ssqrt3*/,
                                      const double* /*y*/,
                                      perturb_workspace* /*ppw*/) const {}

  /** This species' columns in one row of a tensor k_output_values table (perturbations_k*_t.dat):
   *  row.Set(name, value) per column, at wavenumber k and scale factor a. Called only when the
   *  tensor ncdm hierarchy is evolved. Default: no columns. */
  virtual void AddTensorPerturbationOutput(OutputTable& /*row*/,
                                           const PerturbLayout& /*layout*/,
                                           double /*k*/,
                                           double /*a*/,
                                           const double* /*y*/,
                                           const double* /*pvecback*/) const {}

  /** Contribute to the gravitational-wave source term (anisotropic stress) for tensor mode.
   *  Called after perturb_workspace::gw_source is reset to zero.  Default: no-op.
   *  The layout is this species' PerturbLayout slot (ppw->pv->species_layouts[i]). */
  virtual void ContributeTensorGwSource(const PerturbLayout& /*layout*/,
                                        double /*a*/,
                                        const double* /*y*/,
                                        perturb_workspace* /*ppw*/) const {}

  /** The scalar stress-energy contribution of one species at one ODE step
   *  (Ma & Bertschinger). Returned by value: seven doubles, RVO'd into registers
   *  at -O3 (the by-reference accumulator variant was measured to give nothing). */
  struct StressEnergyContribution {
    double rho              = 0.;  // background ρ
    double p                = 0.;  // background P
    double delta_rho        = 0.;  // δρ
    double rho_plus_p_theta = 0.;  // (ρ+P)θ
    double delta_p          = 0.;  // δp
    double rho_plus_p_shear = 0.;  // (ρ+P)σ
    /** ρ' + 3ℋ(ρ+P), the energy the species receives from others: 0 for a stable one. The comoving
     *  matter density δρ − ρ'θ/k² needs it (perturb_matter_sources), so in the Newtonian gauge a
     *  species that clusters as matter and decays or exchanges energy must set it. In the synchronous
     *  gauge θ is that of the baryons and it hardly matters; inverse decays leave it 0 there unless
     *  the output needs it (NeedsExchangeRates). */
    double rho_prime_excess = 0.;

    StressEnergyContribution& operator+=(const StressEnergyContribution& o) {
      rho              += o.rho;
      p                += o.p;
      delta_rho        += o.delta_rho;
      rho_plus_p_theta += o.rho_plus_p_theta;
      delta_p          += o.delta_p;
      rho_plus_p_shear += o.rho_plus_p_shear;
      rho_prime_excess += o.rho_prime_excess;
      return *this;
    }
  };

  /** All scalar stress-energy perturbations in one call. */
  virtual StressEnergyContribution StressEnergy(const PerturbLayout& layout,
                                                const perturb_vector* pv,
                                                const double* y,
                                                const double* pvecback,
                                                const perturb_workspace* ppw) const = 0;

  // ── Stress-energy + matter tally (hot path) ───────────────────────────────
  // Non-virtual wrapper, inlined at the loop call site (e.species is BaseSpecies*).
  // Plain species: one virtual call (StressEnergy) + accumulate. Composites set
  // delegates_tally_ and forward the WHOLE call per child via DelegateTally, so each
  // child is evaluated exactly once. The three accumulators are owned by the module
  // loop; StressEnergyContribution::operator+= is reused as the bucket combiner.
  // ppw is only passed through to StressEnergy (never dereferenced), so this compiles
  // with perturb_workspace forward-declared.
  void TallyStressEnergy(const PerturbLayout& layout,
                         const perturb_vector* pv,
                         const double* y,
                         const double* pvecback,
                         const perturb_workspace* ppw,
                         StressEnergyContribution& total,
                         StressEnergyContribution& total_cold,
                         StressEnergyContribution& total_warm) const {
    if (delegates_tally_) {
      DelegateTally(layout, pv, y, pvecback, ppw, total, total_cold, total_warm);
      return;
    }
    const StressEnergyContribution se  = StressEnergy(layout, pv, y, pvecback, ppw);
    total                             += se;
    // Actual ρ/δρ/(ρ+P)θ — no ρ−3P proxy. Radiation never reaches here (it does not
    // cluster as matter), so there is nothing to "zero out".
    if (clusters_as_matter_) {
      (is_cold_ ? total_cold : total_warm) += se;
    }
  }

  // Seam: only composites (delegates_tally_ == true) override this; plain species
  // never reach the base body.
  virtual void DelegateTally(const PerturbLayout& /*layout*/,
                             const perturb_vector* /*pv*/,
                             const double* /*y*/,
                             const double* /*pvecback*/,
                             const perturb_workspace* /*ppw*/,
                             StressEnergyContribution& /*total*/,
                             StressEnergyContribution& /*total_cold*/,
                             StressEnergyContribution& /*total_warm*/) const {}

  // ── Stage 1: Output ──────────────────────────────────────────────────────

  /**
   * This species' transfer functions (delta, theta) in one row of a transfer table, one
   * row per k: row.Set(name, tk[index_tp_...]) per column it has. tk is T_i(k) at that k,
   * indexed by the source indices. Called by PerturbationsModule::TransferTables. In
   * class_format the module asks for the density and the velocity sections separately, to
   * keep the historical column order.
   */
  virtual void AddTransferOutput(
      OutputTable& /*row*/,
      const double* /*tk*/,
      const PerturbationsModule& /*mod*/,
      file_format /*fmt*/,
      TransferColumnSection /*section*/ = TransferColumnSection::all) const {}

  /**
   * This species' columns in one row of a scalar k_output_values table
   * (perturbations_k*_s.dat), one row per output time: row.Set(name, value) per column it
   * has. Called by perturb_print_variables during the integration of that wavenumber.
   *
   * layout is the species' own sub-layout, passed in rather than resolved from
   * collection_index_ so that CompositeSpecies can chain this to children, which
   * are not registered in the collection and have no valid collection_index_.
   */
  virtual void AddPerturbationOutput(OutputTable& /*row*/,
                                     const PerturbLayout& /*base*/,
                                     double /*tau*/,
                                     const double* /*y*/,
                                     const PerturbationsModule& /*mod*/,
                                     const perturb_workspace* /*ppw*/) const {}

  // ── Stage 2: Source filling ───────────────────────────────────────────────

  /**
   * Write per-k, per-tau source values for this species into the source table.
   * Called in perturb_sources() for the scalar modes, after the metric and temperature sources
   * are set; ctx.SetSource(index_tp, value) stores one.
   * Default: no-op.
   */
  virtual void FillSources(const PerturbLayout& /*layout*/,
                           const double* /*y*/,
                           const double* /*dy*/,
                           PerturbSourceContext& /*ctx*/) const {}

  // ── Stage 3: Initial conditions ───────────────────────────────────────────

  /**
   * Write synchronous-gauge initial conditions for this species into y[].
   * y[] == ppw->pv->y. The module pre-computes ctx.delta_g_ic, ctx.delta_ur, etc.
   * Guard each IC type: if (ctx.index_ic == ctx.p_mod->index_ic_ad_) { ... }
   * Newtonian gauge transformation is handled by the module after this loop.
   * Default: no-op.
   */
  virtual void ApplyInitialConditions(const PerturbLayout& /*layout*/,
                                      double* /*y*/,
                                      const PerturbIcContext& /*ctx*/) {}

  // ── Approximations owned by the species (scalar modes) ────────────────────
  //
  // A species whose set of evolved variables changes at some time declares an
  // approximation. The module reserves its slot in ppw->approx, asks
  // ApproximationRegimeAt at each (k, tau), bisects for the switch time, and calls
  // CopyPerturbationsAcrossSwitch there. Regimes are numbered chronologically.
  // Design: docs/superpowers/specs/2026-09-23-species-owned-approximations-design.md

  /** How many approximations this species owns. Default 0. */
  virtual int ApproximationCount() const {
    return 0;
  }

  /** The regime of approximation `which` for wavenumber k at the time of pvecback. */
  virtual int ApproximationRegimeAt(int /*which*/, double /*k*/, const double* /*pvecback*/) const {
    return 0;
  }

  /** The regime of approximation `which` that the workspace is integrating in. */
  int ApproximationRegime(const perturb_workspace* ppw, int which = 0) const;

  /** Read this species' approximations from the slots `owner` owns, from `first_slot` on. A child
   *  of a composite is not in the collection and owns no slots: its composite owns them (it
   *  reports their count and regimes) and tells each child where its own are. Two children may
   *  read one slot, when they switch together (NEDE's transition ends its trigger tracer). */
  void ReadApproximationsFrom(const BaseSpecies& owner, int first_slot) {
    approx_owner_      = &owner;
    approx_first_slot_ = first_slot;
  }

  /** The regime of approximation `which` before the switch that ctx describes. A switch
   *  that leaves a species' variables in place (a tight coupling ending) is told apart
   *  from the switches of other approximations only by this. */
  int ApproximationRegimeBefore(const PerturbSwitchContext& ctx, int which = 0) const;

  /**
   * Copy perturbation state from one layout to another across an approximation switch.
   * Called when the perturbation vector is reallocated (e.g., NCDM FA collapse from
   * full Boltzmann hierarchy to fluid variables delta/theta/shear).
   * Default: no-op. Most species have no approximation switches.
   */
  virtual void CopyPerturbationsAcrossSwitch(const PerturbLayout& /*old_layout*/,
                                             const PerturbLayout& /*new_layout*/,
                                             const double* /*old_y*/,
                                             double* /*new_y*/,
                                             const PerturbSwitchContext& /*ctx*/) const {}

  // ── What the perturbations of this species are coded for ──────────────────
  // The module asks every species before it integrates, and refuses the run with
  // the species' name.

  /** False if this species has adiabatic initial conditions only (no cdi, bi, nid
   *  or niv). Default true. */
  virtual bool SupportsIsocurvatureInitialConditions() const {
    return true;
  }

  // ── Synchronous → Newtonian gauge transformation ──────────────────────────
  /**
   * Log conformal-time derivative of the background density, ρ'/ρ (ρ' ≡ dρ̄/dτ).
   * Single source of truth for the density-contrast gauge shift. Default:
   * ρ'/ρ = -3ℋ(Rho+P)/Rho.
   *
   * A species reports ONLY its own equation of motion — exactly the terms in its
   * own BackgroundDerivs. A species with an intrinsic sink overrides (DCDM decays
   * whatever receives the energy: -3ℋ - aΓ). A species that is SOURCED from
   * outside does not: DarkRadiationSpecies and WdmDecayProductSpecies are fed by
   * their parent composite's BackgroundDerivs, so they report pure dilution and
   * it is the composite's job to correct for the coupling.
   * @param pvecback Current background-quantity vector.
   * @param a_prime_over_a  ℋ = a'/a (base does not store H/a indices).
   */
  virtual double RhoPrimeOverRho(const double* pvecback, double a_prime_over_a) const {
    return -3. * a_prime_over_a * (Rho(pvecback) + P(pvecback)) / Rho(pvecback);
  }

  /**
   * Transform this species' own perturbation variables from synchronous to
   * Newtonian gauge, in place in y[]. Called by the module after alpha is known
   * (ctx.alpha filled). The synchronous IC is already in y[]
   * (ApplyInitialConditions runs in both gauges), so this is a pure shift/re-seed.
   * Default: no-op (species with no perturbed variables, e.g. cosmological constant).
   */
  virtual void PerturbSynchronousToNewtonian(const PerturbLayout& /*layout*/,
                                             double* /*y*/,
                                             const PerturbIcContext& /*ctx*/) {}

  // ── Shooter / root-finding ────────────────────────────────────────────────
  // Reported after construction; non-empty iff this species guessed its unknown
  // (target-form input set, direct unknown absent). Drives target detection, the
  // unknown vector, and the lazy-shooting trigger.
  virtual std::vector<ShootingTarget> GetShootingTargets() const {
    return {};
  }
  // Initial guess + Jacobian seed for each unknown, same order as GetShootingTargets.
  // Also called by CreateAll to obtain the value to build from when the unknown is absent.
  virtual void ComputeShootingGuess(const SpeciesBuildContext& /*ctx*/,
                                    std::vector<double>& /*guess*/,
                                    std::vector<double>& /*dxdy*/) const {}
  // computed-today minus the requested target. The authoritative target is supplied by
  // the shooter (collected once at discovery), so the species never re-derives it from
  // the file content — in iteration builds DoShooting has set the unknown, which for some
  // species (e.g. DCDM_DR's overlapping Omega_dcdmdr/Omega_ini_dcdm) makes the user's
  // target indistinguishable by key presence.
  virtual double ComputeShootingResidual(const ShootingResidualContext& /*ctx*/,
                                         const ShootingTarget& /*target*/) const {
    return 0.;
  }

  /**
   * Mark which source slots this species writes during FillSources.
   * Called to build the used_in_sources bitmask/index list.
   * ppw is supplied so species can consult their approximation flags.
   * Default: no-op. Sources-writing species override to flag their tp indices.
   */
  virtual void MarkUsedInSources(const PerturbLayout& /*layout*/,
                                 const perturb_workspace* /*ppw*/,
                                 int* /*used_in_sources*/) const {}

  virtual void MarkTensorUsedInSources(const PerturbLayout& /*layout*/,
                                       const perturb_workspace* /*ppw*/,
                                       int* /*used_in_sources*/) const {}

  /**
   * Returns the species' contribution to Omega0 (used for budget closure during
   * construction). For composites, this defaults to summing children. For
   * decay-product species starting at zero, override returning 0.
   */
  virtual double GetOmega0() const = 0;

  /** This species' density at scale factor a in units of H0^2, without a background
   *  table, for events that must be located before the background is solved. The
   *  default scales the GetOmega0() of radiation and matter, and refuses every other
   *  species: one whose density follows another law has to override it. */
  virtual double BackgroundDensityOverH0Sq(double a, double H0) const;

  /** Relativistic (radiation-like) Omega0 contribution at early times.
   *  Default 0; ultra-relativistic and interacting-dark-radiation species override. */
  virtual double GetRadiationOmega0() const {
    return 0.;
  }

  // ── NCDM/DR-family hooks (#308) ───────────────────────────────────────────
  // Neutral defaults let modules loop over all_species_ and call these directly
  // instead of downcasting; composites forward/sum over their children.

  /** Dark-radiation energy density today, read from the integrated background
   *  vector. Default 0; DarkRadiationSpecies returns its own; composites sum. */
  virtual double DarkRadiationRhoToday(const double* /*pvecback_integration*/) const {
    return 0.;
  }

  /** This species' contribution to Omega0 of the neutrino/NCDM sector (fnu).
   *  Default 0; NCDM returns GetOmega0(); composites sum children. */
  virtual double NeutrinoOmega0() const {
    return 0.;
  }

  /** Contribution to N_eff at redshift z. Default 0; NCDM returns GetNeff(z);
   *  composites sum children. */
  virtual double NeffContribution(double /*z*/) const {
    return 0.;
  }

  /** Verbose N_eff line (background_verbose). Default no-op; NCDM prints;
   *  composites forward to children. */
  virtual void PrintNeffInfo() const {}
  /** Verbose mass/omega line (background_verbose). Default no-op; NCDM prints;
   *  composites forward to children. */
  virtual void PrintMassInfo() const {}
  /** Details printed once the background table is built (background_verbose > 2).
   *  @p pvecback_today is today's row of the table, @p rho_crit_today the critical
   *  density in it. Default no-op; the scalar field prints its Omega and potential
   *  parameters; composites forward to children. */
  virtual void PrintBackgroundDetails(const double* /*pvecback_today*/,
                                      double /*rho_crit_today*/) const {}

  /** Contribution to the "relativistic" density of the tensor and vector ur hierarchies in the
   *  massless approximation. Default 0; NCDM returns 3*P; composites sum. */
  virtual double MasslessRelativisticRho(const double* /*pvecback*/) const {
    return 0.;
  }

  /** |w - 1/3|: how far this species is from ultra-relativistic, for the perturbations'
   *  initial time, which must come while every non-cold relic is still relativistic.
   *  Default 0 (no such constraint); NCDM and WZDR compute it; composites take the max
   *  over their children. Asked of every species, with or without NCDM in the run. */
  virtual double DeviationFromRadiation(const double* /*pvecback*/) const {
    return 0.;
  }

  /**
   * The free-streaming wavenumbers of this species, 1/lambda_fs in 1/Mpc, with lambda_fs the
   * comoving distance its particles have travelled since the big bang at their rms velocity:
   * one for a massive species that free-streams, none for the others. Below that k it clusters
   * like cold matter; above, its free streaming cuts off the matter source, which the
   * continuation past the last perturbation mode (AsymptoticExtrapolation) does not know about.
   * Read after the background is computed. Default: none. NCDM integrates sqrt(3 P/rho);
   * composites gather their children's.
   */
  virtual std::vector<double> FreeStreamingWavenumbers() const {
    return {};
  }

  /** Warn (stdout) if Halofit/HMcode are unreliable with this species. The mass
   *  threshold for NCDM is passed by the nonlinear module. Default no-op; NCDM
   *  compares its mass; IDM_DR_IDR warns about interacting dark matter; composites
   *  forward. */
  virtual void WarnIfNonlinearUnreliable(double /*m_ev_threshold*/) const {}

  /** Today's density fraction of the child called `name` of a composite, or nothing.
   *  Lets a caller ask for a sub-species (IDR inside IDM_DR_IDR) by the name it
   *  reports. Default: no children. */
  virtual std::optional<double> ChildOmega0(const std::string& /*name*/) const {
    return std::nullopt;
  }

  /** Earliest scale factor this species needs integration to start from.
   *  Default: returns a_proposed unchanged. NCDM species may pull it earlier. */
  virtual double BackgroundAIni(double a_proposed, double /*tol*/) const {
    return a_proposed;
  }

  /** Cached counterparts of ClustersAsMatter()/IsColdMatterSpecies(), valid after
   *  FinalizeMatterClassification(). The hot-path tally reads these. */
  bool ClustersAsMatterCached() const {
    return clusters_as_matter_;
  }
  bool IsColdCached() const {
    return is_cold_;
  }

  /** Stamp the cached classification from the (virtual) predicates. Called once by
   *  SpeciesCollection::freeze() after every species and its children are built.
   *  CompositeSpecies overrides to also recurse into children. */
  virtual void FinalizeMatterClassification() {
    clusters_as_matter_ = ClustersAsMatter();
    is_cold_            = IsColdMatterSpecies();
  }

  /**
   * True iff this species' clustering participates in the total matter tally
   * (delta_m / theta_m and the P_m(k) source). This is the axis-2 (perturbation)
   * counterpart to EnergyType, which only drives the axis-1 background rho_r/rho_m
   * split: a quintessence scalar field is EnergyType::Other (radiation-like early,
   * so the background needs its rho-3P split; dark energy once its pressure is
   * negative) yet does NOT cluster as matter, so it
   * must stay out of P_m(k). A member's contribution is computed generically (its
   * matter density is rho-3P and its density perturbation is delta_rho-3*delta_p),
   * so this predicate only governs membership, not the value. Default: cold matter
   * (energy_type==Matter).
   * Overrides: NCDM/DNCDM (warm matter) return true; composites scan children; a
   * clustering scalar-field dark-matter model would override to true.
   */
  virtual bool ClustersAsMatter() const {
    return energy_type_ == EnergyType::Matter;
  }

  /**
   * True iff this sector participates in the cold-matter tally (delta_cb,
   * theta_cb). Cold matter excludes NCDM/DNCDM (which are "warm" matter).
   * Default: energy_type_ == EnergyType::Matter. Overrides:
   * NCDMBaseSpecies returns false; composites scan children.
   */
  virtual bool IsColdMatterSpecies() const {
    return energy_type_ == EnergyType::Matter;
  }

  /**
   * True iff this species contributes WARM matter: it clusters in the total
   * matter tally (delta_m / P_m) but stays out of the cold tally (delta_cb /
   * P_cb). This is exactly the condition under which P_cb differs from P_m,
   * so it gates the _cb sources and spectra (has_source_delta_cb_,
   * has_pk_cb_). Default: derived from the two predicates above. Override:
   * composites scan children (their own two predicates OR over children, so
   * e.g. a cold parent + warm daughter composite would wrongly read as cold).
   */
  virtual bool HasWarmMatter() const {
    return ClustersAsMatter() && !IsColdMatterSpecies();
  }

  /**
   * Today's density fraction in components that neither cluster as matter nor are
   * radiation or dark energy: a quintessence-like field. HMcode 2020 integrates its
   * growth in a cosmology of matter, Lambda and a w0-wa fluid, and refuses these.
   * Default: GetOmega0() for an EnergyType::Other species that does not cluster as
   * matter, else 0. Override: composites sum over children.
   */
  virtual double NonClusteringOmega0() const {
    return ((energy_type_ == EnergyType::Other) && !ClustersAsMatter()) ? GetOmega0() : 0.;
  }

  /**
   * This species' density in cold matter: Rho for a cold species, else 0. Summed over
   * the species it is the rho_M of the growth factor, and without the baryons the dark
   * matter that annihilates or decays into the plasma. Override: composites sum over
   * children, so IDM_DR_IDR gives its dark matter and not its dark radiation.
   */
  virtual double ColdMatterRho(const double* pvecback) const {
    return IsColdMatterSpecies() ? Rho(pvecback) : 0.;
  }

  /**
   * Does this species present a momentum-resolved NCDM hierarchy to the module?
   * Gates the ncdm-shaped machinery (the fluid-approximation index, the ncdm initial
   * conditions, several radiation-streaming branches) through
   * SpeciesCollection::has_ncdm.
   *
   * A virtual rather than a dynamic_cast in the collection: the answer belongs to the
   * class that knows it, and a chain of downcasts silently omits whatever was added
   * last. (It no longer gates DeviationFromRadiation: the initial-time test asks every
   * species since Wess-Zumino dark radiation, which is not NCDM but leaves w = 1/3.)
   *
   * COMPOSITES ANSWER FOR THEMSELVES and deliberately do NOT scan children. A generic
   * "any child is NCDM" rule would also flip dcdm_wdm, whose daughter is an
   * NCDMBaseSpecies, changing a merged model's gating for reasons unrelated to it.
   */
  virtual bool HasNcdm() const {
    return false;
  }

  /**
   * The rate, in 1/Mpc of conformal time, at which this species makes the source
   * functions vary, or 0 for the default rates only.
   *
   * perturb_timesampling_for_sources samples the sources at the fastest of the
   * visibility, late-ISW and species rates, taking perturb_sampling_stepsize / rate
   * steps. A field that oscillates faster than aH makes the metric ring at its own
   * frequency; sampled at the default rates, that ringing aliases into the late ISW
   * (an oscillating Early Modified Gravity field put a factor 2.9 into TT at l = 30).
   * Report omega / pi for a field oscillating at omega: twenty samples per period
   * at the default step, which brings that TT back within 0.4% of the converged
   * spectrum (ten samples left 1.2%). Design:
   * docs/superpowers/specs/2026-09-24-scalar-tensor-gravity-design.md
   *
   * The rate is read where the sampling stands, so a feature narrower than the default step must
   * report a rate that already rises on its approach, not only inside it: the step before it is
   * otherwise taken at the default rate and jumps over it (SignSwitchingLambdaSpecies,
   * docs/superpowers/specs/2026-11-28-sign-switching-lambda-design.md).
   */
  virtual double SourceSamplingRate(const double* /*pvecback*/) const {
    return 0.;
  }

  /**
   * The largest step in ln a with which the background table resolves this species at the state
   * `pvecback`, or 0 if any step does. The table is uniform in ln a at back_integration_stepsize
   * and every later module splines it; a field that oscillates faster than a few rows per period
   * reaches the perturbations aliased (a quartic field at 6 rows per period put low-l TT 2% off,
   * 38x off at 3). After solving, BackgroundModule re-solves at the smallest step any species
   * asked for at any row, so a species that asks nothing leaves the table as it was.
   */
  virtual double BackgroundTableStep(const double* /*pvecback*/) const {
    return 0.;
  }

  /**
   * Values of ln a at which the integration of the perturbations stops and starts again, for a
   * feature of the equations that is over in a small part of an e-fold: a step can pass over it, and
   * the error estimate does not know (P(k) was up to 2.4% off for the sign-switching Lambda, #586).
   * Give several, no further apart than the feature is wide. The explicit evolvers may take just two
   * steps between two of them (ndf15 takes at least ten). Values outside the background table are
   * skipped.
   */
  virtual std::vector<double> PerturbationBreaks() const {
    return {};
  }

  /** The wavenumber in 1/Mpc at the centre of a narrow resonance of an oscillating field, which the
   *  perturbation module adds to the modes of the run, or 0 for none. Read once the background is
   *  computed. */
  virtual double ResonantWavenumber() const {
    return 0.;
  }

  /**
   * Highest multipole index this species' hierarchy will address in this mode,
   * or 0 if it carries none.
   *
   * Consumed by PerturbationsModule::perturb_workspace_init to size ppw->s_l,
   * which the free-streaming loops index up to s_l[l_max] (they read s_l[l+1]
   * for l < l_max). That sizing used to be
   * a hard-coded list of species KEYS, which silently missed the
   * DarkRadiationSpecies daughter inside a DNCDM composite -- keyed by its
   * instance name, not "DCDM_DR" -- so its hierarchy read past the end of s_l
   * (#421). A species answers for its own storage; a module cannot know.
   *
   * Over-reporting is safe (s_l is merely longer, and the unused entries are
   * never read); under-reporting is a heap overflow. When in doubt, report more.
   */
  virtual int MaxMultipole(const precision* /*ppr*/, PerturbMode /*mode*/) const {
    return 0;
  }

  /**
   * Whether this species' PERTURBATION sector is known to integrate efficiently
   * with an explicit evolver (rkdp45).
   *
   * Default false, deliberately: stiffness is parameter dependent, and an
   * explicit method degrades without bound on a stiff sector rather than merely
   * getting slower. A species opts in only after its perturbation equations have
   * been benchmarked against ndf15 over the parameter range it supports.
   *
   * Consumed by InputModule::SelectPerturbationEvolver(), which upgrades the
   * default perturbations evolver from ndf15 to rkdp45 only when EVERY species
   * present opts in (and nothing else in the run adds stiffness). An explicit
   * `evolver` / `evolver_perturbations` in the input always wins.
   *
   * NOTE for subclass authors: this is inherited like any virtual. If you derive
   * from a species that opts in and your sector adds stiffness -- an interaction
   * rate, a decay channel, a collision term -- override it back to false.
   */
  virtual bool SupportsExplicitPerturbationEvolver() const {
    return false;
  }

  /**
   * Does this species carry a stiff Jacobian DIAGONAL that it reports through
   * PerturbDerivsDiagonal, so the exponential evolver (`etd`) integrates that
   * stiffness EXACTLY rather than resolving it?
   *
   * This is deliberately independent of SupportsExplicitPerturbationEvolver().
   * A species can be unsafe under a plain explicit method and still be best
   * served by etd, which is the self-interacting-neutrino case: its collision
   * term is a pure relaxation -alpha_l * taudot * Psi_l reaching 1e7 * aH, so
   * rkdp45 and tsit5 do not complete at ANY tolerance (measured: >380x, and
   * loosening the tolerance 30x changes nothing because the limit is stability,
   * not accuracy), while etd is 1.8-2.5x FASTER than ndf15.
   *
   * Answering true is a claim that the diagonal is both reported and correct.
   * Pin it against finite differences of PerturbDerivs before setting it -- a
   * wrong diagonal costs efficiency and conditioning silently rather than
   * producing a visibly wrong answer.
   */
  virtual bool PrefersExponentialPerturbationEvolver() const {
    return false;
  }

  /**
   * Is this species well-conditioned under `etd`? A species is, if either it is
   * safe under any explicit method, or its stiffness is the diagonal etd
   * integrates exactly.
   *
   * Separate from the two above because a COMPOSITE cannot answer it by
   * combining their answers: a composite that merely reports "some child prefers
   * etd" and "not every child is explicit-safe" would hide a child that is
   * neither. CompositeSpecies therefore overrides this to scan its children,
   * exactly as it does for the explicit gate.
   */
  virtual bool SupportsExponentialPerturbationEvolver() const {
    return SupportsExplicitPerturbationEvolver() || PrefersExponentialPerturbationEvolver();
  }

 protected:
  BaseSpecies(std::string name, EnergyType energy_type)
      : name_(std::move(name)), energy_type_(energy_type) {}

  /**
   * Universal fluid-like gauge shift: delta += (ρ̇/ρ)·alpha ; theta += k²·alpha
   * (shear, l3 and higher moments are gauge-invariant). Fluid-like species call
   * this from PerturbSynchronousToNewtonian, supplying their own delta/theta slots.
   */
  void ApplyFluidLikeNewtonianShift(double* y,
                                    int idx_delta,
                                    int idx_theta,
                                    const double* pvecback,
                                    const PerturbIcContext& ctx) const {
    if (idx_delta >= 0) {
      y[idx_delta] += RhoPrimeOverRho(pvecback, ctx.a_prime_over_a) * ctx.alpha;
    }
    if (idx_theta >= 0) {
      y[idx_theta] += ctx.k * ctx.k * ctx.alpha;
    }
  }

  /** The same shift for the delta and theta of a k_output_values table, which are printed in the
   *  Newtonian gauge: with the alpha of the metric at this time, and nothing if the run is in the
   *  Newtonian gauge already. */
  void ToNewtonianGauge(double& delta,
                        double& theta,
                        const PerturbationsModule& mod,
                        const perturb_workspace* ppw) const;

  /** The columns d_<label> and t_<label> of a class_format transfer table, each if its section is
   *  asked for and its source was computed (index_tp >= 0). */
  static void AddDeltaThetaColumns(OutputTable& row,
                                   const double* tk,
                                   file_format fmt,
                                   TransferColumnSection section,
                                   int index_tp_delta,
                                   int index_tp_theta,
                                   const std::string& label);

  std::string name_;
  EnergyType energy_type_;

  // Cached matter-tally classification, stamped once by FinalizeMatterClassification()
  // (driven by SpeciesCollection::freeze(); composites recurse into children). Read on
  // the stress-energy hot path, so it must be a plain member, not a per-step virtual.
  bool clusters_as_matter_ = false;
  bool is_cold_            = false;
  bool delegates_tally_    = false;  // true for composites (set in CompositeSpecies ctor)

  // Set by SpeciesCollection::freeze(); indexes ppw->pv->species_layouts and
  // ppw->species_scratch for species reached through the collection.
  std::size_t collection_index_ = SIZE_MAX;

  // Whose approximation slots this species reads, and from which of them (ReadApproximationsFrom):
  // its own from the first, unless it is a child of a composite that owns them.
  const BaseSpecies* approx_owner_ = this;
  int approx_first_slot_           = 0;

  // Set by RegisterBackgroundIndices(); -1 means "not registered / species absent"
  int index_bg_rho_ = -1;
  int index_bg_p_   = -1;  // only set by species that store p separately (e.g. NCDM)

  friend class SpeciesCollection;
};

// ── Background budget printout (background_verbose > 1) ───────────────────────
// Coarse presentation buckets for background_output_budget(). Distinct from
// EnergyType because NCDM-family species are EnergyType::Other yet warrant their
// own section, and composites (also EnergyType::Other) split across buckets by
// child.
enum class BudgetBucket { Radiation, NonRelativistic, Ncdm, Other };

// One printed budget line: a (sub-)species' today density fraction and its bucket.
struct BudgetLine {
  std::string label;
  double omega;
  BudgetBucket bucket;
};

// Classify a species into a budget bucket. NCDM-family -> Ncdm; otherwise
// mapped from energy_type(). Defined in base_species.cpp.
BudgetBucket BudgetBucketOf(const BaseSpecies& s);
