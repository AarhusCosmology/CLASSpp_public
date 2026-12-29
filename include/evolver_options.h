#ifndef CLASS_EVOLVER_OPTIONS_H
#define CLASS_EVOLVER_OPTIONS_H

/** @file evolver_options.h The one place the shared evolver interface is defined.
 *
 *  Design: docs/superpowers/specs/2026-09-06-evolver-options-design.md
 *
 *  Every evolver takes (derivs, range, state, workspace, options). Everything
 *  else lives here, so adding a knob touches this file and the evolvers that
 *  honour it, rather than every call site.
 *
 *  The rule that makes this more than tidying: **an option an evolver does not
 *  consume is an ERROR, not an ignore.** Each evolver-specific field therefore
 *  has an "unset" state distinguishable from any value a caller would pass on
 *  purpose, and each evolver declares what it honours through
 *  EvolverOptionsCheck. Silently ignoring a knob is the failure #395 punished.
 */

#include <initializer_list>
#include <optional>

#include "evolver_erk.h"  // ErkControllerConfig
#include "function_ref.h"

/* Callback shapes, each spelled once. A callback carries its own context -- a
   lambda capturing the module and its workspace -- so none of them takes a
   void*; see function_ref.h. Derivs, Print and Diagonal share one type, so the
   names are for the reader: the compiler cannot catch a transposition of those
   three. */
using EvolverDerivs   = FunctionRef<void(double x, double* y, double* dy)>;
using EvolverOutput   = FunctionRef<void(double x, double* y, double* dy, int index_x)>;
using EvolverPrint    = FunctionRef<void(double x, double* y, double* dy)>;
using EvolverDiagonal = FunctionRef<void(double x, double* y, double* diag)>;
/** The integration ends where this function falls to zero. y and dy are the state and its
 *  derivative at x, and derivs was called there last. */
using EvolverEvent = FunctionRef<double(double x, double* y, double* dy)>;
/** The dense Jacobian of derivs at (x, y), whose right-hand side is dy:
 *  jac[i * y_size + j] = d dy_i / d y_j, row-major. */
using EvolverJacobian = FunctionRef<void(double x, double* y, double* dy, double* jac)>;

/** Step statistics, filled when a caller asks for them.
 *
 *  ndf15 has collected exactly these six counters into a local array and thrown
 *  them away since it was written; this is how they get out. Not thread-shared:
 *  one EvolverStats belongs to one evolver call. */
/** The value every evolver used to hardwire. Also the sentinel for "unset":
 *  abstol is feature-gated like the rest, so it needs a distinguishable default. */
inline constexpr double kEvolverDefaultAbsTol = 1.0e-15;

struct EvolverStats {
  /* Filled by every evolver. */
  long long steps_accepted     = 0;
  long long steps_rejected     = 0;
  long long derivs_evaluations = 0;

  /* Implicit methods only; left at zero by the explicit ones. */
  long long jacobians         = 0;
  long long lu_decompositions = 0;
  long long linear_solves     = 0;

  /* Evolvers with a continuous extension only; left at zero by the others.
     `dense` counts output points served by interpolation, `exact` those that
     landed on a step end. */
  long long dense_points = 0;
  long long exact_points = 0;

  /** Accumulate another run's counters, for a caller summing many calls. */
  void Add(const EvolverStats& other) {
    steps_accepted     += other.steps_accepted;
    steps_rejected     += other.steps_rejected;
    derivs_evaluations += other.derivs_evaluations;
    jacobians          += other.jacobians;
    lu_decompositions  += other.lu_decompositions;
    linear_solves      += other.linear_solves;
    dense_points       += other.dense_points;
    exact_points       += other.exact_points;
  }
};

/** Optional features. An evolver names the ones it honours; anything else that
 *  is set makes the call fail rather than quietly doing nothing. */
enum class EvolverFeature {
  Diagonal,      /**< derivs_diagonal */
  MaxOrder,      /**< max_order */
  ErkController, /**< erk */
  AbsTol,        /**< abstol (non-default) */
  Stats,         /**< stats */
  Histograms,    /**< histograms */
  Jacobian,      /**< jacobian */
  ExactSamples,  /**< exact_sample_every */
  ErrorNorm,     /**< error_norm */
  StopAt,        /**< stop_at */
  MaxStep,       /**< max_step */
};

struct EvolverOptions {
  /* ---- honoured by every evolver ---------------------------------------- */

  /** Relative tolerance on the local error. */
  double rtol = 1.0e-6;

  /** Where a variable stops being judged in relative terms: the error weight of ndf15 and
   *  radau5 is max(|y|, abstol), that of etd and the explicit Runge-Kutta evolvers
   *  max(|y|, abstol / rtol). Where the step that this takes is below the resolution of x, ndf15
   *  accepts an absolute error of kEvolverDefaultAbsTol for the variables concerned. */
  double abstol = kEvolverDefaultAbsTol;

  /* ---- dense output, honoured by every evolver --------------------------- */

  /** Ascending grid at which `output` is called. REQUIRED, non-null, and at
   *  least two points: ndf15 dereferences it before its first step, so a null is
   *  a crash rather than "no dense output". Pass the two endpoints if no dense
   *  output is wanted.
   *
   *  At least one point must lie at or beyond x_ini. Every evolver opens with
   *  `while (x_sampling[i] < x_ini) ++i` and no bound check, so a grid entirely
   *  below the start walks off the end of the array. */
  const double* x_sampling = nullptr;
  int x_sampling_size      = 0;

  /** Per-variable flag, one per equation: is this component needed by `output`?
   *  REQUIRED and non-null, like x_sampling: the explicit evolvers index it
   *  without checking (evolver_erk_impl.h), so a null is a crash rather than a
   *  useful "all of them" default. Pass an all-ones array to mean all. */
  const int* used_in_output = nullptr;

  /** Called at each x_sampling point. REQUIRED, and checked: x_sampling is
   *  required, so there is always at least one call. Optional only because a
   *  FunctionRef cannot be null and the struct is filled in after construction.
   *  Pass a no-op if the samples are not wanted. */
  std::optional<EvolverOutput> output;
  std::optional<EvolverPrint> print_variables;

  /* ---- evolver-specific; unset at the default, validated ----------------- */

  /** Analytic Jacobian diagonal. Consumed by etd, which exponentiates it. */
  std::optional<EvolverDiagonal> derivs_diagonal;

  /** The full analytic Jacobian. Consumed by radau5 and ndf15, which otherwise difference
   *  derivs neq times per Jacobian (NumericalJacobian). For a system of a few hundred
   *  equations whose right-hand side is an integral over all of them, that is most of
   *  the cost: in FortEPiaNO's low-reheating run 27,600 of 28,900 right-hand sides were
   *  for Jacobians (fortepiano-opt report, 17 December 2026). */
  std::optional<EvolverJacobian> jacobian;

  /** m > 0: no step passes an x_sampling point whose position in the grid (counted from 1)
   *  is a multiple of m, so that these points are the ends of steps and the others are
   *  interpolated within at most m sampling intervals. Consumed by radau5. Its dense output
   *  is the cubic through the stages, of order 3, which the error control, acting on the
   *  step's order-5 end values, does not cover: where a step spans many samples the
   *  interpolated ones can be off by more than the tolerance (fortepiano-opt's lopt_out_steps,
   *  by Steen Hannestad, 18 December 2026). 0: the steps follow the error control alone. */
  int exact_sample_every = 0;

  /** The norm of the weighted local error. Consumed by radau5 and by ndf15, there also for Newton's
   *  iterations; unset, it is max_norm. In
   *  rms_norm the error of a few components may exceed rtol by up to sqrt(y_size), which suits
   *  a large system whose results are sums over many components while a few of them oscillate:
   *  in the max norm those few set the step. In the neutrino density matrices after a reheating
   *  to 1 MeV, with the inverted ordering, an MSW resonance made the flavour coherences of a
   *  few momenta oscillate, and radau5 took 9494 steps in the max norm and 609 in the RMS norm,
   *  for the same N_eff to 1e-7 (2026-12-19). The explicit Runge-Kutta evolvers take their norm
   *  from erk (ErkControllerConfig::norm). */
  std::optional<EvolverErrorNorm> error_norm;

  /** Maximum BDF order for ndf15. 0 means the evolver's own default (5).
   *  Spelled 0-means-default rather than defaulting to 5 so that "the caller
   *  asked for 5" is distinguishable from "the caller said nothing". */
  int max_order = 0;

  /** Step-controller settings for the explicit Runge-Kutta evolvers. Unset
   *  means their defaults. This used to be process-wide state that three
   *  modules each had to remember to establish before evolving. */
  std::optional<ErkControllerConfig> erk;

  /** The end of the integration when it is a condition on the state rather than a value of x:
   *  the first zero of this function, which has to be positive before it. It is looked for at the
   *  end of each step. The step that passes the zero is repeated with a shorter length, which
   *  Brent's method finds, so that y ends on the zero to the accuracy of the steps, not of the
   *  dense output. Two zeros within one step go unnoticed (see max_step). x_end is then only
   *  the farthest point: the caller checks whether the condition was met. Consumed by the
   *  explicit Runge-Kutta evolvers. */
  std::optional<EvolverEvent> stop_at;

  /** The longest step, or 0 for no limit: for a right-hand side that is not defined far beyond
   *  stop_at, or a stop_at that varies faster than the state. Consumed by the explicit
   *  Runge-Kutta evolvers. */
  double max_step = 0.;

  /** Where to write step statistics, or null for none.
   *
   *  Null is how collection is turned OFF -- there is no separate enable flag,
   *  and no process-wide one. Because the counters are per call they need no
   *  synchronisation, so unlike the relaxed atomics they replace they are cheap
   *  enough to leave on while timing. */
  EvolverStats* stats = nullptr;

  /** Where to write step-acceptance histograms, or null for none.
   *
   *  Separate from `stats` because, unlike the counters, these are NOT free:
   *  each step costs a log10 to find its bin. Explicit Runge-Kutta only. */
  ErkHistograms* histograms = nullptr;
};

/** Reject options the named evolver does not honour, and check the ones every
 *  evolver requires. Throws (severe: these are run-configuration choices a
 *  sampler never varies). */
void EvolverOptionsCheck(const EvolverOptions& options,
                         const char* evolver_name,
                         double x_ini,
                         std::initializer_list<EvolverFeature> honoured);

using Evolver = void (*)(EvolverDerivs derivs,
                         double x_ini,
                         double x_end,
                         double* y,
                         int y_size,
                         const EvolverOptions& options);

/** Dormand-Prince 5(4) and Tsitouras 5(4), adaptive; see evolver_erk.h. */
void evolver_rkdp45(EvolverDerivs derivs,
                    double x_ini,
                    double x_end,
                    double* y,
                    int y_size,
                    const EvolverOptions& options);
void evolver_tsit5(EvolverDerivs derivs,
                   double x_ini,
                   double x_end,
                   double* y,
                   int y_size,
                   const EvolverOptions& options);

enum class evolver_type;  // precision.h

/** The evolver `type` names, with the options only that evolver consumes filled in:
 *  the controller `erk` for the explicit pairs, `diagonal` for etd (when not null). */
Evolver SelectEvolver(evolver_type type,
                      EvolverOptions& options,
                      const ErkControllerConfig& erk,
                      const EvolverDiagonal* diagonal);

#endif  // CLASS_EVOLVER_OPTIONS_H
