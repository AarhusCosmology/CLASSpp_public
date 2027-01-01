#ifndef __EVOERKIMPL__
#define __EVOERKIMPL__

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <utility>
#include <vector>

#include "common.h"  // class_test, class_stop
#include "evolver_erk.h"
#include "evolver_options.h"
#include "fzero_brent.h"
#include "nonfinite.h"

namespace erk_detail {
/** Coefficient number index of a tableau row times value; a zero coefficient drops out at compile
 *  time, also without -ffast-math. */
template <const double* kCoefficients, int index>
inline double Term(double value) {
  if constexpr (kCoefficients[index] == 0.) {
    return 0.;
  }
  else {
    return kCoefficients[index] * value;
  }
}

/** out = y + h sum_j a_j k_j over the j given, with a_j = kCoefficients[offset + j]: one pass over
 *  the state for the whole sum, rather than one per j. */
template <const double* kCoefficients, int offset, int... j>
inline void Combine(std::integer_sequence<int, j...> /*unused*/,
                    const double* y,
                    double h,
                    const double* const* k,
                    int neq,
                    double* __restrict out) {
  const double* const rows[] = {k[j]...};
  for (int n = 0; n < neq; n++) {
    out[n] = y[n] + h * (0. + ... + Term<kCoefficients, offset + j>(rows[j][n]));
  }
}

/** err = h sum_j e_j k_j, and the largest |err| / max(threshold, |y|). */
template <const double* kCoefficients, int... j>
inline double ErrorNorm(std::integer_sequence<int, j...> /*unused*/,
                        const double* y,
                        double h,
                        double threshold,
                        const double* const* k,
                        int neq,
                        double* __restrict err) {
  const double* const rows[] = {k[j]...};
  double errmax              = 0.;
  for (int n = 0; n < neq; n++) {
    err[n] = h * (0. + ... + Term<kCoefficients, j>(rows[j][n]));
    errmax = std::max(errmax, fabs(err[n]) / std::max(threshold, fabs(y[n])));
  }
  return errmax;
}

/** Stages 1 .. s-1: state at the stage, then its derivative. The state of the last stage of an
 *  FSAL pair is the solution at the end of the step, so it goes straight to ynew. */
template <class Tab, int... i>
inline void Stages(std::integer_sequence<int, i...> /*unused*/,
                   const EvolverDerivs& derivs,
                   double t,
                   const double* y,
                   double h,
                   double* const* k,
                   int neq,
                   double* ytemp,
                   double* ynew) {
  (
      [&] {
        // Tab::kStages, not a constant of Stages: MSVC cannot use one of those as an argument here.
        constexpr int stage = i + 1;
        constexpr int row   = stage * Tab::kStages;
        double* state       = (Tab::kFsal && stage == Tab::kStages - 1) ? ynew : ytemp;
        Combine<Tab::A, row>(std::make_integer_sequence<int, stage>{}, y, h, k, neq, state);
        derivs(t + Tab::c[stage] * h, state, k[stage]);
      }(),
      ...);
}
}  // namespace erk_detail

/**
 * The one driver behind every embedded explicit RK evolver in CLASS.
 *
 * This is an IMPLEMENTATION header, included by the thin per-method
 * wrappers in evolver_erk.cpp and by the unit test. It is a
 * template rather than an ordinary function so each tableau's coefficients stay
 * compile-time constants inside the stage loops -- see the note in
 * evolver_erk.h on why that is load-bearing rather than cosmetic.
 */
template <class Tab>
void evolver_erk_run(EvolverDerivs derivs,
                     double x_ini,
                     double x_end,
                     double* y,
                     int y_size,
                     const EvolverOptions& options) {
  const double tolerance      = options.rtol;
  const int* used_in_output   = options.used_in_output;
  const double* x_sampling    = options.x_sampling;
  const int x_size            = options.x_sampling_size;
  const EvolverOutput output  = options.output.value();
  const auto& print_variables = options.print_variables;

  /* Step-controller settings travel per call. They used to live in process-wide
     state because the old evolver signature had nowhere to put them, which meant
     three modules each re-establishing them before evolving, and a fourth that
     forgot would silently inherit another cosmology's controller. */
  const ErkControllerConfig cfg = options.erk.value_or(ErkControllerConfig{});

  /* Every step-size rule below reads cfg.safety and cfg.fac_min, including the
     `legacy` ones, which used to hard-code 0.8 and 0.1. At the defaults those ARE
     0.8 and 0.1, so `legacy` is unchanged; the point is that a knob the input
     documents as the safety factor should not be silently ignored by the shipped
     controller. */

  /* Contract: x_sampling is a non-null array of
     output points, and tolerance > 0 (threshold below divides by it). */
  class_test(x_sampling == nullptr, "%s requires a non-null x_sampling array", Tab::kName);
  class_test(tolerance <= 0., "%s requires tolerance > 0 (got %e)", Tab::kName, tolerance);

  /* Counters are local to this call, so they need no synchronisation -- the
     relaxed atomics they replace cost a handful of operations per STEP, which
     was enough that the profiling binary had an environment variable to switch
     them off before timing. Null means "not collecting". */
  EvolverStats counters;
  ErkHistograms* const histograms = options.histograms;

  const int neq          = y_size;
  const double rtol      = tolerance;
  const double abstol    = options.abstol;
  const double threshold = abstol / rtol;
  const double pow_grow  = 1.0 / Tab::kOrder;
  constexpr int s        = Tab::kStages;
  constexpr int deg      = Tab::kDenseDeg;

  /* The derivative at the right end of an accepted step. FSAL pairs already have
     it as the last stage; otherwise it costs one extra evaluation, which also
     supplies the next step's k0. */
  constexpr int idx_end = Tab::kFsal ? (s - 1) : s;
  constexpr int k_rows  = Tab::kFsal ? s : (s + 1);

  std::vector<double> ytemp(neq);
  std::vector<double> err(neq);
  std::vector<double> yinterp(neq);
  std::vector<double> dyinterp(neq);
  double bi_vec_y[s];
  double bi_vec_dy[s];
  double thpow[deg + 1];

  /* The state at the two ends of the step and its derivatives at the stages. An accepted step
     swaps these pointers; nothing is copied. The quintic Hermite interpolant also needs the value
     and the derivative at the end of the step before this one: y_prev and f_prev. */
  const bool want_hermite = (cfg.interpolant == ErkInterpolant::hermite3);
  std::vector<double> storage(static_cast<size_t>(k_rows + 4) * neq);
  double* k[k_rows];
  for (int i = 0; i < k_rows; i++) {
    k[i] = storage.data() + static_cast<size_t>(i) * neq;
  }
  double* ycur   = storage.data() + static_cast<size_t>(k_rows) * neq;
  double* ynew   = ycur + neq;
  double* y_prev = ynew + neq;
  double* f_prev = y_prev + neq;
  double t_prev  = 0.0;
  bool have_prev = false;
  std::ranges::copy_n(y, neq, ycur);

  double t = x_ini;

  /* initialise k0 = f(t, y) */
  derivs(t, ycur, k[0]);
  ++counters.derivs_evaluations;

  /* the value of stop_at at t; positive until the end */
  double event = options.stop_at.has_value() ? (*options.stop_at)(t, ycur, k[0]) : 1.;
  if (event <= 0.) {
    if (options.stats != nullptr) {
      *options.stats = counters;
    }
    return;
  }

  const double hmax = fabs(x_end - x_ini) / 10.0;
  double absh;
  if (x_size > 1) {
    absh = std::min(hmax, fabs(x_sampling[1] - x_sampling[0]));
  }
  else {
    absh = hmax;
  }
  if (absh == 0.0) {
    absh = hmax;
  }

  /* initial step from derivative scale */
  double rh = 0.0;
  for (int n = 0; n < neq; n++) {
    double maxtmp = std::max(fabs(ycur[n]), threshold);
    rh            = std::max(rh, fabs(k[0][n]) / maxtmp);
  }
  rh /= cfg.safety * pow(rtol, pow_grow);
  if (absh * rh > 1.0) {
    absh = 1.0 / rh;
  }

  const int tdir = (x_end > x_ini) ? 1 : -1;
  double hnew    = absh * tdir;
  bool nofailed  = true;

  /* PI memory: the previous ACCEPTED step's error ratio. Hairer's DOPRI5 seeds
     this at 1e-4 so the first steps are not throttled by an absent history. */
  double ratio_old      = 1e-4;
  const double alpha_pi = pow_grow - 0.75 * cfg.pi_beta;

  int idx = 0;
  if ((t - x_end) * tdir < 0.0) {
    for (idx = 0; (idx < x_size) && ((x_sampling[idx] - t) * tdir < 0.0); idx++) {
      ;
    }
  }

  const bool step_to_output = (cfg.output_stepping == ErkOutputStepping::exact);

  /* One step of length h from (t, ycur), whose derivative is k[0], to ynew. Tab::kStages, not s:
     MSVC takes no local constant as a template argument inside a lambda. */
  auto advance = [&](double h) {
    erk_detail::Stages<Tab>(std::make_integer_sequence<int, Tab::kStages - 1>{},
                            derivs,
                            t,
                            ycur,
                            h,
                            k,
                            neq,
                            ytemp.data(),
                            ynew);
    counters.derivs_evaluations += Tab::kStages - 1;
    if constexpr (!Tab::kFsal) {
      erk_detail::Combine<Tab::b, 0>(std::make_integer_sequence<int, Tab::kStages>{},
                                     ycur,
                                     h,
                                     k,
                                     neq,
                                     ynew);
    }
  };
  /* ... and its derivative there, which an FSAL pair already has */
  auto evaluate_end = [&](double h) {
    if constexpr (!Tab::kFsal) {
      derivs(t + h, ynew, k[idx_end]);
      ++counters.derivs_evaluations;
    }
  };

  bool stopped = false;
  while (!stopped && (t - x_end) * tdir < 0.0) {
    double h = hnew;
    if (options.max_step > 0. && fabs(h) > options.max_step) {
      h = tdir * options.max_step;
    }
    const double hmin = 100.0 * DBL_MIN * fabs(t);
    class_test(fabs(h) < hmin,
               "%s: step size %e fell below minimum %e at x=%e",
               Tab::kName,
               fabs(h),
               hmin,
               t);
    if (fabs(h) > 0.9 * fabs(x_end - t)) {
      h = x_end - t;
    }

    /* In `exact` output stepping the step is truncated so it ends on the next
       sampling point. `clamped` records that the length was imposed rather than
       chosen: the controller must then NOT read its own proposal back from this
       step, because a truncated step has a smaller error for reasons that say
       nothing about how large the next step may be. */
    bool clamped     = false;
    double t_clamped = 0.0;
    if (step_to_output && idx < x_size) {
      const double dt_out = (x_sampling[idx] - t) * tdir;
      /* `<=` and not `<`: when the step already ends on the point, t + h still
         only lands within a rounding of it, which is enough to miss the equality
         test at emission and push an exactly-known state through the interpolant. */
      if (dt_out > 0.0 && dt_out <= fabs(h)) {
        h         = tdir * dt_out;
        clamped   = true;
        t_clamped = x_sampling[idx];
      }
    }

    /* stage 0 is k[0], known from the step before */
    advance(h);
    const double errmax = erk_detail::ErrorNorm<Tab::e>(std::make_integer_sequence<int, s>{},
                                                        ynew,
                                                        h,
                                                        threshold,
                                                        k,
                                                        neq,
                                                        err.data());

    /* `errmax` stays the quantity reported in diagnostics; `errnorm` is what the
       controller acts on. They coincide unless the RMS norm is selected, which
       is a second reduction rather than a modification of the first so that the
       max-norm path keeps its exact historical arithmetic. */
    double errnorm = errmax;
    if (cfg.norm == EvolverErrorNorm::rms_norm) {
      double acc = 0.0;
      for (int n = 0; n < neq; n++) {
        const double e_n  = err[n] / std::max(threshold, fabs(ynew[n]));
        acc              += e_n * e_n;
      }
      errnorm = sqrt(acc / neq);
    }

    /* A non-finite state must ABORT, not be handed back to the step controller. The test is on
       the vectors and not on errmax, because the reduction cannot carry a NaN out:
       `errtemp > errmax` is FALSE for NaN, so a NaN component leaves errmax at 0 and
       the step is ACCEPTED -- h then grows and the run completes, silently, with a
       poisoned state. Inf behaves differently (inf > x is true), which is why the
       observed decaying-NCDM failure hung on rejection instead of returning garbage.
       Both modes have to be caught, so the test is per component.

       On the Inf path the run does not stop, it GRINDS: errmax > rtol is taken, the
       step is rejected, h shrinks, and the only exit is class_test(fabs(h) < hmin)
       with hmin = 100*DBL_MIN*|x|. h converges ONTO that value without going below
       it, so the guard never fires. Measured on the decaying-NCDM sector at Gamma=1e8
       (dr_N_q=30, k=0.5): NaN at x=523.76, then h pinned at 1.1654e-303 with 99.4% of
       steps rejected, repeating identically -- two multi-hour runs burned on what
       should have been an immediate error.

       FirstNonFinite is a bit test rather than std::isnan because classpp is built with
       -ffast-math, under which std::isnan may be folded to false (see nonfinite.h). */
    const int bad_y   = FirstNonFinite(ynew, neq);
    const int bad_err = FirstNonFinite(err.data(), neq);
    if (bad_y >= 0 || bad_err >= 0) {
      const int kbad = (bad_y >= 0) ? bad_y : bad_err;
      class_stop(
          "%s: non-finite state at x=%e (h=%e, errmax=%e): y[%d]=%e, err[%d]=%e. The "
          "integration cannot recover -- rejecting and shrinking h only converges onto the "
          "step-size floor. Something upstream produced NaN/Inf.",
          Tab::kName,
          t,
          h,
          errmax,
          kbad,
          ynew[kbad],
          kbad,
          err[kbad]);
    }

    if (errnorm > rtol) {
      erk_detail::Record(&counters.steps_rejected, histograms, false, t, errnorm / rtol);
      if (cfg.kind == ErkControllerKind::legacy) {
        /* Standard ode45 control: first failure shrinks by the error-proportional
           factor and marks nofailed; consecutive failures halve. (This corrects a
           transcription bug in the PhD2024-EBH branch where nofailed was never
           set, making the halving path dead code.) */
        if (nofailed) {
          nofailed = false;
          hnew = tdir * std::max(hmin,
                                 fabs(h) * std::max(cfg.fac_min,
                                                    cfg.safety * pow(rtol / errnorm, pow_grow)));
        }
        else {
          hnew = tdir * std::max(hmin, 0.5 * fabs(h));
        }
      }
      else {
        double fac = cfg.safety * pow(rtol / errnorm, pow_grow);
        fac        = std::max(cfg.fac_min, std::min(fac, 1.0));
        if (!nofailed) {
          fac = std::min(fac, 0.5); /* repeated failures: force a real cut */
        }
        nofailed = false;
        hnew     = tdir * std::max(hmin, fabs(h) * fac);
      }
      continue;
    }

    /* step accepted */
    erk_detail::Record(&counters.steps_accepted, histograms, true, t, errnorm / rtol);

    evaluate_end(h);

    if (options.stop_at.has_value()) {
      const double event_new = (*options.stop_at)(t + h, ynew, k[idx_end]);
      if (event_new <= 0.) {
        auto event_after = [&](double length) {
          advance(length);
          evaluate_end(length);
          return (*options.stop_at)(t + length, ynew, k[idx_end]);
        };
        int evaluations = 0;
        h = fzero_Brent(event_after, 0., event, h, event_new, 0., 1e-12 * fabs(h), &evaluations);
        event_after(h);
        clamped = false;
        stopped = true;
      }
      event = event_new;
    }

    if (print_variables.has_value()) {
      (*print_variables)(t + h, ynew, k[idx_end]);
    }

    if (clamped) {
      /* keep the controller's own proposal; this step's length was imposed */
      hnew = tdir * std::max(hmin, fabs(hnew));
    }
    else if (cfg.kind == ErkControllerKind::legacy) {
      hnew = tdir *
             std::max(hmin,
                      fabs(h) * std::max(cfg.fac_min, cfg.safety * pow(rtol / errnorm, pow_grow)));
    }
    else {
      const double ratio = errnorm / rtol;
      double fac;
      if (cfg.kind == ErkControllerKind::pi && ratio > 0.0) {
        fac = cfg.safety * pow(ratio, -alpha_pi) * pow(ratio_old, cfg.pi_beta);
      }
      else {
        fac = cfg.safety * pow(rtol / errnorm, pow_grow);
      }
      fac = std::max(cfg.fac_min, std::min(fac, cfg.fac_max));
      /* Never grow immediately after a rejection: the step that just failed is
         evidence that the local scale shrank. Measured on LCDM + Mnu this is
         worth little on its own -- with the growth cap it moves the rejection
         rate only from 13.3% to 12.1% -- so it is the PI memory term above, not
         this, that takes rejections down to ~6%. */
      if (!nofailed) {
        fac = std::min(fac, 1.0);
      }
      hnew      = tdir * std::max(hmin, fabs(h) * fac);
      ratio_old = std::max(ratio, 1e-4);
    }
    nofailed = true;
    /* A truncated step ends ON the sampling point by construction. Recomputing
       t + h instead would land within a rounding of it, which is enough to miss
       the equality test below and send an exactly-known state through the
       interpolant. */
    const double tnew = clamped ? t_clamped : (t + h);

    /* emit output at all sampling points within (t, tnew] */
    for (; (idx < x_size) && ((tnew - x_sampling[idx]) * tdir >= 0.0); idx++) {
      if (tnew == x_sampling[idx]) {
        ++counters.exact_points;
        output(tnew, ynew, k[idx_end], idx);
      }
      else {
        ++counters.dense_points;
        const double ti   = x_sampling[idx];
        bool interpolated = false;
        if (want_hermite && have_prev) {
          /* Quintic Hermite through (t_prev, t, tnew), value and derivative at
             each. The six basis functions depend only on the node positions and
             on ti, so they are built once and then applied to every component --
             the same cost per component as the tableau extension it replaces.

             h_i(x)    = [1 - 2 (x - x_i) L_i'(x_i)] L_i(x)^2
             hbar_i(x) = (x - x_i) L_i(x)^2
             with L_i the Lagrange basis of the three nodes. */
          const double x0  = t_prev;
          const double x1  = t;
          const double x2  = tnew;
          const double d01 = x0 - x1;
          const double d02 = x0 - x2;
          const double d12 = x1 - x2;
          /* Coincident nodes would make this singular; they cannot occur (each
             node is a strictly later accepted step end) but a zero-length step
             would, so fall back rather than divide by it. */
          if (d01 != 0.0 && d02 != 0.0 && d12 != 0.0) {
            interpolated    = true;
            const double u0 = ti - x0;
            const double u1 = ti - x1;
            const double u2 = ti - x2;
            const double L0 = (u1 * u2) / (d01 * d02);
            const double L1 = (u0 * u2) / (-d01 * d12);
            const double L2 = (u0 * u1) / (d02 * d12);
            /* L_i'(x_i) = sum_{j != i} 1/(x_i - x_j) */
            const double Lp0 = 1.0 / d01 + 1.0 / d02;
            const double Lp1 = -1.0 / d01 + 1.0 / d12;
            const double Lp2 = -1.0 / d02 - 1.0 / d12;
            /* derivative of L_i at ti, for the interpolant's own derivative */
            const double dL0 = (u1 + u2) / (d01 * d02);
            const double dL1 = (u0 + u2) / (-d01 * d12);
            const double dL2 = (u0 + u1) / (d02 * d12);

            const double L0s = L0 * L0;
            const double L1s = L1 * L1;
            const double L2s = L2 * L2;
            const double w0  = (1.0 - 2.0 * u0 * Lp0) * L0s;
            const double w1  = (1.0 - 2.0 * u1 * Lp1) * L1s;
            const double w2  = (1.0 - 2.0 * u2 * Lp2) * L2s;
            const double v0  = u0 * L0s;
            const double v1  = u1 * L1s;
            const double v2  = u2 * L2s;
            const double dw0 = -2.0 * Lp0 * L0s + (1.0 - 2.0 * u0 * Lp0) * 2.0 * L0 * dL0;
            const double dw1 = -2.0 * Lp1 * L1s + (1.0 - 2.0 * u1 * Lp1) * 2.0 * L1 * dL1;
            const double dw2 = -2.0 * Lp2 * L2s + (1.0 - 2.0 * u2 * Lp2) * 2.0 * L2 * dL2;
            const double dv0 = L0s + u0 * 2.0 * L0 * dL0;
            const double dv1 = L1s + u1 * 2.0 * L1 * dL1;
            const double dv2 = L2s + u2 * 2.0 * L2 * dL2;

            const double* f1         = k[0];       /* f at t     (FSAL k0) */
            const double* f2         = k[idx_end]; /* f at tnew            */
            double* __restrict y_out = yinterp.data();
            double* __restrict f_out = dyinterp.data();
            /* every component, also those not used_in_output: a loop without the branch is
               faster than one that skips them */
            for (int n = 0; n < neq; n++) {
              y_out[n] = w0 * y_prev[n] + w1 * ycur[n] + w2 * ynew[n] + v0 * f_prev[n] +
                         v1 * f1[n] + v2 * f2[n];
              f_out[n] = dw0 * y_prev[n] + dw1 * ycur[n] + dw2 * ynew[n] + dv0 * f_prev[n] +
                         dv1 * f1[n] + dv2 * f2[n];
            }
          }
        }
        if (!interpolated) {
          const double th = (ti - t) / h;
          /* theta^m, m = 0..deg. Squaring for m = 2 and m = 4 is not an
             optimisation: it is the association the hand-written Dormand-Prince
             interpolant used, and keeping it makes this driver reproduce the
             previous rkdp45 output bit for bit. */
          thpow[0] = 1.0;
          thpow[1] = th;
          if (deg >= 2) {
            thpow[2] = th * th;
          }
          if (deg >= 3) {
            thpow[3] = thpow[2] * th;
          }
          if (deg >= 4) {
            thpow[4] = thpow[2] * thpow[2];
          }
          for (int m = 5; m <= deg; m++) {
            thpow[m] = thpow[m - 1] * th;
          }
          for (int i = 0; i < s; i++) {
            double vy = 0.0;
            double vd = 0.0;
            for (int m = 0; m < deg; m++) {
              const double r  = Tab::R[i * deg + m];
              vy             += r * thpow[m + 1];
              vd             += r * (m + 1) * thpow[m];
            }
            bi_vec_y[i]  = vy;
            bi_vec_dy[i] = vd;
          }
          for (int n = 0; n < neq; n++) {
            if (used_in_output[n]) {
              yinterp[n]  = ycur[n];
              dyinterp[n] = 0.0;
              for (int i = 0; i < s; i++) {
                yinterp[n]  += h * bi_vec_y[i] * k[i][n];
                dyinterp[n] += bi_vec_dy[i] * k[i][n];
              }
            }
          }
        }
        output(ti, yinterp.data(), dyinterp.data(), idx);
      }
    }

    /* The right end of this step is the left end of the next (FSAL: its derivative is the next
       k0), and the left end the history of the interpolant. */
    if (want_hermite) {
      std::swap(y_prev, ycur);
      std::swap(f_prev, k[0]);
      t_prev    = t;
      have_prev = true;
    }
    std::swap(ycur, ynew);
    std::swap(k[0], k[idx_end]);
    t = tnew;
  }
  std::ranges::copy_n(ycur, neq, y);

  if (options.stats != nullptr) {
    *options.stats = counters;
  }
}

#endif
