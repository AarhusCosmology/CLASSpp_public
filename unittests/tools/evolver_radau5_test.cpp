/** evolver_radau5: Radau IIA of order 5
 *  (docs/superpowers/specs/2026-12-18-radau5-evolver-design.md).
 *
 *  Exact solutions where there are any; otherwise the published reference where it was
 *  confirmed by an independent code here (Robertson), and ndf15 at a tight tolerance. */

#include "evolver_radau5.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstdio>
#include <optional>
#include <stdexcept>
#include <vector>

#include "evolver_ndf15.h"
#include "test_util.h"

namespace {

struct Run {
  std::vector<double> y;
  EvolverStats stats;
  std::vector<double> x_out;  /**< the output points, as they arrived */
  std::vector<double> y_out;  /**< y at them, y_size per point */
  std::vector<double> dy_out; /**< dy at them */
};

/** Integrate with radau5 (or ndf15), sampling at `samples` points. */
template <typename Derivs>
Run Integrate(Derivs& derivs,
              std::vector<double> y,
              double x_ini,
              double x_end,
              double rtol,
              const std::vector<double>& samples,
              const std::optional<EvolverJacobian>& jacobian = std::nullopt,
              bool ndf15                                     = false,
              double abstol                                  = kEvolverDefaultAbsTol,
              int exact_every                                = 0,
              std::optional<EvolverErrorNorm> norm           = std::nullopt) {
  Run run;
  const int neq = static_cast<int>(y.size());
  std::vector<int> used(neq, 1);
  std::vector<double> grid = samples;
  if (grid.empty()) {
    grid = {x_ini, x_end};
  }
  auto output = [&run, neq](double x, double* yy, double* dy, int /*index*/) {
    run.x_out.push_back(x);
    run.y_out.insert(run.y_out.end(), yy, yy + neq);
    run.dy_out.insert(run.dy_out.end(), dy, dy + neq);
  };
  EvolverDerivs f = derivs;
  EvolverOptions options;
  options.rtol            = rtol;
  options.x_sampling      = grid.data();
  options.x_sampling_size = static_cast<int>(grid.size());
  options.used_in_output  = used.data();
  options.output          = output;
  options.stats           = &run.stats;
  options.jacobian        = jacobian;
  options.abstol          = abstol;
  if (exact_every > 0) {
    options.exact_sample_every = exact_every;
  }
  options.error_norm = norm;
  if (ndf15) {
    evolver_ndf15(f, x_ini, x_end, y.data(), neq, options);
  }
  else {
    evolver_radau5(f, x_ini, x_end, y.data(), neq, options);
  }
  run.y = y;
  return run;
}

/* ---- a linear stiff system with an exact solution -------------------------------- */

/** y' = A y with eigenvalues -1, -1e3, -1e6 and -10 +- 50 i, in blocks: components 0-2
 *  decay at their own rates, 3-4 spiral. y(0) = 1 everywhere. */
constexpr double kRates[3]    = {1.0, 1.0e3, 1.0e6};
constexpr double kSpiralDecay = 10.0;
constexpr double kSpiralFreq  = 50.0;

void LinearDerivs(double /*x*/, double* y, double* dy) {
  for (int i = 0; i < 3; ++i) {
    dy[i] = -kRates[i] * y[i];
  }
  dy[3] = -kSpiralDecay * y[3] - kSpiralFreq * y[4];
  dy[4] = kSpiralFreq * y[3] - kSpiralDecay * y[4];
}

void LinearExact(double x, double* y, double* dy) {
  for (int i = 0; i < 3; ++i) {
    y[i] = std::exp(-kRates[i] * x);
  }
  const double e = std::exp(-kSpiralDecay * x);
  y[3]           = e * (std::cos(kSpiralFreq * x) - std::sin(kSpiralFreq * x));
  y[4]           = e * (std::sin(kSpiralFreq * x) + std::cos(kSpiralFreq * x));
  LinearDerivs(x, y, dy);
}

/** The global error falls with the tolerance, on the components that have not decayed
 *  to nothing. It sits far below rtol: the embedded estimate is of order h^4 against
 *  the method's h^6 per step, so the controller is cautious (measured 5e-12 at rtol
 *  1e-9). Below that, the rounding of thousands of steps takes over. */
void test_linear_against_exact() {
  auto derivs     = [](double x, double* y, double* dy) { LinearDerivs(x, y, dy); };
  double previous = 1.0;
  for (double rtol : {1.0e-4, 1.0e-6, 1.0e-8}) {
    const Run run = Integrate(derivs, std::vector<double>(5, 1.0), 0.0, 0.3, rtol, {});
    double exact[5];
    double dexact[5];
    LinearExact(0.3, exact, dexact);
    double worst = 0.0;
    for (int i : {0, 3, 4}) {
      worst = std::max(worst, std::fabs(run.y[i] - exact[i]) / std::fabs(exact[i]));
    }
    /* The fast components are e^-300 and smaller: exactly what an L-stable method damps. */
    assert(std::fabs(run.y[1]) < 1.0e-12 && std::fabs(run.y[2]) < 1.0e-12);
    std::printf("linear: rtol %.0e  error %.2e  steps %lld  rejected %lld  LU %lld\n",
                rtol,
                worst,
                run.stats.steps_accepted,
                run.stats.steps_rejected,
                run.stats.lu_decompositions);
    assert(worst < 30.0 * rtol);
    assert(worst < previous);
    previous = worst;
  }
}

/** Dense output, and its derivative, between the steps. */
void test_dense_output() {
  auto derivs = [](double x, double* y, double* dy) { LinearDerivs(x, y, dy); };
  std::vector<double> samples;
  for (int k = 0; k <= 60; ++k) {
    samples.push_back(0.5 * k / 60.0);
  }
  const double rtol = 1.0e-9;
  const Run run     = Integrate(derivs, std::vector<double>(5, 1.0), 0.0, 0.5, rtol, samples);
  assert(run.x_out.size() == samples.size());
  double worst_y  = 0.0;
  double worst_dy = 0.0;
  for (std::size_t k = 0; k < run.x_out.size(); ++k) {
    assert(run.x_out[k] == samples[k]);
    double exact[5];
    double dexact[5];
    LinearExact(run.x_out[k], exact, dexact);
    for (int i : {0, 3, 4}) {
      const double scale = std::exp(-kSpiralDecay * run.x_out[k]);
      worst_y            = std::max(worst_y, std::fabs(run.y_out[5 * k + i] - exact[i]) / scale);
      worst_dy = std::max(worst_dy,
                          std::fabs(run.dy_out[5 * k + i] - dexact[i]) / (kSpiralFreq * scale));
    }
  }
  std::printf("dense output: y %.2e, dy %.2e, %lld dense and %lld exact points\n",
              worst_y,
              worst_dy,
              run.stats.dense_points,
              run.stats.exact_points);
  assert(worst_y < 100.0 * rtol);
  assert(worst_dy < 1.0e4 * rtol);
}

/** exact_sample_every = 4: the samples at positions 4, 8, ... (counted from 1) are the ends
 *  of steps, where the output derivative is the right-hand side itself, and the samples
 *  between them are interpolated within at most four intervals. A decaying exponential at a
 *  loose tolerance takes steps over many samples, whose interpolation then falls far behind
 *  the steps' own accuracy. */
void test_exact_samples() {
  auto derivs = [](double /*x*/, double* y, double* dy) { dy[0] = -y[0]; };
  std::vector<double> samples;
  for (int k = 1; k <= 400; ++k) {
    samples.push_back(10.0 * k / 400.0);
  }
  const double rtol = 1.0e-5;
  const Run free    = Integrate(derivs, {1.0}, 0.0, 10.0, rtol, samples);
  const Run every4  = Integrate(derivs,
                                {1.0},
                                0.0,
                                10.0,
                                rtol,
                                samples,
                                std::nullopt,
                                false,
                                kEvolverDefaultAbsTol,
                                4);
  assert(every4.x_out.size() == samples.size());
  const auto worst = [&](const Run& run) {
    double w = 0.0;
    for (std::size_t k = 0; k < run.x_out.size(); ++k) {
      w = std::max(w, std::fabs(run.y_out[k] / std::exp(-run.x_out[k]) - 1.0));
    }
    return w;
  };
  for (std::size_t k = 0; k < samples.size(); ++k) {
    assert(every4.x_out[k] == samples[k]);
    if ((k + 1) % 4 == 0) {
      assert(every4.dy_out[k] == -every4.y_out[k]); /* the end of a step */
    }
  }
  std::printf("exact samples: %lld steps for %lld, error %.2e for %.2e, %lld exact points\n",
              every4.stats.steps_accepted,
              free.stats.steps_accepted,
              worst(every4),
              worst(free),
              every4.stats.exact_points);
  assert(every4.stats.exact_points == 100);
  assert(free.stats.steps_accepted < 100);
  assert(worst(every4) < 0.1 * worst(free));
}

/* ---- the error norm ------------------------------------------------------------- */

/** Two of fifty components carry an undamped oscillation of amplitude 1e-2, the others decay
 *  slowly, and abstol is 1, so that errors are absolute below 1 (as in the density-matrix
 *  stage). In the max norm the oscillation alone sets the step. In the RMS norm its error is
 *  spread over the fifty components: the steps are longer, the decaying components stay within
 *  the tolerance and the oscillation is followed less closely. For one component the two norms
 *  are the same, and max_norm is what an unset error_norm means. */
void test_error_norm() {
  constexpr int kQuiet     = 48;
  constexpr double kAmp    = 1.0e-2;
  constexpr double kOmega  = 100.0;
  constexpr double kAbsTol = 1.0;
  auto derivs              = [](double /*x*/, double* y, double* dy) {
    dy[0] = -kOmega * y[1];
    dy[1] = kOmega * y[0];
    for (int i = 2; i < 2 + kQuiet; ++i) {
      dy[i] = -y[i];
    }
  };
  std::vector<double> y0(2 + kQuiet, 1.0);
  y0[0]             = kAmp;
  y0[1]             = 0.0;
  const double rtol = 1.0e-6;
  const auto run    = [&](std::optional<EvolverErrorNorm> norm) {
    return Integrate(derivs, y0, 0.0, 1.0, rtol, {}, std::nullopt, false, kAbsTol, 0, norm);
  };
  const Run unset    = run(std::nullopt);
  const Run max_norm = run(EvolverErrorNorm::max_norm);
  const Run rms_norm = run(EvolverErrorNorm::rms_norm);
  assert(max_norm.y == unset.y);
  assert(max_norm.stats.steps_accepted == unset.stats.steps_accepted);

  const auto quiet_error = [&](const Run& r) {
    double worst = 0.0;
    for (int i = 2; i < 2 + kQuiet; ++i) {
      worst = std::max(worst, std::fabs(r.y[i] / std::exp(-1.0) - 1.0));
    }
    return worst;
  };
  const auto oscillation_error = [&](const Run& r) {
    return std::hypot(r.y[0] - kAmp * std::cos(kOmega), r.y[1] - kAmp * std::sin(kOmega));
  };
  std::printf(
      "error norm: max %lld steps (quiet %.2e, oscillation %.2e), rms %lld steps (quiet %.2e, "
      "oscillation %.2e)\n",
      max_norm.stats.steps_accepted,
      quiet_error(max_norm),
      oscillation_error(max_norm),
      rms_norm.stats.steps_accepted,
      quiet_error(rms_norm),
      oscillation_error(rms_norm));
  assert(rms_norm.stats.steps_accepted < 0.8 * max_norm.stats.steps_accepted);
  assert(quiet_error(rms_norm) < 30.0 * rtol);
  assert(oscillation_error(max_norm) < 30.0 * rtol);
  assert(oscillation_error(rms_norm) > oscillation_error(max_norm));

  /* One component: the same steps, and the same result to rounding. */
  auto decay       = [](double /*x*/, double* y, double* dy) { dy[0] = -y[0]; };
  const auto run_1 = [&](std::optional<EvolverErrorNorm> norm) {
    return Integrate(decay, {1.0}, 0.0, 10.0, rtol, {}, std::nullopt, false, kAbsTol, 0, norm);
  };
  const Run one_max = run_1(EvolverErrorNorm::max_norm);
  const Run one_rms = run_1(EvolverErrorNorm::rms_norm);
  assert(one_rms.stats.steps_accepted == one_max.stats.steps_accepted);
  assert(std::fabs(one_rms.y[0] / one_max.y[0] - 1.0) < 1.0e-12);
}

/* ---- Robertson's chemistry: stiff, non-linear, with a conserved sum ---------------- */

void RobertsonDerivs(double /*x*/, double* y, double* dy) {
  dy[0] = -0.04 * y[0] + 1.0e4 * y[1] * y[2];
  dy[2] = 3.0e7 * y[1] * y[1];
  dy[1] = -dy[0] - dy[2];
}

void RobertsonJacobian(double /*x*/, double* y, double* /*dy*/, double* J) {
  J[0] = -0.04;
  J[1] = 1.0e4 * y[2];
  J[2] = 1.0e4 * y[1];
  J[6] = 0.0;
  J[7] = 6.0e7 * y[1];
  J[8] = 0.0;
  J[3] = -J[0] - J[6];
  J[4] = -J[1] - J[7];
  J[5] = -J[2] - J[8];
}

/** At x = 40 the published reference is y = (0.7158270687193267, 9.185534764529597e-6,
 *  0.2841637457458943) (Hairer and Wanner II, section IV.10); radau5 at rtol 1e-8 meets it
 *  to 5e-12 and ndf15 at 1e-10 to 8e-10 [M]. The sum is conserved by any Runge-Kutta
 *  method, up to the Newton tolerance. */
void test_robertson() {
  auto derivs   = [](double x, double* y, double* dy) { RobertsonDerivs(x, y, dy); };
  auto jacobian = [](double x, double* y, double* dy, double* J) {
    RobertsonJacobian(x, y, dy, J);
  };
  const EvolverJacobian jac = jacobian;
  const double reference[3] = {0.7158270687193267, 9.185534764529597e-6, 0.2841637457458943};

  const Run numeric  = Integrate(derivs, {1.0, 0.0, 0.0}, 0.0, 40.0, 1.0e-8, {});
  const Run analytic = Integrate(derivs, {1.0, 0.0, 0.0}, 0.0, 40.0, 1.0e-8, {}, jac);
  const Run ndf15 = Integrate(derivs, {1.0, 0.0, 0.0}, 0.0, 40.0, 1.0e-10, {}, std::nullopt, true);
  for (const Run* run : {&numeric, &analytic}) {
    for (int i = 0; i < 3; ++i) {
      assert(std::fabs(run->y[i] / reference[i] - 1.0) < 1.0e-6);
    }
    assert(std::fabs(run->y[0] + run->y[1] + run->y[2] - 1.0) < 1.0e-12);
  }
  const Run ndf15_analytic = Integrate(derivs, {1.0, 0.0, 0.0}, 0.0, 40.0, 1.0e-10, {}, jac, true);
  for (int i = 0; i < 3; ++i) {
    assert(std::fabs(ndf15.y[i] / reference[i] - 1.0) < 1.0e-6);
    assert(std::fabs(ndf15_analytic.y[i] / reference[i] - 1.0) < 1.0e-6);
  }
  assert(std::llabs(ndf15_analytic.stats.steps_accepted - ndf15.stats.steps_accepted) < 40);
  std::printf("robertson: y2 %.3e numeric Jacobian, %.3e analytic, %.3e ndf15 (reference %.3e)\n",
              numeric.y[1] / reference[1] - 1.0,
              analytic.y[1] / reference[1] - 1.0,
              ndf15.y[1] / reference[1] - 1.0,
              0.0);
  std::printf(
      "robertson: derivs %lld numeric Jacobian, %lld analytic; Jacobians %lld / %lld; "
      "steps %lld / %lld\n",
      numeric.stats.derivs_evaluations,
      analytic.stats.derivs_evaluations,
      numeric.stats.jacobians,
      analytic.stats.jacobians,
      numeric.stats.steps_accepted,
      analytic.stats.steps_accepted);
  /* The analytic Jacobian saves the numeric one's y_size right-hand sides each. */
  assert(analytic.stats.derivs_evaluations < numeric.stats.derivs_evaluations);
  assert(analytic.stats.jacobians > 0);
  /* The step is kept only while the proposed one is at most 1.2 times longer (Hairer and
     Wanner's RADAU5): 420 steps. Keeping it up to twice as long held short steps for long
     stretches, 526 steps [M, 2026-12-19]. */
  assert(analytic.stats.steps_accepted < 470);

  /* Out to x = 1e5, where y2 has fallen to 1.6e-6 and the problem is at its stiffest. */
  const Run long_run = Integrate(derivs, {1.0, 0.0, 0.0}, 0.0, 1.0e5, 1.0e-8, {}, jac);
  const Run long_ref =
      Integrate(derivs, {1.0, 0.0, 0.0}, 0.0, 1.0e5, 1.0e-11, {}, std::nullopt, true);
  for (int i = 0; i < 3; ++i) {
    assert(std::fabs(long_run.y[i] / long_ref.y[i] - 1.0) < 1.0e-5);
  }
}

/* ---- Van der Pol, stiff ---------------------------------------------------------- */

/** y1' = y2, y2' = ((1 - y1^2) y2 - y1)/eps with eps = 1e-6, from (2, -0.66) to x = 2,
 *  against ndf15 at rtol 1e-12. That is the reference, not a published value: radau5,
 *  ndf15, SciPy's Radau and LSODA all converge to y(2) = (1.70616744, -0.89281002), which
 *  is 3.5e-7 from the value quoted for this problem in the literature [M, 2026-12-18]. */
void test_van_der_pol() {
  constexpr double kEps = 1.0e-6;
  auto derivs           = [](double /*x*/, double* y, double* dy) {
    dy[0] = y[1];
    dy[1] = ((1.0 - y[0] * y[0]) * y[1] - y[0]) / kEps;
  };
  const Run reference = Integrate(derivs, {2.0, -0.66}, 0.0, 2.0, 1.0e-12, {}, std::nullopt, true);
  const Run run       = Integrate(derivs, {2.0, -0.66}, 0.0, 2.0, 1.0e-8, {});
  const double e0     = run.y[0] / reference.y[0] - 1.0;
  const double e1     = run.y[1] / reference.y[1] - 1.0;
  std::printf(
      "van der Pol: errors %.2e %.2e at rtol 1e-8; steps %lld, rejected %lld, Jacobians %lld\n",
      e0,
      e1,
      run.stats.steps_accepted,
      run.stats.steps_rejected,
      run.stats.jacobians);
  assert(std::fabs(e0) < 1.0e-7 && std::fabs(e1) < 1.0e-7);
}

/* ---- options and failures -------------------------------------------------------- */

/** An option radau5 does not consume is refused, and so is the Jacobian by an evolver
 *  that would ignore it. */
void test_options() {
  auto derivs       = [](double /*x*/, double* y, double* dy) { dy[0] = -y[0]; };
  auto diag         = [](double /*x*/, double* /*y*/, double* d) { d[0] = -1.0; };
  auto jac          = [](double /*x*/, double* /*y*/, double* /*dy*/, double* J) { J[0] = -1.0; };
  EvolverDerivs f   = derivs;
  double samples[2] = {0.0, 1.0};
  int used[1]       = {1};
  auto output       = [](double, double*, double*, int) {};
  const auto base   = [&]() {
    EvolverOptions o;
    o.x_sampling      = samples;
    o.x_sampling_size = 2;
    o.used_in_output  = used;
    o.output          = output;
    return o;
  };
  double y                  = 1.0;
  EvolverOptions with_diag  = base();
  with_diag.derivs_diagonal = diag;
  assert(Throws([&] { evolver_radau5(f, 0.0, 1.0, &y, 1, with_diag); }));
  EvolverOptions with_order = base();
  with_order.max_order      = 3;
  assert(Throws([&] { evolver_radau5(f, 0.0, 1.0, &y, 1, with_order); }));
  EvolverOptions with_exact     = base();
  with_exact.exact_sample_every = 2;
  assert(Throws([&] { evolver_ndf15(f, 0.0, 1.0, &y, 1, with_exact); }));
  with_exact.exact_sample_every = -1;
  assert(Throws([&] { evolver_radau5(f, 0.0, 1.0, &y, 1, with_exact); }));
  EvolverOptions with_norm = base();
  with_norm.error_norm     = EvolverErrorNorm::rms_norm;
  with_norm.jacobian       = jac;
  y                        = 1.0;
  evolver_radau5(f, 0.0, 1.0, &y, 1, with_norm);
  assert(std::fabs(y - std::exp(-1.0)) < 1.0e-5);
  y = 1.0;
  evolver_ndf15(f, 0.0, 1.0, &y, 1, with_norm);
  assert(std::fabs(y - std::exp(-1.0)) < 1.0e-3);
}

/** A right-hand side that turns non-finite stops the run with an error rather than
 *  returning a poisoned state or grinding at the step floor. */
void test_nonfinite_stops() {
  auto derivs = [](double x, double* y, double* dy) {
    volatile double zero = 0.0;
    dy[0]                = x > 0.5 ? zero / zero : -y[0];
  };
  assert(Throws([&] { Integrate(derivs, {1.0}, 0.0, 1.0, 1.0e-8, {}); }));
}

}  // namespace

int main() {
  test_linear_against_exact();
  test_dense_output();
  test_exact_samples();
  test_error_norm();
  test_robertson();
  test_van_der_pol();
  test_options();
  test_nonfinite_stops();
  std::printf("evolver radau5 tests passed\n");
  return 0;
}
