/* fzero_Brent: one unknown, a sign change hunted from the guess, then Brent's method.

   Every expectation is about the residual the solver returns, |F(x)| <= tolF, or about how it
   refuses: a computation error (std::runtime_error, a rejected point for a sampler), never a
   configuration error, and within a bounded number of evaluations. */

#include "fzero_brent.h"

#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

#include "constants.h"
#include "errors.h"
#include "test_util.h"

namespace {

constexpr double kTolF = 1e-6;

// The shape of an early-modified-gravity budget closure (H0 advent calendar, door 21): a root
// 0.02 from the guess under wiggles of +-0.012 whose slope turns negative, where Newton bounces.
double wiggles(double x) {
  return 0.5 * (x + 0.0225) + 0.012 * std::sin(2. * _PI_ * x / 0.025);
}

void lands_on_a_root_through_wiggles() {
  int fevals     = 0;
  const double x = fzero_Brent(wiggles, 0., 2., kTolF, &fevals);
  std::printf("  x = %.8f, F = %+.2e, %d evaluations\n", x, wiggles(x), fevals);
  expect(std::fabs(wiggles(x)) <= kTolF, "std::fabs(wiggles(x)) <= kTolF");
  expect(fevals <= 20, "fevals <= 20");
}

// Accuracy is set by the residual, not by the width of the bracket.
void converges_on_the_residual() {
  int fevals     = 0;
  auto line      = [](double x) { return 1e3 * (x - 1. / 3.); };
  const double x = fzero_Brent(line, 0., 1e-3, 1e-12, &fevals);
  std::printf("  x - 1/3 = %+.2e, %d evaluations\n", x - 1. / 3., fevals);
  expect(std::fabs(line(x)) <= 1e-12, "std::fabs(line(x)) <= 1e-12");
}

// A residual so steep that only the exact root, one double above 1, has |F| <= tolF: the bracket
// must close on it rather than stop at a width of a few ulps and call it a jump (Copilot on #531).
void a_root_one_ulp_away_is_found() {
  int fevals        = 0;
  const double root = std::nextafter(1., 2.);
  auto steep        = [root](double x) { return 1e16 * (x - root); };
  const double x    = fzero_Brent(steep, 1., 1e-16, kTolF, &fevals);
  std::printf("  x - root = %+.2e, F = %+.2e, %d evaluations\n", x - root, steep(x), fevals);
  expect(std::fabs(steep(x)) <= kTolF, "std::fabs(steep(x)) <= kTolF");
}

// A root far below the spacing of doubles at 1: no absolute floor on the bracket's width may hide it.
void a_root_near_zero_is_found() {
  int fevals     = 0;
  auto tiny_root = [](double x) { return 1e300 * (x - 1e-300); };
  const double x = fzero_Brent(tiny_root, 1., 1e-300, kTolF, &fevals);
  std::printf("  x = %.17g, F = %+.2e, %d evaluations\n", x, tiny_root(x), fevals);
  expect(std::fabs(tiny_root(x)) <= kTolF, "std::fabs(tiny_root(x)) <= kTolF");
}

void guess_on_target_costs_one_evaluation() {
  int fevals     = 0;
  auto near_zero = [](double x) { return x - 1e-8; };
  const double x = fzero_Brent(near_zero, 0., 1., kTolF, &fevals);
  expect(x == 0., "x == 0.");
  expect(fevals == 1, "fevals == 1");
}

// A trial point the model refuses (a computation error) is backed off towards the last good
// point, as the shooting's trial cosmologies are when the step overshoots.
void refused_trial_points_are_backed_off() {
  int fevals    = 0;
  auto refusing = [](double x) {
    class_test(x < -0.3, "no cosmology at x = %g", x);
    return x + 0.2;
  };
  const double x = fzero_Brent(refusing, 0., 3., kTolF, &fevals);
  std::printf("  x = %.8f, %d evaluations\n", x, fevals);
  expect(std::fabs(x + 0.2) <= kTolF, "std::fabs(x + 0.2) <= kTolF");
}

// No root: a computation error, after a bounded number of evaluations.
void no_root_is_a_computation_error() {
  int fevals    = 0;
  bool refused  = false;
  auto parabola = [](double x) { return 1. + x * x; };
  try {
    fzero_Brent(parabola, 0.5, 1., kTolF, &fevals);
  }
  catch (const std::invalid_argument&) {
    refused = false;  // a configuration error would abort a sampler
  }
  catch (const std::runtime_error& e) {
    refused = true;
    std::printf("  refused after %d evaluations: %s\n", fevals, e.what());
  }
  expect(refused, "refused");
  expect(fevals <= 40, "fevals <= 40");
}

// A residual that jumps across zero without a root (a field's phase today decides H(0), as at
// another point of door 21): refused, not returned as a root with |F| = 1.
// A NaN is a refused trial point too. The library is built with -ffast-math, where std::isfinite is
// always true, and a NaN with a positive F(guess) read as a sign change.
void a_nan_is_backed_off() {
  for (const double sign : {1., -1.}) {
    int fevals    = 0;
    auto residual = [sign](double x) {
      return x > 0.5 ? std::numeric_limits<double>::quiet_NaN() : sign * (0.4 - x);
    };
    const double x = fzero_Brent(residual, 0., -sign, kTolF, &fevals);
    std::printf("  x = %.8f, %d evaluations\n", x, fevals);
    expect(std::fabs(x - 0.4) <= kTolF, "std::fabs(x - 0.4) <= kTolF");
  }
}

void a_jump_is_not_a_root() {
  int fevals   = 0;
  bool refused = false;
  auto step    = [](double x) { return x < 0.1 ? -1. : 1.; };
  try {
    fzero_Brent(step, 0., 1., kTolF, &fevals);
  }
  catch (const std::runtime_error& e) {
    refused = dynamic_cast<const std::invalid_argument*>(&e) == nullptr;
    std::printf("  refused after %d evaluations: %s\n", fevals, e.what());
  }
  expect(refused, "refused");
  expect(fevals <= 100, "fevals <= 100");
}

// The second half on its own: the caller has the sign change already, and may ask for x rather than F.
void a_bracket_is_closed() {
  const double root = std::cbrt(2.);
  auto cubic        = [](double x) { return x * x * x - 2.; };
  int fevals        = 0;
  double x          = fzero_Brent(cubic, 0., -2., 2., 6., 0., 1e-10, &fevals);
  std::printf("  x - root = %.1e, %d evaluations\n", x - root, fevals);
  expect(std::fabs(x - root) <= 1e-10, "std::fabs(x - root) <= 1e-10");
  expect(fevals <= 15, "fevals <= 15");  // bisection takes 34

  /* an end that is a root already costs nothing */
  fevals = 0;
  x      = fzero_Brent(cubic, 0., 0., 2., 6., 0., 1e-10, &fevals);
  expect(x == 0. && fevals == 0, "x == 0. && fevals == 0");

  /* no sign change between the ends */
  bool refused = false;
  try {
    fzero_Brent(cubic, 2., 6., 3., 25., 0., 1e-10, &fevals);
  }
  catch (const std::runtime_error&) {
    refused = true;
  }
  expect(refused, "refused");
}

}  // namespace

int main() {
  run("lands on a root through wiggles", lands_on_a_root_through_wiggles);
  run("converges on the residual", converges_on_the_residual);
  run("a root one ulp away is found", a_root_one_ulp_away_is_found);
  run("a root near zero is found", a_root_near_zero_is_found);
  run("guess on target costs one evaluation", guess_on_target_costs_one_evaluation);
  run("refused trial points are backed off", refused_trial_points_are_backed_off);
  run("a NaN is backed off", a_nan_is_backed_off);
  run("no root is a computation error", no_root_is_a_computation_error);
  run("a jump is not a root", a_jump_is_not_a_root);
  run("a bracket is closed", a_bracket_is_closed);
  std::printf(failures ? "fzero_brent_test: %d FAILED\n" : "fzero_brent_test: all passed\n",
              failures);
  return failures ? 1 : 0;
}
