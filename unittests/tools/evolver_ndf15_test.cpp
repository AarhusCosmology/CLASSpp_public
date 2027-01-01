/* fzero_Newton (the shooting solver): an exception from the residual at a perturbed x, while
   the Jacobian is built. A computation error there is retried with another step; anything
   else propagates, since it is not about that x and a retry would end in the computation
   error "Jacobian computation ... failed", which a sampler takes for a bad point.
   docs/superpowers/specs/2026-11-27-classy-exception-translation-design.md

   The residual is F(x) = x - 2 from x = 1: call 1 is F0 at x = 1, call 2 the first
   perturbed x. */

#include "evolver_ndf15.h"

#include <cassert>
#include <cmath>
#include <cstdio>
#include <new>
#include <stdexcept>
#include <system_error>

#include "test_util.h"

namespace {

void Solve(FunctionRef<void(double* x, int x_size, double* F)> func, double* x) {
  const double dxdF = 0.1;
  int fevals        = 0;
  fzero_Newton(func, x, &dxdF, 1, 1e-10, 1e-10, &fevals);
}

void test_computation_error_is_retried() {
  int calls     = 0;
  auto residual = [&calls](double* x, int /*x_size*/, double* F) {
    if (++calls == 2) {
      throw std::runtime_error("trial build failed");
    }
    F[0] = x[0] - 2.;
  };
  double x = 1.;
  Solve(residual, &x);
  assert(calls > 2);
  assert(std::fabs(x - 2.) < 1e-8);
}

template <class E>
void test_propagates(const E& error) {
  int calls     = 0;
  auto residual = [&calls, &error](double* x, int /*x_size*/, double* F) {
    if (++calls == 2) {
      throw error;
    }
    F[0] = x[0] - 2.;
  };
  double x    = 1.;
  bool caught = false;
  try {
    Solve(residual, &x);
  }
  catch (const E&) {
    caught = true;
  }
  assert(caught);
  assert(calls == 2);
}

// The first Jacobian probe is -dxdF * F0, the seed's own Newton step. A residual that is
// exactly zero at the seed gave a zero probe, which doubling keeps zero, and the Jacobian
// column 0/0. Here x0 starts on its root: F(x) = (x0 - 1, x1 - 2) from x = (1, 0).
void test_residual_zero_at_the_seed() {
  auto residual = [](double* x, int /*x_size*/, double* F) {
    F[0] = x[0] - 1.;
    F[1] = x[1] - 2.;
  };
  double x[2]          = {1., 0.};
  const double dxdF[2] = {1., 1.};
  int fevals           = 0;
  fzero_Newton(residual, x, dxdF, 2, 1e-10, 1e-10, &fevals);
  assert(std::fabs(x[0] - 1.) < 1e-8);
  assert(std::fabs(x[1] - 2.) < 1e-8);
}

/* ndf15 from x_ini to x_end at a relative tolerance of 1e-7; returns the state at x_end. */
double Integrate(EvolverDerivs derivs, double x_ini, double x_end, double y, EvolverStats* stats) {
  const double x[2]    = {x_ini, x_end};
  const int used       = 1;
  const auto no_output = [](double, double*, double*, int) {};
  EvolverOptions options;
  options.rtol            = 1e-7;
  options.x_sampling      = x;
  options.x_sampling_size = 2;
  options.used_in_output  = &used;
  options.output          = no_output;
  options.stats           = stats;
  evolver_ndf15(derivs, x_ini, x_end, &y, 1, options);
  return y;
}

/* A variable that starts from zero and crosses it again right away: y = f u - g u^2/2, with
   u = x - x_ini. While |y| < abstol a relative error of 1e-7 needs a step of 1e-15, which x cannot
   resolve. A scalar-tensor field's velocity beside quintessence does this at a = 1e-14, with a g of
   3e6 (carousel of 2026-12-28). */
void test_zero_crossing_below_the_resolution_of_x() {
  constexpr double kStart = -32.236191301916641;  // ln(1e-14)
  constexpr double kF     = 2.6e-3;
  constexpr double kG     = 3.3e8;
  const auto derivs       = [](double x, double*, double* dy) { dy[0] = kF - kG * (x - kStart); };
  EvolverStats stats;
  const double y     = Integrate(derivs, kStart, kStart + 1., 0., &stats);
  const double exact = kF - 0.5 * kG;
  assert(std::fabs(y / exact - 1.) < 1e-6);
  assert(stats.steps_accepted < 1000);
}

/* y' = y^2 from y(0) = 1 is infinite at x = 1: no tolerance of small variables may hide that. */
void test_blow_up_still_stops() {
  const auto derivs = [](double, double* y, double* dy) { dy[0] = y[0] * y[0]; };
  EvolverStats stats;
  assert(Throws<std::runtime_error>([&]() { Integrate(derivs, 0., 2., 1., &stats); }));
}

/* y relaxes to cos(x) at a high rate, from a start that is off by the tolerance. The first step is
   about 1/rate and has to grow by many orders of magnitude, also from below 1e-15: steps there
   were held at their size for ever, and a run with strongly self-interacting dark radiation hung
   (2026-12-30). */
void test_growth_of_a_tiny_first_step() {
  for (const double rate : {1e10, 1e14, 3e15}) {
    int calls         = 0;
    const auto derivs = [&](double x, double* y, double* dy) {
      class_test(++calls > 10000, "the step does not grow for the rate %g", rate);
      dy[0] = -rate * (y[0] - std::cos(x));
    };
    EvolverStats stats;
    const double y = Integrate(derivs, 0., 1., 1. + 1e-7, &stats);
    std::printf("relaxation at the rate %g: %d steps, error %.1e\n",
                rate,
                static_cast<int>(stats.steps_accepted),
                y - std::cos(1.));
    assert(std::fabs(y - std::cos(1.)) < 1e-6);
  }
}

}  // namespace

int main() {
  test_growth_of_a_tiny_first_step();
  test_zero_crossing_below_the_resolution_of_x();
  test_blow_up_still_stops();
  test_residual_zero_at_the_seed();
  test_computation_error_is_retried();
  test_propagates(std::logic_error("invariant"));
  test_propagates(std::invalid_argument("structure"));
  test_propagates(std::bad_alloc());
  test_propagates(
      std::system_error(std::make_error_code(std::errc::resource_unavailable_try_again)));
  return 0;
}
