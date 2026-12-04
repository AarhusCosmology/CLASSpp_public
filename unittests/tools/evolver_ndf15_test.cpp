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
#include <new>
#include <stdexcept>
#include <system_error>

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

}  // namespace

int main() {
  test_residual_zero_at_the_seed();
  test_computation_error_is_retried();
  test_propagates(std::logic_error("invariant"));
  test_propagates(std::invalid_argument("structure"));
  test_propagates(std::bad_alloc());
  test_propagates(
      std::system_error(std::make_error_code(std::errc::resource_unavailable_try_again)));
  return 0;
}
