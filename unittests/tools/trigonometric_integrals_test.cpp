// nfw_window_integral combines the oscillating parts of Ci and Si; here against the formula written
// with cosine_integral and sine_integral, on both sides of x = 4 and x(1 + c) = 4, where the
// approximations change. Also Si and Ci at tabulated values.
#include "trigonometric_integrals.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>

int main() {
  assert(fabs(sine_integral(1.) - 0.946083070367183) < 1.e-13);
  assert(fabs(cosine_integral(1.) - 0.337403922900968) < 1.e-13);
  assert(fabs(sine_integral(10.) - 1.658347594218874) < 1.e-13);
  assert(fabs(cosine_integral(10.) + 0.045456433004455) < 1.e-13);

  double largest = 0.;
  for (double c : {0.5, 4., 5.196, 20., 300.}) {
    for (double ln_x = log(1.e-8); ln_x < log(1.e4); ln_x += 0.01) {
      const double x        = exp(ln_x);
      const double y        = x * (1. + c);
      const double expected = cos(x) * (cosine_integral(y) - cosine_integral(x)) +
                              sin(x) * (sine_integral(y) - sine_integral(x)) - sin(x * c) / y;
      const double value    = nfw_window_integral(x, ln_x, c, log(1. + c));
      /* the formula itself loses digits: compare with its value at k = 0 */
      const double error = fabs(value - expected) / (log(1. + c) - c / (1. + c));
      largest            = std::max(largest, error);
    }
  }
  std::printf("largest difference of the NFW window: %.1e of its value at k = 0\n", largest);
  assert(largest < 1.e-11);
  std::printf("trigonometric integrals test passed\n");
  return 0;
}
