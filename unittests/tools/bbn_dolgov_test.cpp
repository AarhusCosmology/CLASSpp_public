/** The closed forms of the angular integrals D1, D2, D3 (bbn_dolgov.h) against their defining
 *  integrals over lambda, done numerically. They were ported term by term from FortEPiaNO;
 *  a slip in any term moves the result by O(1) of its size, which this catches. */

#include "bbn_dolgov.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <functional>

#include "constants.h"

namespace {

/** 16/pi int_0^Lambda dl f(l), Simpson. The integrands fall as 1/l^2 and oscillate, so the
 *  truncation costs about their amplitude/Lambda^2, but only when no +-a+-b+-c+-d vanishes:
 *  a zero frequency in the tail costs 1/Lambda (measured 2e-4 for (0.5, 3.2, 1.1, 2.6)). The
 *  momenta below are chosen with none. */
double LambdaIntegral(const std::function<double(double)>& f) {
  constexpr double kLambda = 3000.0;
  constexpr int kSteps     = 6000000;
  const double h           = kLambda / kSteps;
  double sum               = 0.0;
  for (int k = 1; k < kSteps; ++k) {
    sum += (k % 2 == 1 ? 4.0 : 2.0) * f(k * h);
  }
  sum += f(kLambda);
  return 16.0 / _PI_ * sum * h / 3.0;
}

double Bracket(double l, double a) {
  return l * a * std::cos(l * a) - std::sin(l * a);
}

void test_against_definitions() {
  const double cases[][4] = {{1.3, 0.7, 2.1, 1.9},
                             {0.5, 3.2, 1.13, 2.61},
                             {2.05, 2.5, 0.3, 4.21},
                             {0.9, 0.4, 0.77, 0.55}};
  for (const auto& c : cases) {
    const double a  = c[0];
    const double b  = c[1];
    const double d  = c[3];
    const double cc = c[2];
    const double d1 = LambdaIntegral([&](double l) {
      return std::sin(l * a) * std::sin(l * b) * std::sin(l * cc) * std::sin(l * d) / (l * l);
    });
    const double d2 = -LambdaIntegral([&](double l) {
      if (l < 1.0e-3) {
        return 0.0; /* ~ l^4: nothing to lose */
      }
      return Bracket(l, a) * Bracket(l, b) * std::sin(l * cc) * std::sin(l * d) / std::pow(l, 4);
    });
    const double d3 = LambdaIntegral([&](double l) {
      if (l < 1.0e-2) {
        return 0.0; /* ~ l^6 */
      }
      return Bracket(l, a) * Bracket(l, b) * Bracket(l, cc) * Bracket(l, d) / std::pow(l, 6);
    });
    const double c1 = DolgovD1(a, b, cc, d);
    const double c2 = DolgovD2(a, b, cc, d);
    const double c3 = DolgovD3(a, b, cc, d);
    std::printf("(%g %g %g %g): D1 %.6f/%.6f  D2 %.6f/%.6f  D3 %.6f/%.6f\n",
                a,
                b,
                cc,
                d,
                c1,
                d1,
                c2,
                d2,
                c3,
                d3);
    const double scale = std::max({std::fabs(c1), std::fabs(c2), std::fabs(c3), 1.0});
    assert(std::fabs(c1 - d1) < 1.0e-4 * scale);
    assert(std::fabs(c2 - d2) < 1.0e-4 * scale);
    assert(std::fabs(c3 - d3) < 1.0e-4 * scale);
  }
}

}  // namespace

int main() {
  test_against_definitions();
  std::printf("bbn dolgov tests passed\n");
  return 0;
}
