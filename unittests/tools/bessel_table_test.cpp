// The Bessel tables of the transfer module leave out what is never read, and are built by several
// threads. Wherever the module reads them they must agree with the plain recurrence from the
// highest multipole, and the threads must not change a bit.
// docs/superpowers/specs/2026-12-30-bessel-table-build-design.md
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <vector>

#include "constants.h"
#include "hyperspherical.h"

namespace {

constexpr double kXMin   = 1e-5;
constexpr double kPhiMin = 1e-10;

/* Multipoles up to l_max. */
std::vector<int> Multipoles(int l_max) {
  std::vector<int> l;
  for (int ll = 2; ll < l_max; ll += (ll < 12) ? 1 : (ll < 60) ? 5 : 40) {
    l.push_back(ll);
  }
  l.push_back(l_max);
  return l;
}

/* In a closed universe l_max must be below nu; l_max = nu - 1 has no function above it. */
void CheckAgainstDirectRecurrence(int K, double nu, int l_max, double x_max, double sampling) {
  std::vector<int> l = Multipoles(l_max);
  const int nl       = static_cast<int>(l.size());
  const HyperInterpStruct table(K, nu, nl, l.data(), kXMin, x_max, sampling, l_max + 1, kPhiMin);
  auto direct = [&](std::vector<int> multipoles) {
    std::vector<double> phi(table.x_size * multipoles.size());
    hyperspherical_bessel_direct_vector(K,
                                        nu,
                                        multipoles.data(),
                                        static_cast<int>(multipoles.size()),
                                        table.x.data(),
                                        table.x_size,
                                        phi.data());
    return phi;
  };
  /* the derivative follows from the function and the one above it */
  std::vector<int> l_above;
  for (const int ll : l) {
    if (K != 1 || ll + 1 < nu) {
      l_above.push_back(ll + 1);
    }
  }
  const std::vector<double> phi   = direct(l);
  const std::vector<double> above = direct(l_above);

  double worst_phi  = 0.;
  double worst_dphi = 0.;
  int left_out      = 0;
  for (int k = 0; k < nl; k++) {
    /* the interval that contains chi_at_phimin is read from its lower end on */
    const double x_read = table.chi_at_phimin[k] - table.delta_x;
    const double root   = std::sqrt(std::max(0., nu * nu - K * (l[k] + 1.) * (l[k] + 1.)));
    for (int j = 0; j < table.x_size; j++) {
      const int i = k * table.x_size + j;
      if (table.x[j] >= x_read) {
        const double phi_above = (k < static_cast<int>(l_above.size())) ? above[i] : 0.;
        const double dphi      = l[k] * table.cotK[j] * phi[i] - root * phi_above;
        worst_phi              = std::max(worst_phi, std::fabs(table.phi[i] - phi[i]));
        /* the two terms cancel for small x */
        const double size = std::max({1., nu, std::fabs(l[k] * table.cotK[j] * phi[i])});
        worst_dphi        = std::max(worst_dphi, std::fabs(table.dphi[i] - dphi) / size);
      }
      else if (table.phi[i] == 0.) {
        left_out++;
      }
    }
  }
  std::printf(
      "K = %2d, nu = %7.2f, l <= %4d: %6d nodes, largest error where read %.1e, of the "
      "derivative %.1e, %.0f%% left out\n",
      K,
      nu,
      l_max,
      table.x_size,
      worst_phi,
      worst_dphi,
      100. * left_out / static_cast<double>(phi.size()));
  assert(worst_phi < 1e-13);
  assert(worst_dphi < 1e-13);
}

void CheckThreads() {
  const std::vector<int> l = Multipoles(3000);
  auto build               = [&](int num_threads) {
    return HyperInterpStruct::OnFixedSpacing(0,
                                             1.,
                                             static_cast<int>(l.size()),
                                             l.data(),
                                             kXMin,
                                             5000.,
                                             12.,
                                             l.back() + 1,
                                             kPhiMin,
                                             num_threads);
  };
  const HyperInterpStruct one = build(1);
  for (int num_threads : {2, 5}) {
    const HyperInterpStruct several = build(num_threads);
    assert(one.x == several.x);
    assert(one.phi == several.phi);
    assert(one.dphi == several.dphi);
  }
}

}  // namespace

int main() {
  for (const double nu : {0.02, 0.3, 1., 3., 7., 20., 50., 200., 1000.}) {
    CheckAgainstDirectRecurrence(-1, nu, 2600, 4.5, 7.);
  }
  CheckAgainstDirectRecurrence(0, 1., 2600, 3000., 12.);
  for (const int nu : {3, 4, 7, 20, 50, 200, 1000, 3999}) {
    CheckAgainstDirectRecurrence(1, nu, std::min(2600, nu - 1), 0.5 * _PI_ - kXMin, 7.);
  }
  CheckThreads();
  std::printf("bessel_table_test: all passed\n");
  return 0;
}
