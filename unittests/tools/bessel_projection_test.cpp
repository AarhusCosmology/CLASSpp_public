// BesselProjection (the sum over times projected onto the Bessel table once, then a dot product per
// multipole) must give the line-of-sight sum computed directly, time by time, from the cubic Hermite
// interpolants of hyperspherical_Hermite_interpolation<4, ...>: the same terms in another order, so
// the two may differ in rounding only. Checked for every multipole and for Phi, Phi', Phi'' alone and
// together, with times that are dense, sparse and in between compared to the nodes, on nodes, at the
// ends of the table and outside it. Then the same integral in pieces: parts added up, times split.
// docs/superpowers/specs/2026-12-23-transfer-bessel-projection-design.md
#include "bessel_projection.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <functional>
#include <utility>
#include <vector>

#include "hyperspherical.h"

int main() {
  std::vector<int> l;
  for (int ll = 2; ll <= 10; ll++) {
    l.push_back(ll);
  }
  while (l.back() < 1200) {
    l.push_back(std::min(l.back() + 30, 1200));
  }
  const HyperInterpStruct table = HyperInterpStruct::OnFixedSpacing(0,
                                                                    1.,
                                                                    static_cast<int>(l.size()),
                                                                    l.data(),
                                                                    1e-5,
                                                                    2000.,
                                                                    12.,
                                                                    l.back() + 1,
                                                                    1e-8);

  std::vector<double>
      x{0., 1e-6, 0.3, table.x[700], table.x[701], table.x.back(), table.x.back() + 1.};
  for (double value = 0.5; value < 1950.; value += (value < 900.)    ? 2.9
                                                   : (value < 1300.) ? 0.7
                                                                     : 0.05) {
    x.push_back(value);
  }
  std::sort(x.begin(), x.end(), std::greater<>());
  const int n = static_cast<int>(x.size());
  std::vector<double> reversed(x.rbegin(), x.rend());

  std::vector<double> weight(n);
  std::vector<double> a(n);
  std::vector<double> b(n);
  std::vector<double> c(n);
  for (int j = 0; j < n; j++) {
    /* trapezoidal weight times a source, which vanishes at some of the times */
    const double source = 1. + std::cos(0.01 * x[j]) + ((j % 7 == 0) ? -1. : 0.);
    weight[j]           = 0.5 * (x[std::max(j - 1, 0)] - x[std::min(j + 1, n - 1)]) * source;
    a[j]                = 1. + 0.5 * std::sin(0.3 * x[j]);
    b[j]                = std::cos(0.2 * x[j]);
    c[j]                = 3. - std::sin(0.1 * x[j]);
  }

  BesselNodes nodes;
  nodes.Locate(table, x.data(), n);
  assert(nodes.size() > 0 && nodes.size() <= 2 * n);

  constexpr double kTolerance = 1e-10;
  double worst                = 0.;
  std::vector<double> scale_of_all(table.l_size); /* the sum of |terms| with a, b and c */
  std::vector<double> phi(n);
  std::vector<double> dphi(n);
  std::vector<double> d2phi(n);
  for (int terms = 1; terms < 8; terms++) { /* which of a, b, c are given */
    BesselProjection projection;
    projection.Project(table,
                       nodes,
                       weight.data(),
                       (terms & 1) ? a.data() : nullptr,
                       (terms & 2) ? b.data() : nullptr,
                       (terms & 4) ? c.data() : nullptr);
    for (int k = 0; k < table.l_size; k++) {
      hyperspherical_Hermite_interpolation<4, true, true, true>(&table,
                                                                n,
                                                                k,
                                                                reversed.data(),
                                                                phi.data(),
                                                                dphi.data(),
                                                                d2phi.data());
      const int first_node = static_cast<int>((table.chi_at_phimin[k] - table.x[0]) /
                                              table.delta_x);
      double direct        = 0.;
      double scale         = 0.;
      for (int j = 0; j < n; j++) {
        const int r        = n - 1 - j;
        const double term  = weight[j] * (((terms & 1) ? a[j] * phi[r] : 0.) +
                                          ((terms & 2) ? b[j] * dphi[r] : 0.) +
                                          ((terms & 4) ? c[j] * d2phi[r] : 0.));
        direct            += term;
        scale             += std::fabs(term);
      }
      if (terms == 7) {
        scale_of_all[k] = scale;
      }
      for (const int first : {0, first_node}) {
        /* below chi_at_phimin the functions are below 1e-8 and the weights are ~3, for a few times */
        const double tolerance = kTolerance + ((first > 0) ? 1e-6 : 0.);
        const double value     = projection.Integrate(table, nodes, k, first);
        if (first == 0) {
          worst = std::max(worst, std::fabs(value - direct) / scale);
        }
        if (std::fabs(value - direct) > tolerance * scale) {
          std::printf("l = %d, terms %d, from node %d: %.17g vs %.17g\n",
                      l[k],
                      terms,
                      first,
                      value,
                      direct);
          assert(false);
        }
      }
    }
  }

  /* The transfer module projects the parts of a type separately, splits the times in two, and reuses
     its objects for every wavenumber: from objects that held something else, the sum of the parts
     over the two ranges of times is the projection of everything at once. */
  BesselProjection whole;
  whole.Project(table, nodes, weight.data(), a.data(), b.data(), c.data());
  BesselNodes range;
  BesselProjection part;
  BesselProjection total;
  for (const int split : {0, 1, n / 3, n - 1, n}) {
    for (const bool lambda_first : {false, true}) { /* only b and c bring terms in l(l+1) */
      std::vector<double> sum(table.l_size, 0.);
      for (const auto& [start, size] : {std::pair{0, split}, std::pair{split, n - split}}) {
        range.Locate(table, x.data() + start, size);
        total.Clear(range);
        for (const bool lambda : {lambda_first, !lambda_first}) {
          part.Project(table,
                       range,
                       weight.data() + start,
                       lambda ? nullptr : a.data() + start,
                       lambda ? b.data() + start : nullptr,
                       lambda ? c.data() + start : nullptr);
          total.Add(part);
        }
        for (int k = 0; k < table.l_size; k++) {
          const double value = total.Integrate(table, range, k, 0);
          if (size == 0) {
            assert(value == 0.);
          }
          sum[k] += value;
        }
      }
      for (int k = 0; k < table.l_size; k++) {
        const double expected = whole.Integrate(table, nodes, k, 0);
        if (std::fabs(sum[k] - expected) > kTolerance * scale_of_all[k]) {
          std::printf("l = %d, split at %d: %.17g vs %.17g\n", l[k], split, sum[k], expected);
          assert(false);
        }
      }
    }
  }
  std::printf("Bessel projection tests passed (largest difference %.1e of the sum of |terms|)\n",
              worst);
  return 0;
}
