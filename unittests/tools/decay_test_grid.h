/** @file decay_test_grid.h  Momentum grids for the tests of the decay kernel. */
#ifndef DECAY_TEST_GRID_H
#define DECAY_TEST_GRID_H

#include <cmath>
#include <vector>

#include "decay_transition_kernel.h"

struct Grid {
  std::vector<double> q, dq;
};

inline GridView View(const Grid& g) {
  return GridView{g.q.data(), g.dq.data(), static_cast<int>(g.q.size())};
}

/** Log-spaced trapezoid grid from qmin to qmax, the daughters' shipped convention: half cells
 *  at the endpoints, so Sum dq[i] f[i] approximates the integral. */
inline Grid LogGrid(double qmin, double qmax, int n) {
  Grid g;
  g.q.resize(n);
  g.dq.resize(n);
  const double h = std::log(qmax / qmin) / (n - 1);
  for (int i = 0; i < n; ++i) {
    g.q[i] = qmin * std::exp(i * h);
  }
  g.dq[0] = 0.5 * (g.q[1] - g.q[0]);
  for (int i = 1; i < n - 1; ++i) {
    g.dq[i] = 0.5 * (g.q[i + 1] - g.q[i - 1]);
  }
  g.dq[n - 1] = 0.5 * (g.q[n - 1] - g.q[n - 2]);
  return g;
}

#endif
