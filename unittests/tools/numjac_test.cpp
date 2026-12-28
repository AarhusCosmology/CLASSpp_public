/* numjac, the numerical Jacobian of ndf15 (tools/evolver_ndf15.cpp).

   Until 2026-12-28 it learnt from its first calls which entries are zero, and then perturbed columns
   without a common row together. An entry can look like zero and not be: its effect is below the
   rounding error of the row, or its coupling is switched on later. Its effect was then divided by
   the increment of another column. In a neutrino isocurvature mode that made an entry -1.6e4
   instead of -0.013, and ndf15 never finished (#571). */

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <vector>

#include "evolver_ndf15.h"

namespace {

constexpr int kNeq       = 20;
constexpr double kAbsTol = 1e-15;

struct LinearSystem {
  std::vector<double> A = std::vector<double>(kNeq * kNeq, 0.);
  double at(int row, int col) const {
    return A[row * kNeq + col];
  }
  double& at(int row, int col) {
    return A[row * kNeq + col];
  }

  void Derivs(const double* y, double* dy) const {
    for (int i = 0; i < kNeq; ++i) {
      dy[i] = 0.;
      for (int j = 0; j < kNeq; ++j) {
        dy[i] += A[i * kNeq + j] * y[j];
      }
    }
  }
};

/* What numjac keeps between calls, and the Jacobian of its last one. */
class Numjac {
 public:
  explicit Numjac(const LinearSystem& system) : system_(system) {
    initialize_jacobian(&jac_, kNeq);
    initialize_numjac_workspace(&workspace_, kNeq);
  }

  /* Returns the number of evaluations of the right-hand side. */
  int Call(const std::vector<double>& y) {
    std::vector<double> y1(kNeq + 1, 0.);
    std::vector<double> f1(kNeq + 1, 0.);
    std::copy(y.begin(), y.end(), y1.begin() + 1);
    system_.Derivs(y1.data() + 1, f1.data() + 1);
    auto derivs = [this](double /*t*/, double* state, double* dy) { system_.Derivs(state, dy); };
    int evaluations = 0;
    numjac(derivs, 0., y1.data(), f1.data(), &jac_, &workspace_, kAbsTol, kNeq, &evaluations);
    return evaluations;
  }

  bool Sparse() const {
    return jac_.use_sparse != 0;
  }

  double Entry(int row, int col) const {
    if (!Sparse()) {
      return jac_.dfdy[row + 1][col + 1];
    }
    for (int p = jac_.spJ->Ap[col]; p < jac_.spJ->Ap[col + 1]; ++p) {
      if (jac_.spJ->Ai[p] == row) {
        return jac_.xjac[p];
      }
    }
    return 0.;
  }

 private:
  const LinearSystem& system_;
  struct jacobian jac_;
  struct numjac_workspace workspace_;
};

/* Every entry, and one evaluation per column. */
void CheckExact(Numjac& numjac, const LinearSystem& s, const std::vector<double>& y) {
  assert(numjac.Call(y) == kNeq);
  for (int row = 0; row < kNeq; ++row) {
    for (int col = 0; col < kNeq; ++col) {
      assert(std::fabs(numjac.Entry(row, col) - s.at(row, col)) < 1e-6);
    }
  }
}

LinearSystem Decay() {
  LinearSystem s;
  for (int i = 0; i < kNeq; ++i) {
    s.at(i, i) = -1.;
  }
  return s;
}

/* Row 6 has a term of order one, whose rounding error hides column 2 until y[2] has grown. */
void test_hidden_by_rounding() {
  LinearSystem s = Decay();
  s.at(2, 0)     = 1.;
  s.at(6, 0)     = 1.;
  s.at(6, 2)     = -4.5e-4;
  s.at(6, 5)     = -0.013;
  std::vector<double> y(kNeq, 1e-12);
  y[0] = 1.;
  y[5] = 1e-3;
  Numjac numjac(s);
  for (int call = 0; call < 8; ++call) {
    numjac.Call(y);
  }
  assert(numjac.Entry(6, 2) == 0.);  // hidden: the premise of the test
  y[2] = 1.;
  numjac.Call(y);
  assert(std::fabs(numjac.Entry(6, 5) + 0.013) < 1e-3);
  assert(std::fabs(numjac.Entry(6, 2) + 4.5e-4) < 1e-5);
}

/* A coupling that is off at first: a source that moves over a momentum grid. */
void test_switched_on_later() {
  LinearSystem s = Decay();
  s.at(6, 5)     = 0.5;
  const std::vector<double> y(kNeq, 1.);
  Numjac numjac(s);
  for (int call = 0; call < 8; ++call) {
    CheckExact(numjac, s, y);
  }
  s.at(9, 5) = 3.;
  s.at(9, 2) = 2.;
  CheckExact(numjac, s, y);
  assert(numjac.Sparse());
}

/* A difference in the last bits of a large row, over a tiny increment, is no entry. */
void test_rounding_noise_is_no_entry() {
  for (const double units : {1., 1e6}) {
    auto derivs = [units](double /*t*/, double* y, double* dy) {
      for (int i = 0; i < kNeq; ++i) {
        dy[i] = -y[i];
      }
      dy[1] = 1e30;
      if (y[4] != 1e-10) {
        dy[1] += units * 1.5e14;  // the last bit of 1e30 is worth 1.4e14
      }
    };
    struct jacobian jac;
    struct numjac_workspace workspace;
    initialize_jacobian(&jac, kNeq);
    initialize_numjac_workspace(&workspace, kNeq);
    std::vector<double> y(kNeq + 1, 1e-10);
    std::vector<double> f(kNeq + 1, 0.);
    derivs(0., y.data() + 1, f.data() + 1);
    int evaluations = 0;
    numjac(derivs, 0., y.data(), f.data(), &jac, &workspace, kAbsTol, kNeq, &evaluations);
    bool found = false;
    for (int p = jac.spJ->Ap[4]; p < jac.spJ->Ap[5]; ++p) {
      found = found || jac.spJ->Ai[p] == 1;
    }
    assert(found == (units > 1.));
  }
}

/* The matrix is sparse up to max(3 neq, neq^2 / 5) = 80 entries. At one more, numjac goes over to the
   dense matrix in the middle of a column, and stays with it. */
void test_too_many_entries_for_sparse() {
  LinearSystem s = Decay();
  int entries    = kNeq;
  for (int col = 0; col < kNeq; ++col) {
    for (int row = 0; row < kNeq && entries < 80; row += 3) {
      if (row != col) {
        s.at(row, col) = 0.25 + 0.01 * row - 0.02 * col;
        ++entries;
      }
    }
  }
  assert(entries == 80);
  const std::vector<double> y(kNeq, 1.);
  Numjac numjac(s);
  CheckExact(numjac, s, y);
  assert(numjac.Sparse());
  s.at(1, 12) = 0.7;
  CheckExact(numjac, s, y);
  assert(!numjac.Sparse());
  s.at(1, 12) = 0.;
  CheckExact(numjac, s, y);
  assert(!numjac.Sparse());
}

/* ndf15 with a coupling hidden by rounding. y[2] starts at 0, where numjac raises its increment to
   0.1 since nothing moves, and then grows by many decades; y[6] is small and has a term in y[2]. The
   stiff y[10] asks for Jacobians while y[2] is still tiny. With columns perturbed together the step
   collapsed: 2276 steps instead of 324. */
void test_ndf15_with_a_hidden_coupling() {
  auto derivs = [](double t, double* y, double* dy) {
    for (int i = 0; i < kNeq; ++i) {
      dy[i] = -y[i];
    }
    dy[0]  = -0.01 * y[0];
    dy[2]  = 3. * std::exp(3. * (t - 12.)) * y[0];
    dy[5]  = 1e-12 * y[0] * (2. + std::cos(t));
    dy[6]  = 1e-12 * y[0] + 1e-13 * y[2] - 0.01 * y[5] - y[6];
    dy[10] = -1e3 * std::exp(5. * t) * (y[10] - y[0]);
  };
  auto output = [](double /*t*/, const double* /*y*/, const double* /*dy*/, int /*index*/) {};
  std::vector<double> y(kNeq, 1.);
  y[2]                        = 0.;
  y[5]                        = 1e-12;
  y[6]                        = 1e-12;
  const std::vector<double> x = {0., 14.};
  const std::vector<int> used(kNeq, 1);
  EvolverStats stats;
  EvolverOptions options;
  options.rtol            = 1e-5;
  options.x_sampling      = x.data();
  options.x_sampling_size = 2;
  options.used_in_output  = used.data();
  options.output          = output;
  options.stats           = &stats;
  evolver_ndf15(derivs, x[0], x[1], y.data(), kNeq, options);
  std::printf("ndf15: %d steps, y[6] = %.5e\n", static_cast<int>(stats.steps_accepted), y[6]);
  assert(stats.steps_accepted < 700);
  /* Reference: the same system at rtol = 1e-8. */
  assert(std::fabs(y[2] / 351.90 - 1.) < 1e-3);
  assert(std::fabs(y[6] / 9.440e-12 - 1.) < 1e-3);
}

}  // namespace

int main() {
  test_hidden_by_rounding();
  test_switched_on_later();
  test_rounding_noise_is_no_entry();
  test_too_many_entries_for_sparse();
  test_ndf15_with_a_hidden_coupling();
  return 0;
}
