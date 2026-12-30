/* NumericalJacobian, JacobianMatrix and IterationMatrix (include/numerical_jacobian.h).

   Until 2026-12-28 the numerical Jacobian learnt from its first calls which entries are zero, and then perturbed columns
   without a common row together. An entry can look like zero and not be: its effect is below the
   rounding error of the row, or its coupling is switched on later. Its effect was then divided by
   the increment of another column. In a neutrino isocurvature mode that made an entry -1.6e4
   instead of -0.013, and ndf15 never finished (#571). */

#include "numerical_jacobian.h"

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

/* The numerical Jacobian of a system, with what it learns between calls. */
class Numjac {
 public:
  explicit Numjac(const LinearSystem& system) : system_(system) {}

  /* Returns the number of evaluations of the right-hand side. */
  int Call(const std::vector<double>& y) {
    std::vector<double> f(kNeq, 0.);
    system_.Derivs(y.data(), f.data());
    auto derivs = [this](double /*t*/, double* state, double* dy) { system_.Derivs(state, dy); };
    return numerical_.Evaluate(derivs, 0., y.data(), f.data(), kAbsTol, &matrix_);
  }

  bool Sparse() const {
    return matrix_.is_sparse();
  }
  double Entry(int row, int col) const {
    return matrix_(row, col);
  }
  const JacobianMatrix& Matrix() const {
    return matrix_;
  }

 private:
  const LinearSystem& system_;
  JacobianMatrix matrix_{kNeq, JacobianMatrix::Storage::sparse_if_possible};
  NumericalJacobian numerical_{kNeq};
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
    const std::vector<double> y(kNeq, 1e-10);
    std::vector<double> f(kNeq, 0.);
    derivs(0., std::vector<double>(y).data(), f.data());
    JacobianMatrix matrix(kNeq, JacobianMatrix::Storage::sparse_if_possible);
    NumericalJacobian(kNeq).Evaluate(derivs, 0., y.data(), f.data(), kAbsTol, &matrix);
    assert((matrix(1, 4) != 0.) == (units > 1.));
  }
}

/* The matrix is sparse up to max(3 neq, neq^2 / 5) = 80 entries. At one more, the matrix becomes
   dense in the middle of a column, and stays so. */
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

/* (1 - h J) x = b and J v, sparse and dense, with a new h and with a new Jacobian. */
void test_iteration_matrix() {
  LinearSystem s = Decay();
  s.at(0, 19)    = 2.;
  s.at(19, 0)    = -3.;
  s.at(7, 3)     = 0.5;
  s.at(2, 11)    = 1.5;
  const std::vector<double> y(kNeq, 1.);
  Numjac numjac(s);
  IterationMatrix iteration;
  const auto check = [&](double h) {
    iteration.Factorise(numjac.Matrix(), h);
    std::vector<double> b(kNeq);
    std::vector<double> x(kNeq);
    std::vector<double> Jx(kNeq);
    for (int i = 0; i < kNeq; ++i) {
      b[i] = std::cos(1. + i);
    }
    iteration.Solve(b.data(), x.data());
    numjac.Matrix().Multiply(x.data(), Jx.data());
    for (int i = 0; i < kNeq; ++i) {
      assert(std::fabs(x[i] - h * Jx[i] - b[i]) < 1e-12);
    }
  };
  numjac.Call(y);
  check(0.1);
  check(0.7);  // the same pivots
  s.at(12, 5) = 4.;
  s.at(5, 12) = -4.;
  numjac.Call(y);
  check(0.7);
  assert(numjac.Sparse());
  for (int i = 0; i < kNeq; ++i) {
    for (int j = 0; j < i; ++j) {
      s.at(i, j) += 0.01 * (i + 2. * j);
    }
  }
  numjac.Call(y);
  assert(!numjac.Sparse());
  check(0.7);
  check(0.1);
}

/* One Jacobian and a step that shrinks, as when Newton's iterations keep failing. At h = 1 the pivots of
   variables 0 and 1 are their couplings, which vanish with h. Kept all the way down, as they were until
   2026-12-30, they left nothing of x[0] and x[1]: thermal axions with dcdm_wdm stopped with "Step size
   too small" in Newtonian gauge, where the metric couples variables by 1/k^2. */
void test_iteration_matrix_of_a_shrinking_step() {
  LinearSystem s = Decay();
  s.at(0, 1)     = 1e4;
  s.at(1, 0)     = -1e4;
  const std::vector<double> y(kNeq, 1.);
  Numjac numjac(s);
  numjac.Call(y);
  assert(numjac.Sparse());
  IterationMatrix iteration;
  for (double h = 1.; h > 1e-22; h *= 1e-3) {
    iteration.Factorise(numjac.Matrix(), h);
    std::vector<double> b(kNeq);
    std::vector<double> x(kNeq);
    std::vector<double> Jx(kNeq);
    for (int i = 0; i < kNeq; ++i) {
      b[i] = std::cos(1. + i);
    }
    iteration.Solve(b.data(), x.data());
    numjac.Matrix().Multiply(x.data(), Jx.data());
    for (int i = 0; i < kNeq; ++i) {
      assert(std::fabs(x[i] - h * Jx[i] - b[i]) < 1e-12);
    }
  }
}

/* One IterationMatrix for two Jacobians in turn: each is filled once, and their patterns and sizes
   differ. */
void test_iteration_matrix_of_two_jacobians() {
  IterationMatrix iteration;
  int shift = 0;
  for (const int n : {20, 20, 30}) {
    ++shift;
    JacobianMatrix matrix(n, JacobianMatrix::Storage::sparse_if_possible);
    matrix.BeginColumns();
    for (int col = 0; col < n; ++col) {
      std::vector<double> column(n, 0.);
      column[col]                = -1.;
      column[(col + shift) % n] += 2.;
      matrix.AppendColumn(column.data());
    }
    iteration.Factorise(matrix, 0.3);
    std::vector<double> b(n);
    std::vector<double> x(n);
    std::vector<double> Jx(n);
    for (int i = 0; i < n; ++i) {
      b[i] = std::cos(1. + i);
    }
    iteration.Solve(b.data(), x.data());
    matrix.Multiply(x.data(), Jx.data());
    for (int i = 0; i < n; ++i) {
      assert(std::fabs(x[i] - 0.3 * Jx[i] - b[i]) < 1e-12);
    }
  }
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
  test_iteration_matrix();
  test_iteration_matrix_of_a_shrinking_step();
  test_iteration_matrix_of_two_jacobians();
  test_ndf15_with_a_hidden_coupling();
  return 0;
}
