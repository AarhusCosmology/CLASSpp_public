/* DenseLu (include/dense_lu.h): the dense LU of ndf15, the shooting Newton and radau5.
   docs/superpowers/specs/2026-12-18-dense-lu-design.md */

#include "dense_lu.h"

#include <cassert>
#include <cmath>
#include <complex>
#include <cstdio>
#include <random>
#include <vector>

namespace {

using Complex = std::complex<double>;

/* |A x - b| / (|A| |x|), the backward error of a solve, in the infinity norm. */
template <typename T>
double Residual(const std::vector<T>& A, const std::vector<T>& x, const std::vector<T>& b) {
  const std::size_t n = b.size();
  double worst        = 0.0;
  double a_norm       = 0.0;
  double x_norm       = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    x_norm = std::max(x_norm, static_cast<double>(std::abs(x[i])));
  }
  for (std::size_t i = 0; i < n; ++i) {
    T sum      = -b[i];
    double row = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
      sum += A[i * n + j] * x[j];
      row += std::abs(A[i * n + j]);
    }
    a_norm = std::max(a_norm, row);
    worst  = std::max(worst, static_cast<double>(std::abs(sum)));
  }
  return worst / (a_norm * x_norm);
}

template <typename T>
std::vector<T> SolveWith(const std::vector<T>& A, std::vector<T> b, bool* ok) {
  const int n = static_cast<int>(b.size());
  DenseLu<T> lu(n);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      lu(i, j) = A[static_cast<std::size_t>(i) * n + j];
    }
  }
  *ok = lu.Factorise();
  if (*ok) {
    lu.Solve(b.data());
  }
  return b;
}

/* A 1 x 1 and a 2 x 2 system with exact answers. */
void test_small_exact() {
  bool ok       = false;
  const auto x1 = SolveWith<double>({4.0}, {2.0}, &ok);
  assert(ok && x1[0] == 0.5);
  /* [[2, 1], [1, 3]] x = [3, 5]: x = [0.8, 1.4]. */
  const auto x2 = SolveWith<double>({2.0, 1.0, 1.0, 3.0}, {3.0, 5.0}, &ok);
  assert(ok && std::fabs(x2[0] - 0.8) < 1e-15 && std::fabs(x2[1] - 1.4) < 1e-15);
}

/* A zero on the diagonal: only pivoting gets past it. */
void test_needs_pivoting() {
  bool ok = false;
  /* [[0, 1, 0], [1, 0, 0], [0, 0, 2]] x = [1, 2, 4]: x = [2, 1, 2]. */
  const auto x = SolveWith<double>({0, 1, 0, 1, 0, 0, 0, 0, 2}, {1, 2, 4}, &ok);
  assert(ok && x[0] == 2.0 && x[1] == 1.0 && x[2] == 2.0);
}

/* Rows at scales 1e12 apart: equilibration picks the pivot by size within a row's own
   units, and the solve stays backward stable. */
void test_rows_of_different_scales() {
  const int n = 6;
  std::mt19937 gen(7);
  std::normal_distribution<double> g;
  std::vector<double> A(n * n);
  std::vector<double> b(n);
  for (int i = 0; i < n; ++i) {
    const double scale = std::pow(10.0, 12.0 * (i % 2));
    for (int j = 0; j < n; ++j) {
      A[i * n + j] = scale * (g(gen) + (i == j ? 3.0 : 0.0));
    }
    b[i] = scale * g(gen);
  }
  bool ok      = false;
  const auto x = SolveWith(A, b, &ok);
  assert(ok);
  /* Each row against its own scale. */
  for (int i = 0; i < n; ++i) {
    double sum = -b[i];
    double row = 0.0;
    for (int j = 0; j < n; ++j) {
      sum += A[i * n + j] * x[j];
      row += std::fabs(A[i * n + j] * x[j]);
    }
    assert(std::fabs(sum) < 1e-13 * row);
  }
}

/* An exactly singular matrix is reported, not factorised with a made-up pivot. */
void test_singular() {
  bool ok = true;
  SolveWith<double>({1, 2, 2, 4}, {1, 1}, &ok);
  assert(!ok);
  ok = true;
  SolveWith<double>({1, 2, 0, 0}, {1, 1}, &ok); /* a zero row */
  assert(!ok);
}

/* Random dense systems: backward stable at the sizes ndf15 and radau5 see. */
void test_random_real_and_complex() {
  for (int n : {3, 30, 200}) {
    std::mt19937 gen(n);
    std::normal_distribution<double> g;
    std::vector<double> A(static_cast<std::size_t>(n) * n);
    std::vector<double> b(n);
    for (auto& v : A) {
      v = g(gen);
    }
    for (auto& v : b) {
      v = g(gen);
    }
    bool ok      = false;
    const auto x = SolveWith(A, b, &ok);
    assert(ok);
    const double r = Residual(A, x, b);
    std::printf("real n = %d: backward error %.1e\n", n, r);
    assert(r < 1e-14);

    /* radau5's complex system, (alpha + i beta)/h - J with J real. */
    std::vector<Complex> Ac(A.size());
    std::vector<Complex> bc(n);
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        Ac[static_cast<std::size_t>(i) * n + j] = (i == j ? Complex(2.68, 3.05) : Complex(0.0)) -
                                                  A[static_cast<std::size_t>(i) * n + j];
      }
      bc[i] = Complex(b[i], g(gen));
    }
    const auto xc = SolveWith(Ac, bc, &ok);
    assert(ok);
    const double rc = Residual(Ac, xc, bc);
    std::printf("complex n = %d: backward error %.1e\n", n, rc);
    assert(rc < 1e-14);
  }
}

/* One factorisation serves many right-hand sides. */
void test_factorise_once_solve_many() {
  const int n                 = 4;
  const std::vector<double> A = {4, 1, 0, 0, 1, 4, 1, 0, 0, 1, 4, 1, 0, 0, 1, 4};
  DenseLu<double> lu(n);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      lu(i, j) = A[i * n + j];
    }
  }
  assert(lu.Factorise());
  for (int k = 0; k < n; ++k) {
    std::vector<double> e(n, 0.0);
    e[k]                  = 1.0;
    std::vector<double> x = e;
    lu.Solve(x.data());
    assert(Residual(A, x, e) < 1e-15);
  }
}

}  // namespace

int main() {
  test_small_exact();
  test_needs_pivoting();
  test_rows_of_different_scales();
  test_singular();
  test_random_real_and_complex();
  test_factorise_once_solve_many();
  std::printf("dense_lu_test: all passed\n");
  return 0;
}
