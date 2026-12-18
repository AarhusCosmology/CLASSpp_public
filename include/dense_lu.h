#ifndef CLASS_DENSE_LU_H
#define CLASS_DENSE_LU_H

/** @file dense_lu.h A dense LU factorisation with partial pivoting, for real and complex
 *  matrices.
 *
 *  Design: docs/superpowers/specs/2026-12-18-dense-lu-design.md
 *
 *  The caller fills the n x n matrix (row-major, through operator() or data()), calls
 *  Factorise once, and then Solve as often as it needs. The rows are equilibrated (each
 *  divided by its largest entry) before the factorisation, so that partial pivoting picks
 *  the pivot by size rather than by the units of a row; this matters when the variables
 *  of a system are carried at very different scales. The elimination is right-looking
 *  with a contiguous inner loop over a row, which the compiler vectorises.
 *
 *  It replaces the Crout routine ndf15 used (ludcmp/lubksb, 1-indexed row pointers). At
 *  equal accuracy it factorises as fast at n = 3 to 5 and up to 4.3 times faster at
 *  n = 543 (2.1 times with -ffast-math), and solves as fast (Apple M3 Pro, 2026-12-18).
 *
 *  An exactly singular matrix (a column with no non-zero pivot left) makes Factorise
 *  return false. The Crout routine replaced such a pivot by a tiny number and went on;
 *  here the caller decides, and every caller in CLASS++ stops. */

#include <algorithm>
#include <complex>
#include <cstddef>
#include <vector>

template <typename T>
class DenseLu {
 public:
  DenseLu() = default;
  explicit DenseLu(int n) {
    Resize(n);
  }

  /** Room for an n x n matrix. The contents are undefined until the caller fills them. */
  void Resize(int n) {
    n_ = static_cast<std::size_t>(n);
    a_.assign(n_ * n_, T(0.0));
    scale_.assign(n_, 1.0);
    pivot_.assign(n_, 0);
  }
  int size() const {
    return static_cast<int>(n_);
  }

  /** The matrix to factorise, row-major: entry (i, j) is data()[i * n + j]. After
   *  Factorise it holds the factors. */
  T* data() {
    return a_.data();
  }
  T& operator()(int i, int j) {
    return a_[static_cast<std::size_t>(i) * n_ + static_cast<std::size_t>(j)];
  }

  /** Factorise the matrix in place. Returns false if it is exactly singular. */
  bool Factorise() {
    const std::size_t n = n_;
    for (std::size_t i = 0; i < n; ++i) {
      T* row         = &a_[i * n];
      double largest = 0.0;
      for (std::size_t j = 0; j < n; ++j) {
        largest = std::max(largest, static_cast<double>(std::abs(row[j])));
      }
      scale_[i] = largest > 0.0 ? 1.0 / largest : 1.0;
      for (std::size_t j = 0; j < n; ++j) {
        row[j] *= scale_[i];
      }
    }
    for (std::size_t k = 0; k < n; ++k) {
      std::size_t p  = k;
      double biggest = std::abs(a_[k * n + k]);
      for (std::size_t i = k + 1; i < n; ++i) {
        const double size = std::abs(a_[i * n + k]);
        if (size > biggest) {
          biggest = size;
          p       = i;
        }
      }
      if (!(biggest > 0.0)) {
        return false;
      }
      pivot_[k] = p;
      if (p != k) {
        std::swap_ranges(a_.begin() + static_cast<std::ptrdiff_t>(k * n),
                         a_.begin() + static_cast<std::ptrdiff_t>((k + 1) * n),
                         a_.begin() + static_cast<std::ptrdiff_t>(p * n));
      }
      const T inverse_pivot = T(1.0) / a_[k * n + k];
      const T* row_k        = &a_[k * n];
      for (std::size_t i = k + 1; i < n; ++i) {
        T* row_i       = &a_[i * n];
        const T factor = row_i[k] * inverse_pivot;
        row_i[k]       = factor;
        for (std::size_t j = k + 1; j < n; ++j) {
          row_i[j] -= factor * row_k[j];
        }
      }
    }
    return true;
  }

  /** b <- A^-1 b, with A the matrix given to the last Factorise. */
  void Solve(T* b) const {
    const std::size_t n = n_;
    for (std::size_t i = 0; i < n; ++i) {
      b[i] *= scale_[i];
    }
    for (std::size_t k = 0; k < n; ++k) {
      const std::size_t p = pivot_[k];
      if (p != k) {
        std::swap(b[k], b[p]);
      }
    }
    for (std::size_t i = 1; i < n; ++i) {
      T sum          = b[i];
      const T* row_i = &a_[i * n];
      for (std::size_t j = 0; j < i; ++j) {
        sum -= row_i[j] * b[j];
      }
      b[i] = sum;
    }
    for (std::size_t i = n; i-- > 0;) {
      T sum          = b[i];
      const T* row_i = &a_[i * n];
      for (std::size_t j = i + 1; j < n; ++j) {
        sum -= row_i[j] * b[j];
      }
      b[i] = sum / row_i[i];
    }
  }

 private:
  std::size_t n_ = 0;
  std::vector<T> a_;                // the matrix, then its factors, row-major
  std::vector<double> scale_;       // 1 / the largest entry of each row
  std::vector<std::size_t> pivot_;  // the row swapped into place k
};

#endif  // CLASS_DENSE_LU_H
