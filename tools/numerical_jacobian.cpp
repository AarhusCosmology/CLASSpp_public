#include "numerical_jacobian.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>

#include "common.h"
#include "nonfinite.h"

namespace {

constexpr int kLargestAlwaysDense = 15;

int MostNonZeros(int n) {
  return static_cast<int>(std::max(3.0 * n, 0.20 * n * n));
}

/* Limits of the increments and of what a difference is worth, from MATLAB's numjac. */
constexpr double kEps              = 1e-16;
const double kLostInRounding       = std::pow(kEps, 0.875);
const double kSmallDifference      = std::pow(kEps, 0.75);
const double kLargeDifference      = std::pow(kEps, 0.25);
const double kSmallestIncrement    = std::pow(kEps, 0.78);
constexpr double kLargestIncrement = 0.1;
constexpr double kFirstIncrement   = 1.490116119384765597872e-8; /* sqrt(DBL_EPSILON) */
constexpr double kNoDifference     = 1e-50;
/* Differences up to this many units in the last place of a row count as zero. */
constexpr double kRoundingUnits = 4.;

/* A pivot of the sparse factorisation is at least this fraction of the largest entry it could be. */
constexpr double kPivotTolerance = 1e-3;

/* Stops the run when v has a NaN or Inf. probed < 0 means v is the state (what = "y") or its
   derivative (what = "dy"); otherwise v is the derivative at the finite-difference point
   y + del*e_probed. A NaN would pass every comparison below as a small difference. */
void StopIfNonFinite(
    const double* v, int n, double x, const char* what, int probed = -1, double del = 0.) {
  const int bad = FirstNonFinite(v, n);
  if (bad < 0) {
    return;
  }
  if (probed < 0) {
    class_stop(
        "numerical Jacobian: non-finite %s[%d]=%e at x=%e. Something upstream produced "
        "NaN/Inf.",
        what,
        bad,
        v[bad],
        x);
  }
  class_stop(
      "numerical Jacobian: non-finite dy[%d]=%e at x=%e when probing the column of y[%d] "
      "(step %e). The state and its derivative are finite; the right-hand side is not, one "
      "finite-difference step away from it.",
      bad,
      v[bad],
      x,
      probed,
      del);
}

/* One column of the differences f(y + del e_j) - f(y), and its largest entry. */
struct ColumnProbe {
  double del;     /* the increment */
  double size;    /* |largest difference| */
  double f_moved; /* |f(y + del e_j)| in its row */
  double f_here;  /* |f(y)| in its row */
};

/* No two fillings of any matrix share a revision, so that an IterationMatrix cannot take one Jacobian
   for another. */
long long NextRevision() {
  static std::atomic<long long> last{0};
  return ++last;
}

/** Appends row to rows[0..count-1] unless it is already there. */
void AppendIfAbsent(int row, int* rows, int& count) {
  if (std::find(rows, rows + count, row) == rows + count) {
    rows[count++] = row;
  }
}

}  // namespace

/* ---- JacobianMatrix ------------------------------------------------------------------ */

JacobianMatrix::JacobianMatrix(int n, Storage storage) : n_(n) {
  if (storage == Storage::sparse_if_possible && n > kLargestAlwaysDense) {
    sparse_ = std::make_unique<sp_mat>(n, n, MostNonZeros(n));
  }
  else {
    GoDense();
  }
}

void JacobianMatrix::GoDense() {
  dense_.assign(static_cast<std::size_t>(n_) * n_, 0.0);
  if (is_sparse()) {
    for (int col = 0; col < columns_; ++col) {
      for (int k = sparse_->Ap[col]; k < sparse_->Ap[col + 1]; ++k) {
        dense_[sparse_->Ai[k] * n_ + col] = sparse_->Ax[k];
      }
    }
    sparse_.reset();
  }
}

double* JacobianMatrix::FillDense() {
  if (is_sparse()) {
    GoDense();
  }
  revision_ = NextRevision();
  return dense_.data();
}

void JacobianMatrix::BeginColumns() {
  columns_  = 0;
  revision_ = NextRevision();
  if (is_sparse()) {
    sparse_->Ap[0] = 0;
  }
}

void JacobianMatrix::AppendColumn(const double* column) {
  const int col = columns_;
  if (is_sparse()) {
    int nz = sparse_->Ap[col];
    for (int row = 0; row < n_; ++row) {
      if (row != col && column[row] == 0.0) {
        continue;
      }
      if (nz == sparse_->maxnz) {
        GoDense();
        break;
      }
      sparse_->Ai[nz] = row;
      sparse_->Ax[nz] = column[row];
      ++nz;
    }
    if (is_sparse()) {
      sparse_->Ap[col + 1] = nz;
    }
  }
  if (!is_sparse()) {
    for (int row = 0; row < n_; ++row) {
      dense_[row * n_ + col] = column[row];
    }
  }
  ++columns_;
}

double JacobianMatrix::operator()(int row, int col) const {
  if (!is_sparse()) {
    return dense_[row * n_ + col];
  }
  for (int k = sparse_->Ap[col]; k < sparse_->Ap[col + 1]; ++k) {
    if (sparse_->Ai[k] == row) {
      return sparse_->Ax[k];
    }
  }
  return 0.0;
}

void JacobianMatrix::Multiply(const double* v, double* out) const {
  std::fill(out, out + n_, 0.0);
  if (is_sparse()) {
    for (int col = 0; col < n_; ++col) {
      for (int k = sparse_->Ap[col]; k < sparse_->Ap[col + 1]; ++k) {
        out[sparse_->Ai[k]] += sparse_->Ax[k] * v[col];
      }
    }
    return;
  }
  for (int row = 0; row < n_; ++row) {
    for (int col = 0; col < n_; ++col) {
      out[row] += dense_[row * n_ + col] * v[col];
    }
  }
}

/* ---- NumericalJacobian --------------------------------------------------------------- */

NumericalJacobian::NumericalJacobian(int n)
    : n_(n), relative_increment_(n, kFirstIncrement), y_moved_(n), f_moved_(n), column_(n) {}

int NumericalJacobian::Evaluate(EvolverDerivs derivs,
                                double x,
                                const double* y,
                                const double* f,
                                double abstol,
                                JacobianMatrix* jacobian) {
  StopIfNonFinite(y, n_, x, "y");
  StopIfNonFinite(f, n_, x, "dy");

  int evaluations = 0;
  std::copy(y, y + n_, y_moved_.begin());

  /* Evaluates the function at y + del e_j. The increment points into the region. */
  const auto probe = [&](int j, double del) {
    del         = f[j] >= 0.0 ? std::fabs(del) : -std::fabs(del);
    y_moved_[j] = y[j] + del;
    derivs(x, y_moved_.data(), f_moved_.data());
    ++evaluations;
    y_moved_[j] = y[j];
    StopIfNonFinite(f_moved_.data(), n_, x, "dy", j, del);
    int largest = 0;
    double size = 0.0;
    for (int i = 0; i < n_; ++i) {
      const double difference = std::fabs(f_moved_[i] - f[i]);
      if (difference >= size) {
        size    = difference;
        largest = i;
      }
    }
    return ColumnProbe{del, size, std::fabs(f_moved_[largest]), std::fabs(f[largest])};
  };
  /* A difference within the rounding error of its row says nothing about the entry, and divided by
     a tiny increment it can be anything: one bit of a row of size 1e30 over an increment of 1e-18
     was an entry of -2e32, which threw the state away when its column first needed a correction,
     1193 steps later (dcdm_wdm at 32 momenta). */
  const auto fill_column = [&](double del) {
    for (int i = 0; i < n_; ++i) {
      const double difference = f_moved_[i] - f[i];
      const double rounding   = kRoundingUnits * std::numeric_limits<double>::epsilon() *
                                std::max(std::fabs(f_moved_[i]), std::fabs(f[i]));
      column_[i]              = std::fabs(difference) <= rounding ? 0.0 : difference / del;
    }
  };

  jacobian->BeginColumns();
  for (int j = 0; j < n_; ++j) {
    double& relative    = relative_increment_[j];
    const double yscale = std::max(std::fabs(y[j]), abstol);
    double del          = (y[j] + relative * yscale) - y[j];
    while (del == 0.0) {
      if (relative >= kLargestIncrement) {
        del = abstol;
        break;
      }
      relative = std::min(100 * relative, kLargestIncrement);
      del      = (y[j] + relative * yscale) - y[j];
    }
    const ColumnProbe first = probe(j, del);
    fill_column(first.del);

    /* If the largest difference is so small that the column might be just roundoff error, try a
       bigger increment. */
    const double larger     = std::min(std::sqrt(relative), kLargestIncrement);
    const double larger_del = (y[j] + larger * yscale) - y[j];
    if (first.size < kNoDifference &&
        first.size <= kLostInRounding * std::max(first.f_moved, first.f_here) &&
        larger != relative && larger_del != 0.0) {
      const ColumnProbe second = probe(j, larger_del);
      if (second.size * std::fabs(second.del) * larger >= first.size * std::fabs(first.del)) {
        /* The new difference is more significant: use the column computed with it, and adjust the
           increment of the next call. */
        fill_column(second.del);
        const double scale = std::max(second.f_moved, second.f_here);
        if (second.size <= kSmallDifference * scale) {
          relative = std::min(10 * larger, kLargestIncrement);
        }
        else if (second.size > kLargeDifference * scale) {
          relative = std::max(0.1 * larger, kSmallestIncrement);
        }
        else {
          relative = larger;
        }
      }
    }
    jacobian->AppendColumn(column_.data());
  }
  return evaluations;
}

/* ---- IterationMatrix ----------------------------------------------------------------- */

void IterationMatrix::Factorise(const JacobianMatrix& jacobian, double h_gamma) {
  const bool new_jacobian = jacobian.revision() != revision_;
  revision_               = jacobian.revision();
  n_                      = jacobian.size();
  sparse_                 = jacobian.is_sparse();
  if (sparse_) {
    FactoriseSparse(jacobian.sparse(), new_jacobian, h_gamma);
    return;
  }
  if (dense_lu_.size() != n_) {
    dense_lu_.Resize(n_);
  }
  const std::vector<double>& J = jacobian.dense();
  double* a                    = dense_lu_.data();
  for (std::size_t k = 0; k < J.size(); ++k) {
    a[k] = -h_gamma * J[k];
  }
  for (int i = 0; i < n_; ++i) {
    dense_lu_(i, i) += 1.0;
  }
  class_test(!dense_lu_.Factorise(),
             "the iteration matrix 1 - h J is singular (h gamma = %g)",
             h_gamma);
}

void IterationMatrix::FactoriseSparse(const sp_mat& jacobian, bool new_jacobian, double h_gamma) {
  if (matrix_ == nullptr || matrix_->ncols != n_) {
    matrix_    = std::make_unique<sp_mat>(n_, n_, jacobian.maxnz);
    sparse_lu_ = std::make_unique<sp_num>(n_);
    symmetric_columns_.resize(n_ + 1);
    symmetric_rows_.resize(12 * jacobian.maxnz / 5);
  }
  if (new_jacobian) {
    const int nz = jacobian.Ap[n_];
    std::copy(jacobian.Ap.begin(), jacobian.Ap.end(), matrix_->Ap.begin());
    std::copy(jacobian.Ai.begin(), jacobian.Ai.begin() + nz, matrix_->Ai.begin());
  }
  for (int col = 0; col < n_; ++col) {
    for (int k = matrix_->Ap[col]; k < matrix_->Ap[col + 1]; ++k) {
      matrix_->Ax[k] = (matrix_->Ai[k] == col ? 1.0 : 0.0) - h_gamma * jacobian.Ax[k];
    }
  }
  if (new_jacobian) {
    OrderColumns();
  }
  /* The old pivots are good enough for almost every new h_gamma. But one that is not on the diagonal
     vanishes with h_gamma, and dividing by it leaves only rounding errors when the step shrinks a lot. */
  if (new_jacobian || !sp_refactor(sparse_lu_.get(), matrix_.get(), kPivotTolerance)) {
    class_test(!sp_ludcmp(sparse_lu_.get(), matrix_.get(), kPivotTolerance),
               "Failure in sp_ludcmp. Possibly singular matrix!");
  }
}

/* The ordering of the columns that keeps the factors sparse, from the pattern of J + J^T without
   the diagonal. */
void IterationMatrix::OrderColumns() {
  const int* Ap = matrix_->Ap.data();
  const int* Ai = matrix_->Ai.data();
  int* Cp       = symmetric_columns_.data();
  int* Ci       = symmetric_rows_.data();
  /* The rows of each column are collected in xi, which the factorisation only fills afterwards.
     At first, Cp[j+1] is the number of rows in column j. */
  std::vector<int*>& rows = sparse_lu_->xi;
  std::fill(Cp, Cp + n_ + 1, 0);
  for (int j = 0; j < n_; ++j) {
    for (int k = Ap[j]; k < Ap[j + 1]; ++k) {
      if (Ai[k] != j) {
        AppendIfAbsent(Ai[k], rows[j], Cp[j + 1]);
        AppendIfAbsent(j, rows[Ai[k]], Cp[Ai[k] + 1]);
      }
    }
  }
  int nz = 0;
  for (int j = 0; j < n_; ++j) {
    for (int k = 0; k < Cp[j + 1]; ++k) {
      Ci[nz++] = rows[j][k];
    }
    Cp[j + 1] += Cp[j];
  }
  sp_amd(Cp,
         Ci,
         n_,
         static_cast<int>(symmetric_rows_.size()),
         sparse_lu_->q.data(),
         sparse_lu_->wamd.data());
}

void IterationMatrix::Solve(const double* b, double* x) {
  if (sparse_) {
    sp_lusolve(sparse_lu_.get(), b, x);
    return;
  }
  std::copy(b, b + n_, x);
  dense_lu_.Solve(x);
}
