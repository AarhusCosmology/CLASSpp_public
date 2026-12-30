#ifndef CLASS_NUMERICAL_JACOBIAN_H
#define CLASS_NUMERICAL_JACOBIAN_H

/** @file numerical_jacobian.h The Jacobian of the implicit evolvers: the matrix, its finite
 *  differences, and the iteration matrix 1 - h gamma J of ndf15.
 *
 *  Design: docs/superpowers/specs/2026-12-28-numerical-jacobian-design.md
 *
 *  Rows, columns and variables count from 0. */

#include <memory>
#include <vector>

#include "dense_lu.h"
#include "evolver_options.h"
#include "sparse.h"

/** The Jacobian J[i][j] = df_i/dy_j. It is sparse while at most max(3 n, n^2 / 5) entries are
 *  non-zero, and dense from the first time there are more. */
class JacobianMatrix {
 public:
  enum class Storage { dense, sparse_if_possible };

  /** Up to 15 equations the matrix is always dense. */
  JacobianMatrix(int n, Storage storage);

  int size() const {
    return n_;
  }
  bool is_sparse() const {
    return sparse_ != nullptr;
  }

  /** To fill it at once: dense from here on, n x n and row-major. */
  double* FillDense();
  /** To fill it column by column, in order: BeginColumns, then AppendColumn n times. */
  void BeginColumns();
  void AppendColumn(const double* column);

  /** The dense matrix, row-major. Only if !is_sparse(). */
  const std::vector<double>& dense() const {
    return dense_;
  }
  /** The sparse matrix; every diagonal entry is in it, also if zero. Only if is_sparse(). */
  const sp_mat& sparse() const {
    return *sparse_;
  }
  /** Changes whenever the matrix is filled, and differs from that of every other matrix. */
  long long revision() const {
    return revision_;
  }

  double operator()(int row, int col) const;
  /** out = J v */
  void Multiply(const double* v, double* out) const;

 private:
  void GoDense();

  int n_;
  int columns_        = 0; /* filled so far */
  long long revision_ = 0;
  std::vector<double> dense_;
  std::unique_ptr<sp_mat> sparse_;
};

/** The Jacobian by forward differences, one evaluation of the right-hand side per column. After
 *  the numjac of MATLAB's ODE suite (Shampine & Reichelt, SIAM J. Sci. Comput. 18, 1997).
 *
 *  Until 2026-12-28 columns that seemed to have no row in common were perturbed together. What
 *  seemed so could be wrong: a coupling below the rounding error of its row looked like a zero,
 *  and its effect was later charged to another column of the group, divided by an increment that
 *  could be many decades smaller. In a neutrino isocurvature mode ndf15 then never finished
 *  (#571), and in small test systems Newton's iterations converged to a wrong result. Without the
 *  groups 95 runs (every model) take 0.4% more evaluations and no more time. */
class NumericalJacobian {
 public:
  explicit NumericalJacobian(int n);

  /** Fills jacobian at (x, y), where the right-hand side is f. abstol is the size below which a
   *  variable counts as zero. Returns the number of evaluations of derivs. */
  int Evaluate(EvolverDerivs derivs,
               double x,
               const double* y,
               const double* f,
               double abstol,
               JacobianMatrix* jacobian);

 private:
  int n_;
  std::vector<double> relative_increment_; /* of each variable, learnt from earlier calls */
  std::vector<double> y_moved_;
  std::vector<double> f_moved_;
  std::vector<double> column_;
};

/** The matrix 1 - h_gamma J of ndf15's Newton iterations and its LU factors, sparse or dense as
 *  the Jacobian is. The sparse factorisation orders the columns once per Jacobian. When only h_gamma
 *  changes it also reuses the pivots, unless one of them has become too small. */
class IterationMatrix {
 public:
  void Factorise(const JacobianMatrix& jacobian, double h_gamma);
  /** x = (1 - h_gamma J)^-1 b */
  void Solve(const double* b, double* x);

 private:
  void FactoriseSparse(const sp_mat& jacobian, bool new_jacobian, double h_gamma);
  void OrderColumns();

  int n_              = 0;
  long long revision_ = 0; /* of the Jacobian that was factorised last */
  bool sparse_        = false;
  DenseLu<double> dense_lu_;
  std::unique_ptr<sp_mat> matrix_;
  std::unique_ptr<sp_num> sparse_lu_;
  std::vector<int> symmetric_columns_; /* the pattern of J + J^T */
  std::vector<int> symmetric_rows_;
};

#endif  // CLASS_NUMERICAL_JACOBIAN_H
