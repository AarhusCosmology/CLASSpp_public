#pragma once

/** @file cubic_spline.h Evaluation of a cubic spline whose second derivatives come from
 *  array_spline_table_lines or array_spline_table_columns (arrays.h). */

#include <algorithm>
#include <vector>

/** The interval [x[lo], x[lo + 1]] that holds v, for strictly increasing x of size n,
 *  clamped to the first and last intervals. */
inline int SplineInterval(const std::vector<double>& x, double v) {
  const auto it = std::upper_bound(x.begin(), x.end(), v);
  int lo        = static_cast<int>(it - x.begin()) - 1;
  return std::clamp(lo, 0, static_cast<int>(x.size()) - 2);
}

/** The cubic spline through column `col` of a table with `stride` columns, on the
 *  interval [x[lo], x[lo + 1]], from the values y and the second derivatives dd. */
inline double SplineAt(const std::vector<double>& x,
                       const double* y,
                       const double* dd,
                       int stride,
                       int col,
                       int lo,
                       double v) {
  const double h  = x[lo + 1] - x[lo];
  const double a  = (x[lo + 1] - v) / h;
  const double b  = 1.0 - a;
  const int i0    = lo * stride + col;
  const int i1    = i0 + stride;
  const double h2 = h * h / 6.0;
  return a * y[i0] + b * y[i1] + ((a * a * a - a) * dd[i0] + (b * b * b - b) * dd[i1]) * h2;
}
