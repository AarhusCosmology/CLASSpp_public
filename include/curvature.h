#pragma once

#include <cmath>

/** sin_K(chi): the comoving angular diameter distance at the comoving distance chi in a space of
 *  curvature K, sin(sqrt(K) chi)/sqrt(K), chi or sinh(sqrt(-K) chi)/sqrt(-K). */
inline double SinK(double chi, double K) {
  if (K > 0.) {
    return std::sin(std::sqrt(K) * chi) / std::sqrt(K);
  }
  if (K < 0.) {
    return std::sinh(std::sqrt(-K) * chi) / std::sqrt(-K);
  }
  return chi;
}

/** cot_K(chi) = sin_K'(chi)/sin_K(chi) */
inline double CotK(double chi, double K) {
  if (K > 0.) {
    return std::sqrt(K) / std::tan(std::sqrt(K) * chi);
  }
  if (K < 0.) {
    return std::sqrt(-K) / std::tanh(std::sqrt(-K) * chi);
  }
  return 1. / chi;
}
