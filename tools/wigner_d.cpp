/** @file wigner_d.cpp Wigner d-functions d^l_{mm'}(mu) for the lensing module, by recurrence in l.
 *
 * docs/superpowers/specs/2026-10-26-lensing-wigner-recursions-design.md
 */

#include "wigner_d.h"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace wigner {

/* The recurrence of Kostelec & Rockmore (2003) in l,

     d^{l+1} = a_l (mu - b_l) d^l - c_l d^{l-1},   with s_l = sqrt((l^2 - m^2) (l^2 - m'^2)),
     a_l = (2l+1) (l+1) / s_{l+1},   b_l = m m' / (l (l+1)),   c_l = (l+1) s_l / (l s_{l+1}),

   which starts from the first nonzero function,

     d^m = sqrt((2m)! / ((m+m')! (m-m')!)) ((1+mu)/2)^((m+m')/2) ((1-mu)/2)^((m-m')/2),

   alone, since c_m = 0. Each node's chain is serial in l and the nodes are independent, so l
   runs outside and the nodes inside: they fill the vector lanes and the pipeline, and the table
   is written contiguously. */
void D(int m, int mp, const Nodes& mu, int lmax, double* d) {
  std::ranges::fill_n(d, static_cast<std::size_t>(m) * kChunk, 0.);

  double binomial = 1.; /* (2m)! / ((m+m')! (m-m')!) */
  for (int k = 1; k <= m - mp; k++) {
    binomial = binomial * (m + mp + k) / k;
  }
  double* row = d + static_cast<std::size_t>(m) * kChunk; /* d^l at the nodes */
  for (int j = 0; j < kChunk; j++) {
    row[j] = std::sqrt(binomial) * std::pow(0.5 * (1. + mu[j]), 0.5 * (m + mp)) *
             std::pow(0.5 * (1. - mu[j]), 0.5 * (m - mp));
  }

  const double m2  = m * m;
  const double mp2 = mp * mp;
  double s_l       = 0.; /* at l = m */
  for (int l = m; l < lmax; l++) {
    const double lp1   = l + 1.;
    const double s_lp1 = std::sqrt((lp1 * lp1 - m2) * (lp1 * lp1 - mp2));
    const double inv_l = l > 0 ? 1. / l : 0.; /* m = m' = 0: b_0 = c_0 = 0 */
    const double a     = (2. * l + 1.) * lp1 / s_lp1;
    const double b     = m * mp * inv_l / lp1;
    const double c     = lp1 * inv_l * s_l / s_lp1;

    const double* previous = l > m ? row - kChunk : row; /* any row at l = m, where c = 0 */
    double* next           = row + kChunk;
    for (int j = 0; j < kChunk; j++) {
      next[j] = a * (mu[j] - b) * row[j] - c * previous[j];
    }
    row = next;
    s_l = s_lp1;
  }
}

}  // namespace wigner
