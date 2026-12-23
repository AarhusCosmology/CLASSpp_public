#ifndef FREE_STREAMING_H
#define FREE_STREAMING_H

#include <cstddef>
#include <vector>

/**
 * The free-streaming part of a Boltzmann hierarchy at one wavenumber,
 *
 *   dF_l/dtau = k/(2l+1) [l s_l F_{l-1} - (l+1) s_{l+1} F_{l+1}] - damping F_l,
 *
 * with s_l = sqrt(1 - K (l^2-1)/k^2) (arXiv:1305.3261). The two couplings of each multipole do not
 * depend on time, and every species that streams has the same ones, so they are tabulated once per
 * wavenumber. What is left in the innermost loop of the code is two products per multipole.
 */
class FreeStreaming {
 public:
  /** Tabulate the couplings of the multipoles below s_l.size() - 1. */
  void Set(const std::vector<double>& s_l) {
    const std::size_t size = s_l.empty() ? 0 : s_l.size() - 1;
    down_.resize(size);
    up_.resize(size);
    for (std::size_t l = 0; l < size; l++) {
      const double ll = static_cast<double>(l);
      down_[l]        = ll * s_l[l] / (2. * ll + 1.);
      up_[l]          = (ll + 1.) * s_l[l + 1] / (2. * ll + 1.);
    }
  }

  /** dF[l] for l_first <= l < l_end, with l_first >= 1. k is the speed at which the hierarchy
      streams: the wavenumber, times q/epsilon for a massive species. */
  void Derivs(double k,
              int l_first,
              int l_end,
              const double* F,
              double* __restrict dF,
              double damping = 0.) const {
    const double* down = down_.data();
    const double* up   = up_.data();
    for (int l = l_first; l < l_end; l++) {
      dF[l] = k * (down[l] * F[l - 1] - up[l] * F[l + 1]) - damping * F[l];
    }
  }

 private:
  std::vector<double> down_; /**< l s_l / (2l+1) */
  std::vector<double> up_;   /**< (l+1) s_{l+1} / (2l+1) */
};

#endif  // FREE_STREAMING_H
