#include "bbn_stage.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

#include "arrays.h"
#include "errors.h"
#include "nonfinite.h"

namespace {

/** The interval [x[lo], x[lo + 1]] that holds v, for strictly increasing x of size n,
 *  clamped to the first and last intervals. */
int Bracket(const std::vector<double>& x, double v) {
  const auto it = std::upper_bound(x.begin(), x.end(), v);
  int lo        = static_cast<int>(it - x.begin()) - 1;
  return std::clamp(lo, 0, static_cast<int>(x.size()) - 2);
}

/** The cubic spline through column `col` of a table with `stride` columns, on the
 *  interval [x[lo], x[lo + 1]]. */
double SplineAt(const std::vector<double>& x,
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

/** The first and second derivatives of the same spline. */
void SplineDerivativesAt(const std::vector<double>& x,
                         const double* y,
                         const double* dd,
                         int stride,
                         int col,
                         int lo,
                         double v,
                         double* d1,
                         double* d2) {
  const double h = x[lo + 1] - x[lo];
  const double a = (x[lo + 1] - v) / h;
  const double b = 1.0 - a;
  const int i0   = lo * stride + col;
  const int i1   = i0 + stride;
  const double c = ((3.0 * b * b - 1.0) * dd[i1] - (3.0 * a * a - 1.0) * dd[i0]) * h / 6.0;

  *d1 = (y[i1] - y[i0]) / h + c;
  *d2 = a * dd[i0] + b * dd[i1];
}

/** ln(e^u + 1) for u >= 0 without overflow. */
double LogOnePlusExp(double u) {
  return u + std::log1p(std::exp(-u));
}

/** A sample's occupations are floored at this fraction of its largest before their logarithm
 *  is splined (and at 1e-300 absolutely). Below it they do not matter to any rate, and a
 *  floor that low makes only a mild kink in ln g where f reaches it; an absolute floor of
 *  1e-300 under an f that is exactly 0 made the spline ring by hundreds of e-folds. */
constexpr double kRelativeFloor = 1.0e-30;

}  // namespace

BbnNeutrinoStage::BbnNeutrinoStage(BbnStageSamples samples) : s_(std::move(samples)) {
  const std::size_t n = s_.ln_a.size();
  n_y_                = static_cast<int>(s_.y.size());

  /* Structure: a producer that gets these wrong has a bug, whatever the cosmology. */
  class_test_severe(n < 4, "a BBN neutrino stage needs at least 4 samples, got %zu", n);
  class_test_severe(s_.z.size() != n || s_.rho_rad.size() != n || s_.rho_nu.size() != n ||
                        s_.w.size() != n,
                    "BBN neutrino stage: %zu samples in ln a but %zu/%zu/%zu/%zu of "
                    "z/rho_rad/rho_nu/w",
                    n,
                    s_.z.size(),
                    s_.rho_rad.size(),
                    s_.rho_nu.size(),
                    s_.w.size());
  class_test_severe(n_y_ < 4, "a BBN neutrino stage needs at least 4 momenta, got %d", n_y_);
  class_test_severe(s_.f_nue.size() != n * static_cast<std::size_t>(n_y_),
                    "BBN neutrino stage: f_nue has %zu values for %zu samples of %d momenta",
                    s_.f_nue.size(),
                    n,
                    n_y_);

  /* A NaN or an infinity is a producer that could not follow this cosmology (or a
     FortEPiaNO file that holds one: strtod reads "nan"). It is tested first, with
     IsNonFinite, because -ffast-math lets GCC fold the comparisons below, and
     std::isfinite, as if no NaN could reach them. */
  const std::array<std::pair<const char*, const std::vector<double>*>, 7> columns = {{
      {"ln a", &s_.ln_a},
      {"y", &s_.y},
      {"z", &s_.z},
      {"a^4 rho_rad", &s_.rho_rad},
      {"a^4 rho_nu", &s_.rho_nu},
      {"w", &s_.w},
      {"f_nue", &s_.f_nue},
  }};
  for (const auto& [name, values] : columns) {
    const int k = FirstNonFinite(values->data(), static_cast<int>(values->size()));
    class_test(k >= 0, "BBN neutrino stage: %s is %g at index %d", name, (*values)[k], k);
  }

  for (std::size_t i = 1; i < n; ++i) {
    class_test_severe(!(s_.ln_a[i] > s_.ln_a[i - 1]),
                      "BBN neutrino stage: ln a must increase strictly, but sample %zu is at "
                      "%.17g after %.17g",
                      i,
                      s_.ln_a[i],
                      s_.ln_a[i - 1]);
  }
  for (int j = 1; j < n_y_; ++j) {
    class_test_severe(!(s_.y[j] > s_.y[j - 1]) || !(s_.y[0] >= 0.0),
                      "BBN neutrino stage: the momenta must be non-negative and increase "
                      "strictly, but y[%d] = %g after %g",
                      j,
                      s_.y[j],
                      s_.y[j - 1]);
  }

  /* Values: a producer that is handed a cosmology it cannot follow says so here,
     and the point is rejected rather than turned into a NaN in Y_p. */
  for (std::size_t i = 0; i < n; ++i) {
    class_test(s_.z[i] <= 0.0 || s_.rho_rad[i] <= 0.0 || s_.rho_nu[i] < 0.0 || s_.w[i] <= 0.0,
               "BBN neutrino stage: sample %zu has z = %g, a^4 rho_rad = %g, a^4 rho_nu = %g, "
               "w = %g",
               i,
               s_.z[i],
               s_.rho_rad[i],
               s_.rho_nu[i],
               s_.w[i]);
    /* The network's clock is the photon temperature: it must fall. A producer whose
       plasma heats up at first hands over the part after the maximum. */
    if (i > 0) {
      class_test(!(s_.z[i] / std::exp(s_.ln_a[i]) < s_.z[i - 1] / std::exp(s_.ln_a[i - 1])),
                 "BBN neutrino stage: T_gamma must fall, but rises from sample %zu to %zu",
                 i - 1,
                 i);
    }
  }
  for (std::size_t k = 0; k < s_.f_nue.size(); ++k) {
    class_test(s_.f_nue[k] < 0.0 || s_.f_nue[k] > 1.0,
               "BBN neutrino stage: f_nue = %g at sample %zu, momentum %zu, outside [0, 1]",
               s_.f_nue[k],
               k / n_y_,
               k % n_y_);
  }

  history_.resize(3 * n);
  history_dd_.resize(3 * n);
  for (std::size_t i = 0; i < n; ++i) {
    history_[3 * i]     = s_.z[i];
    history_[3 * i + 1] = s_.rho_rad[i];
    history_[3 * i + 2] = s_.rho_nu[i];
  }
  array_spline_table_lines(s_.ln_a.data(),
                           static_cast<int>(n),
                           history_.data(),
                           3,
                           history_dd_.data(),
                           _SPLINE_EST_DERIV_);

  log_ratio_.resize(s_.f_nue.size());
  log_ratio_dd_.resize(s_.f_nue.size());
  for (std::size_t i = 0; i < n; ++i) {
    double largest = 0.0;
    for (int j = 0; j < n_y_; ++j) {
      largest = std::max(largest, s_.f_nue[i * n_y_ + j]);
    }
    const double floor = std::max(kRelativeFloor * largest, 1.0e-300);
    for (int j = 0; j < n_y_; ++j) {
      const std::size_t k = i * n_y_ + j;
      log_ratio_[k] = std::log(std::max(s_.f_nue[k], floor)) + LogOnePlusExp(s_.y[j] / s_.w[i]);
    }
    array_spline_table_lines(s_.y.data(),
                             n_y_,
                             &log_ratio_[i * n_y_],
                             1,
                             &log_ratio_dd_[i * n_y_],
                             _SPLINE_EST_DERIV_);
  }
}

void BbnNeutrinoStage::Comoving(double ln_a, double* z, double* rho_rad, double* rho_nu) const {
  class_test_severe(ln_a < s_.ln_a.front(),
                    "BBN neutrino stage asked about ln a = %.17g, before its first sample at %.17g",
                    ln_a,
                    s_.ln_a.front());
  if (ln_a >= s_.ln_a.back()) {
    const std::size_t last = s_.ln_a.size() - 1;
    *z                     = s_.z[last];
    *rho_rad               = s_.rho_rad[last];
    *rho_nu                = s_.rho_nu[last];
    return;
  }
  const int lo = Bracket(s_.ln_a, ln_a);
  *z           = SplineAt(s_.ln_a, history_.data(), history_dd_.data(), 3, 0, lo, ln_a);
  *rho_rad     = SplineAt(s_.ln_a, history_.data(), history_dd_.data(), 3, 1, lo, ln_a);
  *rho_nu      = SplineAt(s_.ln_a, history_.data(), history_dd_.data(), 3, 2, lo, ln_a);
}

BbnStageState BbnNeutrinoStage::At(double ln_a) const {
  BbnStageState state;
  double rho_rad = 0.;
  double rho_nu  = 0.;
  Comoving(ln_a, &state.z, &rho_rad, &rho_nu);
  const double inv_a  = std::exp(-ln_a);
  const double inv_a2 = inv_a * inv_a;
  state.T_gamma       = state.z * inv_a;
  state.rho_rad       = rho_rad * inv_a2 * inv_a2;
  state.rho_nu        = rho_nu * inv_a2 * inv_a2;
  return state;
}

double BbnNeutrinoStage::Z(double ln_a) const {
  return At(ln_a).z;
}

double BbnNeutrinoStage::TGamma(double ln_a) const {
  return At(ln_a).T_gamma;
}

double BbnNeutrinoStage::RhoRad(double ln_a) const {
  return At(ln_a).rho_rad;
}

double BbnNeutrinoStage::RhoNu(double ln_a) const {
  return At(ln_a).rho_nu;
}

double BbnNeutrinoStage::LnAAt(double T_gamma_mev) const {
  const std::size_t last = s_.ln_a.size() - 1;
  const double T_first   = s_.z.front() * std::exp(-s_.ln_a.front());
  const double T_last    = s_.z[last] * std::exp(-s_.ln_a[last]);
  /* Within rounding of the first sample is the first sample: a producer that starts
     at T9_initial gets there through exp and log, which can land an ULP either side. */
  constexpr double kRounding = 1.0e-12;
  class_test_severe(!(T_gamma_mev <= T_first * (1.0 + kRounding)),
                    "BBN neutrino stage asked where T_gamma = %g MeV, above its first sample's %g "
                    "MeV",
                    T_gamma_mev,
                    T_first);
  if (T_gamma_mev >= T_first * (1.0 - kRounding)) {
    return s_.ln_a.front();
  }
  /* Free streaming past the end: z is frozen, so a = z / T exactly. */
  if (T_gamma_mev <= T_last) {
    return std::log(s_.z[last] / T_gamma_mev);
  }

  /* Inside: find the samples that bracket T (T falls strictly), then Newton on
     ln T(ln a) = ln z(ln a) - ln a, safeguarded by bisection. ln T is close to linear
     in ln a, so Newton converges in a few steps. */
  int lo = 0;
  int hi = static_cast<int>(last);
  while (hi - lo > 1) {
    const int mid = (lo + hi) / 2;
    if (s_.z[mid] * std::exp(-s_.ln_a[mid]) > T_gamma_mev) {
      lo = mid;
    }
    else {
      hi = mid;
    }
  }
  const double target = std::log(T_gamma_mev);
  const double lo_end = s_.ln_a[lo];
  const double hi_end = s_.ln_a[hi];
  const double h      = 1.0e-6 * (hi_end - lo_end);
  double left         = lo_end;
  double right        = hi_end;
  double x            = 0.5 * (left + right);
  for (int iteration = 0; iteration < 100; ++iteration) {
    const double r = std::log(Z(x)) - x - target;
    if (r > 0.0) {
      left = x; /* still too hot: later */
    }
    else {
      right = x;
    }
    /* The slope from a difference kept inside the bracket, where the spline is. */
    const double x_hi  = std::min(x + h, hi_end);
    const double x_lo  = std::max(x - h, lo_end);
    const double slope = (std::log(Z(x_hi)) - std::log(Z(x_lo))) / (x_hi - x_lo) - 1.0;
    double next        = x - r / slope;
    if (!(next > left && next < right)) {
      next = 0.5 * (left + right);
    }
    if (std::fabs(next - x) < 1.0e-14 * (1.0 + std::fabs(x)) || right - left < 1.0e-15) {
      return next;
    }
    x = next;
  }
  class_stop_severe("BBN neutrino stage: could not invert T_gamma = %g MeV", T_gamma_mev);
  return x;
}

double BbnNeutrinoStage::Occupation(int sample, double ln_a, double energy_mev) const {
  double d1 = 0.;
  double d2 = 0.;
  return Occupation(sample, ln_a, energy_mev, &d1, &d2);
}

double BbnNeutrinoStage::Occupation(
    int sample, double ln_a, double energy_mev, double* d1, double* d2) const {
  const double a     = std::exp(ln_a);
  const double y     = a * energy_mev;
  const double yc    = std::clamp(y, s_.y.front(), s_.y.back());
  const int lo       = Bracket(s_.y, yc);
  const double* ln_g = &log_ratio_[static_cast<std::size_t>(sample) * n_y_];
  const double* dd   = &log_ratio_dd_[static_cast<std::size_t>(sample) * n_y_];
  const double log_g = SplineAt(s_.y, ln_g, dd, 1, 0, lo, yc);
  /* ln g is held outside the grid, so its derivatives vanish there. */
  double s1 = 0.;
  double s2 = 0.;
  if (y >= s_.y.front() && y <= s_.y.back()) {
    SplineDerivativesAt(s_.y, ln_g, dd, 1, 0, lo, yc, &s1, &s2);
  }
  /* f = g F with F = 1 / (e^{y/w} + 1). g F is formed as one exponential, as g alone
     overflows early after a low reheating; F' and F'' in y through 1 - F. */
  const double w      = s_.w[sample];
  const double u      = y / w;
  const double em     = std::exp(-u);
  const double f      = std::exp(log_g - u) / (1.0 + em);
  const double blocks = 1.0 / (1.0 + em); /* 1 - F */
  const double l1     = s1 - blocks / w;  /* d ln f / dy */
  *d1                 = a * f * l1;
  *d2                 = a * a * f * (l1 * l1 + s2 - blocks * (1.0 - blocks) / (w * w));
  return f;
}
