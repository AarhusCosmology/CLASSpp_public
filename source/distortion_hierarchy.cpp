/** @file distortion_hierarchy.cpp The anisotropies of the spectral distortion for one wavenumber. */

#include "distortion_hierarchy.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

#include "arrays.h"
#include "dense_lu.h"
#include "errors.h"

namespace {

using Driver = DistortionHierarchy::Driver;

/* everything in Driver that is splined in tau */
constexpr std::array kSplined = {&Driver::lnz,
                                 &Driver::aH,
                                 &Driver::dkappa,
                                 &Driver::ionisation,
                                 &Driver::theta_0,
                                 &Driver::delta_b,
                                 &Driver::theta_b,
                                 &Driver::metric_continuity,
                                 &Driver::metric_euler,
                                 &Driver::metric_shear,
                                 &Driver::expansion,
                                 &Driver::delta_dark,
                                 &Driver::time_dark};

class SplinedDrivers {
 public:
  explicit SplinedDrivers(const std::vector<Driver>& drivers)
      : drivers_(drivers), second_(drivers.size() * kSplined.size()) {
    std::vector<double> tau(drivers.size());
    std::vector<double> values(second_.size());
    for (size_t i = 0; i < drivers.size(); i++) {
      tau[i] = drivers[i].tau;
      for (size_t j = 0; j < kSplined.size(); j++) {
        values[i * kSplined.size() + j] = drivers[i].*kSplined[j];
      }
    }
    array_spline_table_lines(tau.data(),
                             static_cast<int>(drivers.size()),
                             values.data(),
                             static_cast<int>(kSplined.size()),
                             second_.data(),
                             _SPLINE_EST_DERIV_);
  }
  /** At the time tau, in the interval after driver i or a later one. */
  Driver At(size_t i, double tau) const {
    while (i + 2 < drivers_.size() && tau > drivers_[i + 1].tau) {
      i++;
    }
    const Driver& from = drivers_[i];
    const Driver& to   = drivers_[i + 1];
    const double h     = to.tau - from.tau;
    const double b     = (tau - from.tau) / h;
    const double a     = 1. - b;
    const double c     = (a * a * a - a) * h * h / 6.;
    const double d     = (b * b * b - b) * h * h / 6.;
    Driver result;
    result.tau = tau;
    for (size_t j = 0; j < kSplined.size(); j++) {
      result.*kSplined[j] = a * from.*kSplined[j] + b * to.*kSplined[j] +
                            c * second_[i * kSplined.size() + j] +
                            d * second_[(i + 1) * kSplined.size() + j];
    }
    return result;
  }

 private:
  const std::vector<Driver>& drivers_;
  std::vector<double> second_;
};

/* Scattering y of a step below which thermalisation is lost in rounding. */
constexpr double kNoThermalisation = 1e-13;

/* The L-stable, stiffly accurate, diagonally implicit Runge-Kutta method of order 4 with five
   stages of Hairer & Wanner, Solving ODEs II, table IV.6.5. */
constexpr int kStages                                         = 5;
constexpr double kGamma                                       = 0.25;
constexpr std::array<double, kStages> kNodes                  = {0.25, 0.75, 11. / 20., 0.5, 1.};
constexpr std::array<std::array<double, 4>, kStages> kWeights = {
    {{},
     {1. / 2.},
     {17. / 50., -1. / 25.},
     {371. / 1360., -137. / 2720., 15. / 544.},
     {25. / 24., -49. / 48., 125. / 16., -85. / 12.}}};

/** Streaming and Thomson scattering, the same for every amplitude: 1 - c S, with c the implicit
 *  step. The unknowns are the multipoles of the intensity, l = 0 .. l_max, and then those of the
 *  polarisation; each holds `width` amplitudes side by side. */
class StreamingOperator {
 public:
  StreamingOperator(int l_max, int width, double k, double K)
      : l_max_(l_max), width_(width), k_(k), K_(K), s_(l_max + 2), diagonal_(2 * l_max + 2),
        lower_(2 * l_max + 2), upper_(2 * l_max + 2), pi_response_(2 * l_max + 2),
        monopole_(2 * l_max + 2) {
    for (int l = 0; l <= l_max + 1; l++) {
      s_[l] = sqrt(std::max(1. - K * (l * l - 1.) / (k * k), 0.));
    }
  }
  int size() const {
    return 2 * l_max_ + 2;
  }
  double s(int l) const {
    return s_[l];
  }

  void Prepare(double c, double tau, double dkappa) {
    /* closure of the hierarchy, as for the photons (eq. 2.34 of arXiv:1305.3261) */
    const double root_K = sqrt(fabs(K_));
    const double cot_K  = (K_ == 0.)  ? 1. / (k_ * tau)
                          : (K_ < 0.) ? root_K / k_ / tanh(root_K * tau)
                                      : root_K / k_ / tan(root_K * tau);
    for (int l = 0; l <= l_max_; l++) {
      double below = l * s_[l] / (2. * l + 1.);
      double above = (l + 1.) * s_[l + 1] / (2. * l + 1.);
      double decay = dkappa;
      if (l == l_max_) {
        below  = s_[l];
        above  = 0.;
        decay += k_ * (l + 1.) * cot_K;
      }
      for (const int row : {l, l_max_ + 1 + l}) {
        lower_[row]    = -c * k_ * below;
        upper_[row]    = c * k_ * above;
        diagonal_[row] = 1. + c * ((row == 0) ? 0. : decay);
        if (l > 0) {
          lower_[row]    /= diagonal_[row - 1];
          diagonal_[row] -= lower_[row] * upper_[row - 1];
        }
      }
    }
    /* P sources Theta_2, E_0 and E_2, which is a matrix of rank one (Sherman & Morrison) */
    coupling_ = c * dkappa;
    std::ranges::fill(pi_response_, 0.);
    pi_response_[2]          = 0.2;
    pi_response_[l_max_ + 1] = 1.;
    pi_response_[l_max_ + 3] = 0.2;
    SolveChains(pi_response_, 1);
    pi_factor_ = coupling_ / (1. - coupling_ * Pi(pi_response_, 1, 0));

    std::ranges::fill(monopole_, 0.);
    monopole_[0] = 1.;
    Solve(monopole_, 1);
  }

  /** x <- (1 - c S)^-1 x */
  void Solve(std::vector<double>& x) const {
    Solve(x, width_);
  }
  /** The solution for a unit source of the monopole. */
  const std::vector<double>& MonopoleResponse() const {
    return monopole_;
  }
  double Pi(const std::vector<double>& x, int amplitude) const {
    return Pi(x, width_, amplitude);
  }

 private:
  double Pi(const std::vector<double>& x, int width, int i) const {
    return 0.5 * (x[2 * width + i] + x[(l_max_ + 1) * width + i] + x[(l_max_ + 3) * width + i]);
  }
  void SolveChains(std::vector<double>& x, int width) const {
    for (const int first : {0, l_max_ + 1}) {
      for (int row = first + 1; row <= first + l_max_; row++) {
        for (int i = 0; i < width; i++) {
          x[row * width + i] -= lower_[row] * x[(row - 1) * width + i];
        }
      }
      for (int row = first + l_max_; row >= first; row--) {
        const double inverse = 1. / diagonal_[row];
        const double upper   = (row < first + l_max_) ? upper_[row] : 0.;
        for (int i = 0; i < width; i++) {
          const double next  = (row < first + l_max_) ? x[(row + 1) * width + i] : 0.;
          x[row * width + i] = (x[row * width + i] - upper * next) * inverse;
        }
      }
    }
  }
  void Solve(std::vector<double>& x, int width) const {
    SolveChains(x, width);
    for (int i = 0; i < width; i++) {
      const double amplitude = pi_factor_ * Pi(x, width, i);
      for (int row = 0; row < size(); row++) {
        x[row * width + i] += amplitude * pi_response_[row];
      }
    }
  }

  int l_max_;
  int width_;
  double k_;
  double K_;
  std::vector<double> s_;
  std::vector<double> diagonal_;
  std::vector<double> lower_;
  std::vector<double> upper_;
  std::vector<double> pi_response_;
  std::vector<double> monopole_;
  double coupling_  = 0.;
  double pi_factor_ = 0.;
};

}  // namespace

DistortionHierarchy::DistortionHierarchy(FrequencyHierarchy basis,
                                         Average average,
                                         int l_max,
                                         double K)
    : basis_(std::move(basis)), average_(std::move(average)), size_(basis_.size()), l_max_(l_max),
      K_(K) {
  class_test_severe(l_max < 4, "the distortions need l_max >= 4, not %d", l_max);
  class_test_severe(average_.amplitudes.size() < 2 ||
                        average_.heat.size() != average_.amplitudes.size() ||
                        average_.heat_dark.size() != average_.amplitudes.size() ||
                        average_.heat_time.size() != average_.amplitudes.size(),
                    "the average distortion needs amplitudes and heat at two or more times");
  class_test_severe(!average_.heat_curvature.empty() &&
                        (average_.heat_curvature.size() != average_.amplitudes.size() ||
                         average_.sound_horizon.size() != average_.amplitudes.size() ||
                         average_.amplitudes_curvature.size() != average_.amplitudes.size()),
                    "the heat from non-Gaussianity needs as many times as the average");
  const int n                    = size_;
  const std::vector<double>& M_B = basis_.Boost();
  const int Y                    = FrequencyHierarchy::index_Y;

  std::vector<double> one(n, 0.);
  one[Y]    = 1.;
  per_heat_ = 1. / basis_.Energy(one);

  heat_dipole_.resize(n);
  for (int i = 0; i < n; i++) {
    heat_dipole_[i] = ((i == Y) ? 1. : 0.) - M_B[i * n + Y];
  }

  auto times = [n](const std::vector<double>& matrix, const std::vector<double>& vector) {
    std::vector<double> product(n, 0.);
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        product[i] += matrix[i * n + j] * vector[j];
      }
    }
    return product;
  };
  const std::vector<double> M_K = basis_.Thermalisation(0.);
  table_.resize(average_.amplitudes.size() * n);
  for (size_t row = 0; row < average_.amplitudes.size(); row++) {
    const double lnz                = average_.lnz_start - static_cast<double>(row) * average_.dlnz;
    const std::vector<double>& y0   = average_.amplitudes[row];
    const std::vector<double> M_T   = basis_.Thermalisation(average_.theta_0 * exp(lnz));
    const std::vector<double> shift = times(M_B, y0);
    const std::vector<double> thermal         = times(M_T, y0);
    const std::vector<double> compton         = times(M_K, y0);
    const std::vector<double> thermal_boosted = times(M_B, thermal);
    const std::vector<double> boosted_thermal = times(M_T, shift);
    for (int i = 0; i < n; i++) {
      /* A patch that is hotter by Theta_0 follows the average equation at its own temperature:
         it scatters faster (theta_z), makes photons faster still (x_c goes as T^1/2), and its
         spectrum is the boosted one. arXiv:2602.14963 takes the double Compton emissivity as
         T^2 at fixed frequency where it is T^5; Hu, Chluba & Zegeye (arXiv:2611.38173) correct
         that as we do here. */
      table_[row * n + i] = {.boosted = ((i == FrequencyHierarchy::index_G) ? 1. : 0.) + shift[i],
                             .thermal = thermal[i],
                             .thermal_shift = thermal[i] + 0.5 * (thermal[i] - compton[i]) +
                                              thermal_boosted[i] - boosted_thermal[i],
                             .dipole        = thermal[i] - thermal_boosted[i]};
    }
  }
}

DistortionHierarchy::Heat DistortionHierarchy::Interpolate(double lnz,
                                                           std::vector<Response>& response) const {
  const int last       = static_cast<int>(average_.amplitudes.size()) - 1;
  const double row     = (average_.lnz_start - lnz) / average_.dlnz;
  const double inside  = std::clamp(row, 0., static_cast<double>(last));
  const int from       = std::min(static_cast<int>(inside), last - 1);
  const double b       = inside - from;
  const double a       = 1. - b;
  const Response* low  = &table_[static_cast<size_t>(from) * size_];
  const Response* high = low + size_;
  for (int i = 0; i < size_; i++) {
    response[i] = {.boosted       = a * low[i].boosted + b * high[i].boosted,
                   .thermal       = a * low[i].thermal + b * high[i].thermal,
                   .thermal_shift = a * low[i].thermal_shift + b * high[i].thermal_shift,
                   .dipole        = a * low[i].dipole + b * high[i].dipole};
  }
  /* there is no heat before the first row or after the last */
  constexpr double kRounding = 1e-6; /* of a row */
  if (row < -kRounding || row > last + kRounding) {
    return {};
  }
  auto slope = [&](int at) { /* rows go down in ln(1+z) */
                             const int above = std::max(at - 1, 0);
                             const int below = std::min(at + 1, last);
                             return (average_.heat[above] - average_.heat[below]) /
                                    ((below - above) * average_.dlnz);
  };
  Heat heat{.average = a * average_.heat[from] + b * average_.heat[from + 1],
            .slope   = a * slope(from) + b * slope(from + 1),
            .dark    = a * average_.heat_dark[from] + b * average_.heat_dark[from + 1],
            .time    = a * average_.heat_time[from] + b * average_.heat_time[from + 1]};
  if (!average_.heat_curvature.empty()) {
    heat.curvature     = a * average_.heat_curvature[from] + b * average_.heat_curvature[from + 1];
    heat.sound_horizon = a * average_.sound_horizon[from] + b * average_.sound_horizon[from + 1];
  }
  return heat;
}

std::vector<double> DistortionHierarchy::FinalResponse() const {
  std::vector<double> final(size_);
  for (int i = 0; i < size_; i++) {
    final[i] = table_[table_.size() - size_ + i].boosted;
  }
  return final;
}

std::array<std::vector<double>, 3> DistortionHierarchy::Gains(double k,
                                                              double s_2,
                                                              const Driver& at,
                                                              const std::vector<Response>& response,
                                                              const Heat& average_heat) const {
  const double heat = average_heat.average * at.aH;
  /* Small sound waves carry their energy along at the speed of sound, in all directions. This is the
     limit of arXiv:2608.09457, eq. (4.2), for a long mode far above the damping scale. */
  const double phase = k * average_heat.sound_horizon;
  const double stays = (phase < 1e-4) ? 1. : sin(phase) / phase;
  /* Per proper time and volume the heat goes as rho_g H times `average`. The dark matter changes it
     by its density and by its clock, and the temperature by Theta_0 times what is left of its
     derivative: an adiabatic shift in time changes ln rho_dark by three times as much as ln T. */
  const double heat_1 =
      at.aH * (at.delta_dark * average_heat.dark - at.aH * at.time_dark * average_heat.time +
               at.theta_0 * ((4. + at.expansion) * average_heat.average + average_heat.slope -
                             3. * average_heat.dark - average_heat.time) +
               average_heat.curvature * stays);
  const double scattering = at.dkappa * average_.theta_0 * exp(at.lnz);
  const double psi        = at.metric_euler / (k * k);
  const double beta       = at.theta_b / k;
  /* density of free electrons: that of the baryons, and the ionisation as a function of the
     local temperature (arXiv:2210.15308 leaves it out, far from recombination) */
  const double electrons = at.delta_b + at.theta_0 * at.ionisation;

  std::array<std::vector<double>, 3> gains;
  std::ranges::fill(gains, std::vector<double>(size_));
  for (int i = 0; i < size_; i++) {
    const Response& r = response[i];
    gains[0][i]       = -at.metric_continuity / 3. * r.boosted +
                        scattering * ((electrons + psi) * r.thermal + at.theta_0 * r.thermal_shift);
    gains[1][i]       = at.metric_euler / (3. * k) * r.boosted -
                        beta / 3. * (scattering * r.dipole + heat_dipole_[i] * heat * per_heat_);
    gains[2][i]       = 2. / 15. * s_2 * at.metric_shear * r.boosted;
  }
  /* the heat of the patch, which goes into the Y of its own temperature */
  const int Y      = FrequencyHierarchy::index_Y;
  gains[0][Y]     += (heat_1 + psi * heat) * per_heat_ - at.theta_0 * heat;
  gains[0][Y + 1] += at.theta_0 * heat;
  return gains;
}

std::vector<DistortionHierarchy::Multipoles> DistortionHierarchy::Evolve(
    double k, double theta_1, const std::vector<Driver>& drivers, int drivers_per_step) const {
  class_test_severe(drivers.size() < 3, "the distortions need drivers at three or more times");
  const int n = size_;
  const int Y = FrequencyHierarchy::index_Y;
  const SplinedDrivers splined(drivers);
  StreamingOperator streaming(l_max_, n, k, K_);
  const int unknowns = streaming.size() * n;

  std::vector<Response> response(n);
  std::vector<double> now(unknowns, 0.);

  /* Outside the horizon a patch follows the average at its own temperature:
     y_0 = Theta_0 (b0 + d y0/d ln T). */
  const Driver& first = drivers.front();
  {
    const double heat       = Interpolate(first.lnz, response).average;
    const double theta_z    = average_.theta_0 * exp(first.lnz);
    const double scattering = first.dkappa / first.aH * theta_z;
    for (int i = 0; i < n; i++) {
      const double change = scattering * response[i].thermal + ((i == Y) ? heat * per_heat_ : 0.);
      now[i]              = first.theta_0 * (response[i].boosted - change);
      now[n + i]          = theta_1 * response[i].boosted;
    }
    /* and with non-Gaussianity it had its own heat before */
    const auto& patch = average_.amplitudes_curvature;
    if (!patch.empty()) {
      const double row  = std::clamp((average_.lnz_start - first.lnz) / average_.dlnz,
                                     0.,
                                     static_cast<double>(patch.size() - 1));
      const size_t from = std::min(static_cast<size_t>(row), patch.size() - 2);
      const double b    = row - static_cast<double>(from);
      for (int i = 0; i < n; i++) {
        now[i] += (1. - b) * patch[from][i] + b * patch[from + 1][i];
      }
    }
  }

  std::vector<Multipoles> history;
  history.reserve(drivers.size());
  const std::vector<double> final = FinalResponse();
  auto store                      = [&](const Driver& at, const std::vector<double>& state) {
    Multipoles result{.monopole     = {state.begin(), state.begin() + n},
                      .dipole       = {state.begin() + n, state.begin() + 2 * n},
                      .polarisation = std::vector<double>(n),
                      .remainder    = {}};
    for (int i = 0; i < n; i++) {
      result.polarisation[i] = streaming.Pi(state, i);
    }

    const Heat heat               = Interpolate(at.lnz, response);
    result.remainder              = Gains(k, streaming.s(2), at, response, heat);
    const double theta_z          = average_.theta_0 * exp(at.lnz);
    const double scattering       = at.dkappa * theta_z;
    const std::vector<double> M_T = basis_.Thermalisation(theta_z);
    /* the first amplitude is the temperature, from the same numerical solution */
    const double temperature  = state[FrequencyHierarchy::index_G];
    const double polarisation = result.polarisation[FrequencyHierarchy::index_G];
    auto& [s0, s1, s2]        = result.remainder;
    for (int i = 0; i < n; i++) {
      double thermalisation = 0.;
      for (int j = 0; j < n; j++) {
        thermalisation += M_T[i * n + j] * state[j];
      }
      s0[i] += scattering * thermalisation + final[i] * at.metric_continuity / 3. +
               at.dkappa * (state[i] - final[i] * temperature);
      s1[i]  = 3. * (s1[i] - final[i] * at.metric_euler / (3. * k)) +
               at.dkappa * at.theta_b / k * (response[i].boosted - final[i]);
      s2[i]  = 5. * (s2[i] - final[i] * 2. / 15. * streaming.s(2) * at.metric_shear) +
               at.dkappa * (result.polarisation[i] - final[i] * polarisation);
    }
    history.push_back(std::move(result));
  };
  store(first, now);

  std::array<std::vector<double>, kStages> slopes;
  std::ranges::fill(slopes, std::vector<double>(unknowns));
  std::vector<double> start(unknowns);
  std::vector<double> next(unknowns);
  std::vector<double> mixed(n);
  DenseLu<double> lu(n);

  std::vector<double> before;
  std::vector<double> slope_before; /* at the start of a step: none at the first */
  size_t interval = 0;
  while (interval + 1 < drivers.size()) {
    /* one step over several drivers, as far as the phase and the expansion allow */
    const double from = drivers[interval].tau;
    const double most = std::min(kMaxPhase / k, kMaxGrowth * from) * (1. + 1e-6);
    size_t end        = interval + 1;
    while (!slope_before.empty() && end + 1 < drivers.size() &&
           end - interval < static_cast<size_t>(drivers_per_step) &&
           drivers[end + 1].tau - from <= most) {
      end++;
    }
    const double width = drivers[end].tau - from;
    const int steps    = std::max(1, static_cast<int>(ceil(k * width / (kMaxPhase * (1. + 1e-6)))));
    const double h     = width / steps;
    const double c     = h * kGamma;
    before             = now;
    for (int step = 0; step < steps; step++) {
      for (int stage = 0; stage < kStages; stage++) {
        const Driver at         = splined.At(interval, from + (step + kNodes[stage]) * h);
        const Heat average_heat = Interpolate(at.lnz, response);
        const double theta_z    = average_.theta_0 * exp(at.lnz);
        const double scattering = at.dkappa * theta_z;
        const auto gains        = Gains(k, streaming.s(2), at, response, average_heat);

        start = now;
        for (int earlier = 0; earlier < stage; earlier++) {
          const double weight              = h * kWeights[stage][earlier];
          const std::vector<double>& slope = slopes[earlier];
          for (int j = 0; j < unknowns; j++) {
            start[j] += weight * slope[j];
          }
        }

        next = start;
        for (int i = 0; i < n; i++) {
          next[i]     += c * gains[0][i];
          next[n + i] += c *
                         (gains[1][i] + at.dkappa * at.theta_b / (3. * k) * response[i].boosted);
          next[2 * n + i] += c * gains[2][i];
        }

        streaming.Prepare(c, at.tau, at.dkappa);
        streaming.Solve(next);
        /* only the monopole thermalises: one small system for it, and its effect on the others */
        if (c * scattering > kNoThermalisation) {
          const std::vector<double>& effect = streaming.MonopoleResponse();
          const std::vector<double> M_T     = basis_.Thermalisation(theta_z);
          const double strength             = c * scattering * effect[0];
          for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
              lu(i, j) = ((i == j) ? 1. : 0.) - strength * M_T[i * n + j];
            }
            mixed[i] = next[i];
          }
          class_test(!lu.Factorise(), "the thermalisation of the distortions is singular");
          lu.Solve(mixed.data());
          for (int i = 0; i < n; i++) {
            const double source = (mixed[i] - next[i]) / effect[0];
            for (int row = 0; row < streaming.size(); row++) {
              next[row * n + i] += effect[row] * source;
            }
          }
        }
        for (int j = 0; j < unknowns; j++) {
          slopes[stage][j] = (next[j] - start[j]) / c;
        }
      }
      now = next; /* the last stage is the end of the step */
    }
    /* in between: the cubic through the states and the slopes at both ends */
    const std::vector<double>& slope_after = slopes[kStages - 1];
    for (size_t at = interval + 1; at < end; at++) {
      const double b = (drivers[at].tau - from) / width;
      const double a = 1. - b;
      for (int j = 0; j < unknowns; j++) {
        next[j] = a * a * (1. + 2. * b) * before[j] + b * b * (1. + 2. * a) * now[j] +
                  width * a * b * (a * slope_before[j] - b * slope_after[j]);
      }
      store(drivers[at], next);
    }
    store(drivers[end], now);
    slope_before = slope_after;
    interval     = end;
  }
  return history;
}
