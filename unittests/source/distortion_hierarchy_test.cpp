// The anisotropies of the spectral distortion for one wavenumber. Outside the horizon a patch
// follows the average at its own temperature, which is an exact solution to test against.
#include "distortion_hierarchy.h"

#include <cassert>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "constants.h"
#include "cosmology.h"
#include "distortions_module.h"
#include "frequency_hierarchy.h"
#include "perturbations_module.h"
#include "spectra_module.h"
#include "test_util.h"
#include "thermodynamics.h"

namespace {

const FrequencyHierarchy& Basis() {
  static const FrequencyHierarchy basis(std::string(__CLASSDIR__) +
                                        "/distortions/frequency_hierarchy.dat");
  return basis;
}

/* Radiation domination: aH = 1/tau = kExpansion (1+z), kappa' = kThomson (1+z)^2, in 1/Mpc. */
constexpr double kExpansion = 2.15e-6;
constexpr double kThomson   = 4.5e-7;
constexpr double kTheta     = _k_B_ * 2.7255 / (_m_e_ * _c_ * _c_);

/* A burst of heat, as a Gaussian in ln(1+z). */
struct Burst {
  double lnz   = 0.;
  double size  = 1e-5;
  double width = 0.1;
  double operator()(double at) const {
    const double u = (at - lnz) / width;
    return size * std::exp(-0.5 * u * u) / (std::sqrt(2. * _PI_) * width);
  }
};

DistortionHierarchy::Average MakeAverage(const Burst& burst,
                                         double lnz_start,
                                         double lnz_end,
                                         double dlnz) {
  DistortionHierarchy::Average average;
  const int steps    = static_cast<int>(std::ceil((lnz_start - lnz_end) / dlnz));
  average.lnz_start  = lnz_start;
  average.dlnz       = (lnz_start - lnz_end) / steps;
  average.theta_0    = kTheta;
  average.amplitudes = Basis().Evolve(-lnz_start, average.dlnz, steps, [&](double t) {
    const double theta_z = kTheta * std::exp(-t);
    return FrequencyHierarchy::Rates{.scattering = kThomson / kExpansion * std::exp(-t) * theta_z,
                                     .heat       = burst(-t),
                                     .theta_z    = theta_z};
  });
  for (int i = 0; i <= steps; i++) {
    average.heat.push_back(burst(lnz_start - i * average.dlnz));
    average.heat_dark.push_back(0.);
    average.heat_time.push_back(0.);
  }
  return average;
}

/* An adiabatic mode outside the horizon in the Newtonian gauge, without neutrinos:
   phi = psi, Theta_0 = -psi/2, and the matter follows. */
std::vector<DistortionHierarchy::Driver> OutsideHorizon(double k,
                                                        double lnz_start,
                                                        double lnz_end,
                                                        double step) {
  std::vector<DistortionHierarchy::Driver> drivers;
  const int steps = static_cast<int>(std::ceil((lnz_start - lnz_end) / step));
  for (int i = 0; i <= steps; i++) {
    const double lnz     = lnz_start - i * (lnz_start - lnz_end) / steps;
    const double aH      = kExpansion * std::exp(lnz);
    const double tau     = 1. / aH;
    const double theta_0 = 0.3;
    const double psi     = -2. * theta_0;
    drivers.push_back({.tau               = tau,
                       .lnz               = lnz,
                       .aH                = aH,
                       .dkappa            = kThomson * std::exp(2. * lnz),
                       .ionisation        = 0.,
                       .theta_0           = theta_0,
                       .delta_b           = 3. * theta_0,
                       .theta_b           = k * k * psi * tau / 2.,
                       .metric_continuity = 0.,
                       .metric_euler      = k * k * psi,
                       .metric_shear      = 0.,
                       .expansion         = 2.,
                       .delta_dark        = 0.,
                       .time_dark         = 0.});
  }
  return drivers;
}

/* y_0 = Theta_0 (e_G + M_B y0 + d y0/dln T), through a burst of heat. With non-Gaussianity the patch
   has more heat as well: also before the start, which may be in the middle of the burst. */
void CheckLocalPatch(double z_heat, double z_end, double tolerance, double more_heat = 0.) {
  const Burst burst{.lnz = std::log(z_heat)};
  const double lnz_start = burst.lnz + 0.7;
  const double lnz_end   = std::log(z_end);
  const double k         = 1e-3 * kExpansion * z_end; /* k tau = 1e-3 at the end */

  auto average = MakeAverage(burst, lnz_start, lnz_end, 0.001);
  if (more_heat != 0.) {
    average.sound_horizon.assign(average.heat.size(), 0.);
    for (size_t row = 0; row < average.heat.size(); row++) {
      average.heat_curvature.push_back(more_heat * average.heat[row]);
      average.amplitudes_curvature.push_back(average.amplitudes[row]);
      for (double& amplitude : average.amplitudes_curvature.back()) {
        amplitude *= more_heat;
      }
    }
  }
  const auto drivers = OutsideHorizon(k, more_heat != 0. ? burst.lnz : lnz_start, lnz_end, 0.02);
  const DistortionHierarchy hierarchy(Basis(), average, 8);
  const double theta_1 = drivers.front().theta_b / (3. * k);
  const auto history   = hierarchy.Evolve(k, theta_1, drivers);

  const int n                  = Basis().size();
  const auto& y0               = average.amplitudes.back();
  const auto& before           = average.amplitudes[average.amplitudes.size() - 2];
  const auto& earlier          = average.amplitudes[average.amplitudes.size() - 3];
  const double theta_0         = drivers.back().theta_0;
  const std::vector<double>& B = Basis().Boost();
  double error                 = 0.;
  double size                  = 0.;
  double mu_ratio              = 0.;
  for (int i = 1; i < n; i++) { /* the temperature itself has no distortion */
    double expected = (4. * before[i] - earlier[i] - 3. * y0[i]) / (2. * average.dlnz);
    for (int j = 0; j < n; j++) {
      expected += B[i * n + j] * y0[j];
    }
    expected           += more_heat * y0[i] / theta_0;
    const double found  = history.back().monopole[i] / theta_0;
    error              += std::pow(found - expected, 2);
    size               += expected * expected;
    mu_ratio            = found / expected;
  }
  error = std::sqrt(error / size);
  std::printf(
      "heat at z = %.1e: %.1e from the patch at its own temperature; mu/expected %.6f, "
      "Theta_0 %.6f of %.6f\n",
      z_heat,
      error,
      mu_ratio,
      history.back().monopole[0],
      theta_0);
  assert(error < tolerance);
  assert(std::fabs(history.back().monopole[0] / theta_0 - 1.) < 1e-4);
}

/* In a cosmology. The temperature among the amplitudes must be that of the photons, and the two
   gauges must agree: a shift in time by alpha moves Theta_0 by -aH alpha, and with it the amplitudes
   by b0 - y0'/(aH) times that. */
void CheckInCosmology(const char* what,
                      const char* key,
                      const char* value,
                      const char* lifetime = nullptr) {
  std::vector<OutputTable> tables[2];
  DistortionHierarchy::Average average;
  for (const int newtonian : {0, 1}) {
    FileContent fc = Quiet();
    fc.set("output", "pCl, Sd"); /* without tCl only for the k_output_values */
    fc.set("sd_anisotropies", "yes");
    fc.set("gauge", newtonian == 1 ? "newtonian" : "synchronous");
    fc.set("k_output_values", "0.0005, 0.01, 0.1, 0.3");
    fc.set("l_max_g",
           "25"); /* as sd_l_max: with 12 the photons themselves are not converged at the end */
    fc.set("l_max_pol_g", "25");
    fc.set("l_max_scalars", "100");
    if (key != nullptr) {
      fc.set("sd_only_exotic", "yes");
      fc.set(key, value);
      if (lifetime != nullptr) {
        fc.set("decay_lifetime", lifetime);
      }
    }
    Cosmology cosmo(fc);
    tables[newtonian] = cosmo.GetPerturbationsModule()->GetDistortionTables();
    average           = cosmo.GetDistortionsModule()->AverageForAnisotropies(Basis());
  }
  const int n                  = Basis().size();
  const std::vector<double>& B = Basis().Boost();
  const auto& amplitudes       = average.amplitudes;
  for (size_t ik = 0; ik < tables[0].size(); ik++) {
    for (const auto& gauge : tables) {
      const OutputColumn found = gauge[ik].column("sd_T");
      const OutputColumn exact = gauge[ik].column("Theta_0");
      double largest           = 0.;
      double error             = 0.;
      for (size_t i = 0; i < found.size(); i++) {
        largest = std::max(largest, std::fabs(exact[i]));
        error   = std::max(error, std::fabs(found[i] - exact[i]));
      }
      std::printf("%s, k %zu: Theta_0 good to %.1e\n", what, ik, error / largest);
      assert(error < 3e-4 * largest);
    }

    const OutputTable& S = tables[0][ik];
    const OutputTable& N = tables[1][ik];
    assert(S.rows() == N.rows());
    const OutputColumn z                                   = S.column("z");
    const std::vector<std::pair<std::string, int>> columns = {{"sd_y0", 1},
                                                              {"sd_y1", 2},
                                                              {"sd_mu", n - 1}};
    for (const auto& [name, a] : columns) {
      double largest = 0.;
      double error   = 0.;
      for (size_t i = 0; i < S.rows(); i++) {
        const double row = (average.lnz_start - std::log1p(z[i])) / average.dlnz;
        if (row > static_cast<double>(amplitudes.size() - 1)) {
          break;
        }
        const size_t r = std::min(static_cast<size_t>(row), amplitudes.size() - 2);
        const double f = row - static_cast<double>(r);
        /* minus the derivative by ln(1+z), centred on the rows r and r + 1 */
        const size_t before = (r == 0) ? 0 : r - 1;
        const size_t after  = std::min(r + 2, amplitudes.size() - 1);
        auto slope          = [&](size_t from, size_t to) {
          return (amplitudes[from][a] - amplitudes[to][a]) /
                 (static_cast<double>(to - from) * average.dlnz);
        };
        double response = (1. - f) * slope(before, r + 1) + f * slope(r, after);
        for (int j = 0; j < n; j++) {
          response += B[a * n + j] * ((1. - f) * amplitudes[r][j] + f * amplitudes[r + 1][j]);
        }
        const double expected = response * (N.column("Theta_0")[i] - S.column("Theta_0")[i]);
        const double found    = N.column(name)[i] - S.column(name)[i];
        largest               = std::max(largest, std::fabs(N.column(name)[i]));
        error                 = std::max(error, std::fabs(found - expected));
      }
      std::printf("%s, k %zu, %s: gauges agree to %.1e\n", what, ik, name.c_str(), error / largest);
      assert(error < (a == 1 ? 3e-3 : 3e-4) * largest);
    }
  }
}

/* A denser patch of dark matter gives more heat: with no scattering left all of it is there, as
   energy. */
void CheckDarkHeat() {
  const int rows = 2001;
  DistortionHierarchy::Average average;
  average.lnz_start = std::log(1e3);
  average.dlnz      = std::log(1e3 / 200.) / (rows - 1);
  average.theta_0   = kTheta;
  average.amplitudes.assign(rows, std::vector<double>(Basis().size(), 0.));
  average.heat.assign(rows, 1e-5);
  average.heat_dark.assign(rows, 2e-5); /* as annihilation */
  average.heat_time.assign(rows, 0.);

  const double k     = 1e-9;
  const double delta = 0.01;
  double energies[2] = {};
  for (const int dense : {0, 1}) {
    std::vector<DistortionHierarchy::Driver> drivers;
    for (int i = 0; i <= 400; i++) {
      const double lnz = average.lnz_start - i * std::log(1e3 / 200.) / 400;
      const double aH  = kExpansion * std::exp(lnz);
      drivers.push_back({.tau               = 1. / aH,
                         .lnz               = lnz,
                         .aH                = aH,
                         .dkappa            = 0.,
                         .ionisation        = 0.,
                         .theta_0           = 0.,
                         .delta_b           = 0.,
                         .theta_b           = 0.,
                         .metric_continuity = 0.,
                         .metric_euler      = 0.,
                         .metric_shear      = 0.,
                         .expansion         = 2.,
                         .delta_dark        = dense * delta,
                         .time_dark         = 0.});
    }
    const DistortionHierarchy hierarchy(Basis(), average, 4);
    energies[dense] = Basis().Energy(hierarchy.Evolve(k, 0., drivers).back().monopole);
  }
  const double expected = 2e-5 * delta * std::log(1e3 / 200.);
  std::printf("heat of a dense patch: %.6e, expected %.6e\n", energies[1] - energies[0], expected);
  assert(std::fabs((energies[1] - energies[0]) / expected - 1.) < 1e-5);
}

/* Decays heat as the density of the dark matter and annihilation as its square, and the density is
   that of CDM. */
void CheckDarkMatter(const char* key, const char* value, double power) {
  FileContent fc = Quiet();
  fc.set("output", "mTk, Sd");
  fc.set("sd_only_exotic", "yes");
  fc.set(key, value);
  fc.set("sd_anisotropies", "yes");
  fc.set("k_output_values", "0.1");
  fc.set("P_k_max_1/Mpc", "0.01");
  fc.set("gauge", "newtonian"); /* the one that GetPerturbationTables gives */
  Cosmology cosmo(fc);
  const auto average = cosmo.GetDistortionsModule()->AverageForAnisotropies(Basis());
  assert(average.amplitudes.back()[FrequencyHierarchy::index_G] == 0.); /* T_cmb is today's */
  for (size_t row = 0; row < average.heat.size(); row += 50) {
    if (average.heat[row] > 0.) {
      assert(std::fabs(average.heat_dark[row] / average.heat[row] / power - 1.) < 1e-4);
    }
  }

  const auto perturbations = cosmo.GetPerturbationsModule();
  const OutputTable& ours  = perturbations->GetDistortionTables()[0];
  const OutputTable theirs = perturbations->GetPerturbationTables(0)[0];
  const OutputColumn tau   = theirs.column("tau [Mpc]");
  const OutputColumn delta = theirs.column("delta_cdm");
  const size_t i           = ours.rows() / 2;
  const double at          = ours.column("tau [Mpc]")[i];
  const size_t after       = std::ranges::upper_bound(tau, at) - tau.begin();
  assert(after > 0 && after < tau.size());
  /* it grows as a power of tau */
  const double f        = std::log(at / tau[after - 1]) / std::log(tau[after] / tau[after - 1]);
  const double expected = delta[after - 1] * std::pow(delta[after] / delta[after - 1], f);
  std::printf("%s: density of the dark matter %.4f, CDM %.4f\n",
              key,
              ours.column("delta_dark")[i],
              expected);
  assert(std::fabs(ours.column("delta_dark")[i] / expected - 1.) < 1e-3);
}

/* Heat that comes long before today leaves numbers that underflow. And decays and annihilation
   together respond to the dark matter as each does by itself. */
void CheckMixedHeat() {
  auto average = [](const char* annihilation, const char* decay, const char* lifetime) {
    FileContent fc = Quiet();
    fc.set("output", "Sd");
    fc.set("sd_only_exotic", "yes");
    fc.set("annihilation", annihilation);
    fc.set("decay", decay);
    if (*lifetime != '0') {
      fc.set("decay_lifetime", lifetime);
    }
    return Cosmology(fc).GetDistortionsModule()->AverageForAnisotropies(Basis());
  };
  for (const char* lifetime : {"1e7", "1e8", "1e9"}) {
    const auto decay = average("1e-6", "1e-20", lifetime);
    for (size_t row = 0; row < decay.heat.size(); row++) {
      assert(std::isfinite(decay.heat[row] + decay.heat_dark[row] + decay.heat_time[row]));
    }
  }
  const auto annihilation = average("1e-7", "0", "0");
  const auto decay        = average("0", "1e-25", "3e12");
  const auto both         = average("1e-7", "1e-25", "3e12");
  /* the ionisation, and so the share that becomes heat, is not the same after recombination */
  for (size_t row = 0; row < both.heat.size() && both.lnz_start - row * both.dlnz > 7.6; row++) {
    auto check = [&](double sum, double one, double other) {
      assert(std::fabs(sum - one - other) < 1e-3 * sum + 1e-30);
    };
    check(both.heat[row], annihilation.heat[row], decay.heat[row]);
    check(both.heat_dark[row], annihilation.heat_dark[row], decay.heat_dark[row]);
    check(both.heat_time[row], annihilation.heat_time[row], decay.heat_time[row]);
  }
}

/* The C_l with mu and y cannot depend on the gauge, and the spectra without them do not change. */
struct Scenario {
  const char* what;
  std::vector<std::pair<std::string, std::string>> input;
  double gauge_tolerance;
  double tolerance;
  /* D_l at l = 220, of this code with sd_l_max = 60, sd_sampling_stepsize = 0.01 and
     sd_z_size = 3000 */
  std::vector<std::pair<std::string, double>> expected;
};

void CheckSpectra(const Scenario& scenario) {
  const char* what    = scenario.what;
  constexpr int l_max = 300;
  std::map<std::string, std::vector<double>> cl[3];
  for (const int run : {0, 1, 2}) { /* synchronous, Newtonian, and without the anisotropies */
    FileContent fc = Quiet();
    fc.set("output", "tCl, pCl, Sd");
    fc.set("l_max_scalars", std::to_string(l_max));
    fc.set("gauge", run == 1 ? "newtonian" : "synchronous");
    fc.set("sd_anisotropies", run == 2 ? "no" : "yes");
    for (const auto& [key, value] : scenario.input) {
      if (run != 2 || key != "sd_f_NL") { /* an error without the anisotropies */
        fc.set(key, value);
      }
    }
    cl[run] = Cosmology(fc).GetSpectraModule()->cl_output(l_max);
  }
  for (const std::string name : {"tt", "ee", "te", "tmu", "ty", "emu", "ey", "mumu", "muy", "yy"}) {
    const bool distorted = name.contains("mu") || name.contains("y");
    assert(cl[2].contains(name) != distorted);
    double largest = 0.;
    double gauge   = 0.;
    double without = 0.;
    for (int l = 2; l <= l_max; l++) {
      const double weight = l * (l + 1.);
      const double value  = cl[0].at(name)[l];
      largest             = std::max(largest, weight * std::fabs(value));
      gauge               = std::max(gauge, weight * std::fabs(cl[1].at(name)[l] - value));
      if (!distorted) {
        without = std::max(without, weight * std::fabs(cl[2].at(name)[l] - value));
      }
    }
    std::printf("%s, %s: gauges agree to %.1e, and with no distortion to %.1e\n",
                what,
                name.c_str(),
                gauge / largest,
                without / largest);
    assert(gauge < scenario.gauge_tolerance * largest);
    assert(without < 2e-4 * largest);
  }
  for (const auto& [name, expected] : scenario.expected) {
    const double D_220 = 220. * 221. / (2. * _PI_) * cl[0].at(name)[220];
    std::printf("%s, %s: D_220 is %.4e, expected %.4e\n", what, name.c_str(), D_220, expected);
    assert(std::fabs(D_220 / expected - 1.) < scenario.tolerance);
  }
}

/* Primordial non-Gaussianity: a long mode of the curvature zeta gives 12/5 f_NL zeta more heat from
   the acoustic waves, and no other heat. */
void CheckNonGaussianity() {
  struct Run { /* a Cosmology refers to its input */
    FileContent fc = Quiet();
    std::unique_ptr<Cosmology> cosmo;
    Run(double f_NL, const std::vector<std::pair<std::string, std::string>>& input = {}) {
      fc.set("output", "tCl, pCl, Sd");
      fc.set("l_max_scalars", "100");
      fc.set("sd_anisotropies", "yes");
      fc.set("sd_f_NL", std::to_string(f_NL));
      for (const auto& [key, value] : input) {
        fc.set(key, value);
      }
      cosmo = std::make_unique<Cosmology>(fc);
    }
    std::map<std::string, std::vector<double>> Spectra() const {
      return cosmo->GetSpectraModule()->cl_output(100);
    }
  };

  /* linear in f_NL for the cross spectra, and zeta has the amplitude of the initial curvature */
  const auto none    = Run(0.).Spectra();
  const auto once    = Run(1000.).Spectra();
  const auto minus   = Run(-1000.).Spectra();
  const auto doubled = Run(1000., {{"curvature_ini", "2"}}).Spectra();
  for (const int l : {10, 50, 100}) {
    const double change = once.at("tmu")[l] - none.at("tmu")[l];
    assert(std::fabs(none.at("tmu")[l] - minus.at("tmu")[l] - change) < 1e-5 * std::fabs(change));
    assert(std::fabs(doubled.at("tmu")[l] / once.at("tmu")[l] - 4.) < 1e-3);
  }
  assert(once.at("tmu")[10] < 0.); /* dense regions are cold on large scales, and have more mu */

  /* On large scales mu is 12/5 f_NL zeta mu_acoustic, at the last scattering. With n_s = 1 its
     l(l+1)C_l/(2 pi) is the square of that, for the variance A_s of zeta. Reionization
     would smooth it. */
  constexpr double kA_s = 2e-9;
  const Run flat(1000., {{"n_s", "1"}, {"A_s", "2e-9"}, {"reio_parametrization", "reio_none"}});
  const auto distortions = flat.cosmo->GetDistortionsModule();
  const auto average     = distortions->AverageForAnisotropies(Basis());
  const auto fit         = distortions->ProjectOnChannels(Basis());
  double mu              = 0.;
  for (int i = 0; i < Basis().size(); i++) {
    mu += fit.mu[i] * average.amplitudes_curvature.back()[i]; /* 12/5 f_NL mu_acoustic */
  }
  const double D_2 = 2. * 3. / (2. * _PI_) * flat.Spectra().at("mumu")[2];
  std::printf("f_NL: mu of l = 2 is %.4e, and of a large patch %.4e\n",
              std::sqrt(D_2 / kA_s),
              std::fabs(mu));
  assert(std::fabs(std::sqrt(D_2 / kA_s) / std::fabs(mu) - 1.) < 5e-3);

  /* the heat from dark matter does not take part */
  const Run annihilating(1000., {{"n_s", "1"}, {"A_s", "2e-9"}, {"annihilation", "1e-6"}});
  const auto with = annihilating.cosmo->GetDistortionsModule()->AverageForAnisotropies(Basis());
  for (size_t row = 0; row < with.heat.size() && with.lnz_start - row * with.dlnz > 8.; row++) {
    assert(with.heat[row] > average.heat[row]);
    assert(std::fabs(with.heat_curvature[row] / average.heat_curvature[row] - 1.) < 1e-3);
    const int M = Basis().index_M();
    assert(std::fabs(with.amplitudes_curvature[row][M] - average.amplitudes_curvature[row][M]) <
           1e-3 * std::fabs(average.amplitudes_curvature.back()[M]));
  }
}

/* What the initial conditions, the order of the modules and the dark matter do not allow. */
void CheckRefused() {
  for (const bool anisotropies : {false, true}) { /* f_NL needs them, and the acoustic waves */
    FileContent fc = Quiet();
    fc.set("output", "tCl, Sd");
    fc.set("sd_f_NL", "1");
    fc.set("annihilation", "1e-6");
    fc.set("sd_anisotropies", anisotropies ? "yes" : "no");
    fc.set("sd_only_exotic", anisotropies ? "yes" : "no");
    std::string message = MessageOf<std::exception>([&] { Cosmology(fc).GetInputModule(); });
    assert(Contains(message, "sd_f_NL"));
    fc.set("sd_anisotropies", "yes");
    fc.set("sd_only_exotic", "no");
    fc.set("sd_f_NL", "nan");
    message = MessageOf<std::exception>([&] { Cosmology(fc).GetInputModule(); });
    assert(Contains(message, "finite"));
  }
  for (const auto& [key, value, reason] : {std::tuple{"ic", "ad,cdi", "adiabatic"},
                                           std::tuple{"sigma8", "0.8", "before the perturbations"},
                                           std::tuple{"modes", "t", "scalar"},
                                           std::tuple{"temperature contributions", "tsw", "split"},
                                           std::tuple{"k_output_values", "", "k_output_values"}}) {
    FileContent fc = Quiet();
    fc.set("output", "tCl, Sd");
    fc.set("sd_only_exotic", "yes");
    fc.set("annihilation", "1e-6");
    fc.set("sd_anisotropies", "yes");
    if (*value == '\0') {
      fc.set("output", "mPk, Sd"); /* neither spectra nor wavenumbers */
    }
    else {
      fc.set("k_output_values", "0.01");
      fc.set(key, value);
    }
    const std::string message = MessageOf<std::exception>([&] { Cosmology(fc).GetInputModule(); });
    std::printf("refused, %s: %s\n", key, message.c_str());
    assert(Contains(message, "sd_anisotropies"));
    assert(Contains(message, reason));
  }

  for (const char* gauge : {"synchronous", "newtonian"}) {
    FileContent fc = Quiet();
    fc.set("output", "tCl, Sd");
    fc.set("sd_only_exotic", "yes");
    fc.set("decay", "1e-25");
    fc.set("sd_anisotropies", "yes");
    fc.set("k_output_values", "0.01");
    fc.set("gauge", gauge);
    fc.set("omega_cdm", "0");
    fc.set("omega_ini_dcdm", "0.12");
    fc.set("Gamma_dcdm", "1");
    const std::string message = MessageOf<std::exception>(
        [&] { Cosmology(fc).GetPerturbationsModule(); });
    assert(Contains(message, "to be CDM"));
  }
}

}  // namespace

int main() {
  CheckRefused();
  CheckDarkHeat();
  CheckDarkMatter("decay", "1e-25", 1.);
  CheckDarkMatter("annihilation", "1e-6", 2.);
  CheckInCosmology("LambdaCDM", nullptr, nullptr);
  CheckInCosmology("decay", "decay", "1e-25");
  CheckInCosmology("decay with a lifetime", "decay", "1e-22", "1e11");
  CheckInCosmology("annihilation", "annihilation", "1e-6");
  CheckMixedHeat();
  CheckNonGaussianity();
  CheckLocalPatch(3e4, 5e3, 5e-5, 0.7);
  CheckLocalPatch(3e5, 2e4, 5e-5, 0.7);
  CheckSpectra({"LambdaCDM",
                {},
                5e-4,
                2e-3,
                {{"tmu", -5.540e-17},
                 {"ty", 2.255e-17},
                 {"emu", -1.288e-19},
                 {"ey", 6.109e-20},
                 {"mumu", 4.079e-24},
                 {"muy", -1.659e-24},
                 {"yy", 6.764e-25}}});
  CheckSpectra({"decay with a lifetime",
                {{"sd_only_exotic", "yes"}, {"decay", "1e-20"}, {"decay_lifetime", "1e10"}},
                5e-4,
                1e-3,
                {{"tmu", -2.168e-20}, {"ty", 8.606e-21}, {"emu", -4.981e-23}, {"ey", 2.025e-23}}});
  /* heat until the end: fine time steps and a long hierarchy */
  CheckSpectra({"decay for ever",
                {{"sd_only_exotic", "yes"}, {"decay", "1e-25"}},
                1e-2,
                2e-2,
                {{"tmu", -1.319e-20}, {"ty", 1.585e-20}, {"ey", 3.284e-23}, {"muy", -1.819e-29}}});
  CheckSpectra({"non-Gaussian",
                {{"sd_f_NL", "1000"}},
                5e-4,
                1e-3,
                {{"tmu", 4.700e-14}, {"ty", 6.891e-15}, {"emu", 3.102e-16}, {"ey", 3.953e-17}}});
  CheckSpectra({"curved", {{"Omega_k", "0.05"}}, 5e-4, 1., {}});
  CheckLocalPatch(3e4, 5e3, 5e-5);
  CheckLocalPatch(1.5e5, 1e4, 5e-5);
  CheckLocalPatch(3e5, 2e4, 5e-5);
  CheckLocalPatch(2e6, 3e5, 5e-5);
  return 0;
}
