// The frequency hierarchy: its basis, and the average distortion against the Green's function of the
// thermalisation, which was computed on a fine grid of frequencies.
#include "frequency_hierarchy.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <exception>
#include <fstream>
#include <string>
#include <vector>

#include "constants.h"
#include "cosmology.h"
#include "distortions_module.h"
#include "test_util.h"

namespace {

const FrequencyHierarchy& Hierarchy() {
  static const FrequencyHierarchy hierarchy(std::string(__CLASSDIR__) +
                                            "/distortions/frequency_hierarchy.dat");
  return hierarchy;
}

/* The energy of each basis function, from its spectrum. */
void CheckBasis() {
  const FrequencyHierarchy& fh = Hierarchy();
  assert(fh.size() == 18);
  for (int i = 0; i < fh.size(); i++) {
    std::vector<double> one(fh.size(), 0.);
    one[i]          = 1.;
    double energy   = 0.;
    double photons  = 0.;
    const double dx = 0.02;
    /* x^2 M goes to a constant at small x, where the spectrum is not available */
    photons = 2. * dx * fh.Spectrum(one, 2. * dx) / (2. * dx);
    for (double x = 2.5 * dx; x < 80.; x += dx) {
      const double spectrum  = fh.Spectrum(one, x);
      energy                += dx * spectrum;
      photons               += dx * spectrum / x;
    }
    energy /= std::pow(_PI_, 4) / 15.;
    std::printf("basis function %d: energy %.6f (%.6f), photons %.1e\n",
                i,
                energy,
                fh.Energy(one),
                photons);
    assert(std::fabs(energy / fh.Energy(one) - 1.) < 2e-3);
    assert(i == FrequencyHierarchy::index_G || std::fabs(photons) < 2e-2);
  }
}

/* Scattering and photon production conserve energy, and a boost multiplies it by four. */
void CheckMatrices() {
  const FrequencyHierarchy& fh         = Hierarchy();
  const std::vector<double> thermalise = fh.Thermalisation(1e-3);
  for (int column = 0; column < fh.size(); column++) {
    std::vector<double> scattered(fh.size());
    std::vector<double> boosted(fh.size());
    std::vector<double> one(fh.size(), 0.);
    one[column]    = 1.;
    double largest = 0.;
    for (int i = 0; i < fh.size(); i++) {
      scattered[i] = thermalise[i * fh.size() + column];
      boosted[i]   = fh.Boost()[i * fh.size() + column];
      largest      = std::max({largest, std::fabs(scattered[i]), std::fabs(boosted[i])});
    }
    assert(std::fabs(fh.Energy(scattered)) < 1e-13 * largest);
    assert(std::fabs(fh.Energy(boosted) - 4. * fh.Energy(one)) < 1e-13 * largest);
  }
}

/* The matrices against the operators they stand for, by finite differences of the spectra: the boost
   -x d/dx, and the Kompaneets equation x^-2 d/dx x^4 [d/dx + 1 + 2n] with electrons at the temperature
   at which they neither gain nor lose energy, which adds a Y. The last columns are projections on
   the basis, and the high derivatives of the last Y_k limit the differences. */
void CheckOperators() {
  const FrequencyHierarchy& fh = Hierarchy();
  const int n                  = fh.size();
  const std::vector<double> K  = fh.Thermalisation(0.);
  const double h               = 0.02;
  const int points             = 1500;
  auto at                      = [&](int i) { return 0.05 + i * h; };
  /* fourth-order differences; the two points at either end are lost */
  auto derivative = [&](const std::vector<double>& f) {
    std::vector<double> slope(points, 0.);
    for (int i = 2; i < points - 2; i++) {
      slope[i] = (f[i - 2] - 8. * f[i - 1] + 8. * f[i + 1] - f[i + 2]) / (12. * h);
    }
    return slope;
  };
  auto occupation = [&](const std::vector<double>& amplitudes) {
    std::vector<double> f(points);
    for (int i = 0; i < points; i++) {
      f[i] = fh.Spectrum(amplitudes, at(i)) / std::pow(at(i), 3);
    }
    return f;
  };
  auto unit = [&](int i) {
    std::vector<double> one(n, 0.);
    one[i] = 1.;
    return one;
  };
  const std::vector<double> Y = occupation(unit(FrequencyHierarchy::index_Y));

  for (int column = 0; column < n; column++) {
    std::vector<double> boosted(n);
    std::vector<double> scattered(n);
    for (int i = 0; i < n; i++) {
      boosted[i]   = fh.Boost()[i * n + column];
      scattered[i] = K[i * n + column];
    }
    const std::vector<double> boosted_found   = occupation(boosted);
    const std::vector<double> scattered_found = occupation(scattered);

    const std::vector<double> f = occupation(unit(column));
    const std::vector<double> d = derivative(f);
    std::vector<double> flux(points);
    for (int i = 0; i < points; i++) {
      flux[i] = std::pow(at(i), 4) * (d[i] + (1. + 2. / std::expm1(at(i))) * f[i]);
    }
    const std::vector<double> divergence = derivative(flux);

    /* as intensities, x^3 f, from x = 0.5 */
    double boost_error = 0.;
    double boost_size  = 0.;
    double yy          = 0.;
    double yr          = 0.;
    std::vector<double> rest(points, 0.);
    double scatter_size = 0.;
    for (int i = 23; i < points - 4; i++) {
      const double x      = at(i);
      const double cube   = x * x * x;
      const double exact  = -x * d[i] * cube;
      boost_error         = std::max(boost_error, std::fabs(boosted_found[i] * cube - exact));
      boost_size          = std::max(boost_size, std::fabs(exact));
      rest[i]             = scattered_found[i] * cube - divergence[i] * x;
      yr                 += rest[i] * Y[i] * cube;
      yy                 += std::pow(Y[i] * cube, 2);
      scatter_size        = std::max(scatter_size, std::fabs(scattered_found[i] * cube));
    }
    double scatter_error = 0.;
    for (int i = 23; i < points - 4; i++) {
      const double x = at(i);
      scatter_error  = std::max(scatter_error, std::fabs(rest[i] - yr / yy * Y[i] * x * x * x));
    }
    boost_error   /= boost_size;
    scatter_error /= std::max(scatter_size, 1.);
    std::printf("column %2d: boost %.1e, scattering %.1e from the operators\n",
                column,
                boost_error,
                scatter_error);
    const bool last_boost         = (column == fh.index_M() - 1);
    const double boost_limit      = last_boost ? 5e-2 : (column == fh.index_M()) ? 1e-3 : 1e-6;
    const double scatter_limits[] = {1e-5, 2e-5, 4e-5, 1e-4, 2e-4, 5e-4, 1e-3};
    const double scatter_limit    = last_boost                 ? 6e-2
                                    : (column == fh.index_M()) ? 2e-4
                                    : (column > 6)             ? 2e-2
                                                               : scatter_limits[column];
    assert(boost_error < boost_limit);
    assert(scatter_error < scatter_limit);
  }
}

/* Photon production: x_c = 8.60e-3 at z = 2e6 from double Compton scattering (arXiv:1312.6030), and mu
   falls at the rate gamma_N x_c with gamma_N = 0.7769. */
void CheckPhotonProduction() {
  const FrequencyHierarchy& fh = Hierarchy();
  const int M                  = fh.index_M();
  const double theta_z         = 1.380649e-23 * 2.7255 * 2e6 / (9.1093837139e-31 * _c_ * _c_);
  const double rate            = -fh.Thermalisation(theta_z)[M * fh.size() + M];
  std::printf("mu falls at %.4e per scattering y at z = 2e6\n", rate);
  assert(std::fabs(rate / (0.7769 * 8.60e-3) - 1.) < 2e-3);
}

/* A file that does not hold what its first line says. */
void CheckRefusedFile() {
  std::ifstream good(std::string(__CLASSDIR__) + "/distortions/frequency_hierarchy.dat");
  const std::string path = "frequency_hierarchy_wrong_size.tmp";
  {
    std::ofstream bad(path);
    for (std::string line; std::getline(good, line);) {
      bad << (line == "18" ? "17" : line) << "\n";
    }
  }
  const std::string message = MessageOf<std::exception>([&] { FrequencyHierarchy{path}; });
  std::remove(path.c_str());
  assert(Contains(message, "more numbers"));
}

/* The same heat through the 18 equations and through the Green's function. mu and y of a spectrum
   are fits over the channels, so compare the spectra, less the temperature shift that fits best. */
void CheckAgainstGreensFunction(const char* what,
                                const char* key,
                                const char* value,
                                double tolerance) {
  FileContent fc = Quiet();
  fc.set("output", "Sd");
  if (key != nullptr) {
    fc.set(key, value);
    fc.set("sd_only_exotic", "yes");
  }
  Cosmology cosmo(fc);
  const auto distortions               = cosmo.GetDistortionsModule();
  const std::vector<double> amplitudes = distortions->AverageAmplitudes(Hierarchy()).back();

  const OutputTable heating = distortions->GetHeatingOutputTable();
  const OutputColumn z      = heating.column("z");
  const OutputColumn heat   = heating.column("dQ_tot");
  double injected           = 0.;
  for (size_t i = 1; i < z.size(); i++) {
    injected += 0.5 * std::log((1. + z[i - 1]) / (1. + z[i])) * (heat[i] + heat[i - 1]);
  }
  const double energy_error = Hierarchy().Energy(amplitudes) / injected - 1.;

  const double T_cmb        = cosmo.GetInputModule()->background_.T_cmb;
  const double GHz_per_x    = _k_B_ * T_cmb / _h_P_ * 1.e-9;
  const double Jy_per_sr    = 2. * std::pow(_k_B_ * T_cmb, 3) / std::pow(_h_P_ * _c_, 2) * 1.e26;
  const OutputTable table   = distortions->GetOutputTable();
  const OutputColumn nu     = table.column("nu [GHz]");
  const OutputColumn greens = table.column("DI_tot [Jy/sr]");
  std::vector<double> shift(amplitudes.size(), 0.);
  shift[FrequencyHierarchy::index_G] = 1.;
  std::vector<double> difference(nu.size());
  std::vector<double> G(nu.size());
  double overlap = 0.;
  double norm    = 0.;
  for (size_t i = 0; i < nu.size(); i++) {
    const double x  = nu[i] / GHz_per_x;
    G[i]            = Jy_per_sr * Hierarchy().Spectrum(shift, x);
    difference[i]   = Jy_per_sr * Hierarchy().Spectrum(amplitudes, x) - greens[i];
    overlap        += difference[i] * G[i];
    norm           += G[i] * G[i];
  }
  double error  = 0.;
  double signal = 0.;
  for (size_t i = 0; i < nu.size(); i++) {
    error  += std::pow(difference[i] - overlap / norm * G[i], 2);
    signal += greens[i] * greens[i];
  }
  error = std::sqrt(error / signal);
  std::printf("%s: spectrum %.2f%% from the Green's function, energy conserved to %.1e\n",
              what,
              100. * error,
              energy_error);
  assert(error < tolerance);
  assert(std::fabs(energy_error) < 1e-3);
}

}  // namespace

int main() {
  CheckBasis();
  CheckMatrices();
  CheckOperators();
  CheckPhotonProduction();
  CheckRefusedFile();
  CheckAgainstGreensFunction("LambdaCDM", nullptr, nullptr, 0.005);
  CheckAgainstGreensFunction("annihilation", "annihilation", "1e-6", 0.006);
  /* decays heat late, in the y era */
  CheckAgainstGreensFunction("decay", "decay", "1e-25", 0.002);
  return 0;
}
