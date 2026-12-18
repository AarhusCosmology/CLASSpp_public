/** The reader of FortEPiaNO's save_BBN output, which turns a FortEPiaNO run into a
 *  neutrino stage for the BBN network
 *  (docs/superpowers/specs/2026-12-17-bbn-neutrino-stage-design.md).
 *
 *  No FortEPiaNO output is committed. The round trip writes the momentum-averaged
 *  decoupling's own stage in FortEPiaNO's format and reads it back: the network must
 *  then give what it gives on the stage directly, to the ten digits the format keeps.
 */

#include "bbn_fortepiano.h"

#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

#include "bbn_fortepiano_writer.h"
#include "bbn_solver.h"

namespace fs = std::filesystem;

namespace {

BbnInput BaseInput() {
  BbnInput in;
  in.rates_file          = std::string(__CLASSDIR__) + "/bbn/rates_reaclib.dat";
  in.neutrino_rates_file = std::string(__CLASSDIR__) + "/bbn/neutrino_decoupling_rates.dat";
  return in;
}

fs::path FreshFolder(const char* name) {
  const fs::path dir = fs::temp_directory_path() / name;
  fs::remove_all(dir);
  fs::create_directories(dir);
  return dir;
}

bool Close(double a, double b, double rtol) {
  return std::fabs(a - b) <= rtol * std::fabs(b);
}

void test_round_trip() {
  const BbnInput in              = BaseInput();
  const BbnStageSamples original = SolveNeutrinoDecoupling(in).stage;
  const fs::path dir             = FreshFolder("classpp-fortepiano-round-trip");
  WriteFortepianoBbnFolder(original, dir.string());

  const BbnStageSamples read = ReadFortepianoBbnOutput(dir.string());
  assert(read.ln_a.size() == original.ln_a.size());
  assert(read.y.size() == original.y.size());
  for (std::size_t i = 0; i < read.ln_a.size(); ++i) {
    /* x = m_e a to ten digits is ln a to 1e-10 absolute. */
    assert(std::fabs(read.ln_a[i] - original.ln_a[i]) < 1.0e-9);
    assert(Close(read.z[i], original.z[i], 1.0e-9));
    assert(Close(read.rho_rad[i], original.rho_rad[i], 1.0e-9));
    assert(Close(read.rho_nu[i], original.rho_nu[i], 1.0e-9));
    assert(Close(read.w[i], original.w[i], 1.0e-9));
  }
  for (std::size_t k = 0; k < read.f_nue.size(); ++k) {
    assert(Close(read.f_nue[k], original.f_nue[k], 1.0e-9) || read.f_nue[k] < 1.0e-300);
  }

  const BbnResult direct = SolveBbn(in, BbnNeutrinoStage(original));
  const BbnResult via    = SolveBbn(in, BbnNeutrinoStage(read));
  assert(std::fabs(via.Yp_mass - direct.Yp_mass) < 1.0e-7);
  assert(std::fabs(via.DoverH / direct.DoverH - 1.0) < 1.0e-7);
  assert(std::fabs(via.neff_standard - direct.neff_standard) < 1.0e-7);
  fs::remove_all(dir);
}

/** Fortran's E17.9 drops the E of a three-digit exponent: 1.0E-120 is written
 *  "1.000000000-120". The tail of f_nue reaches such values on a wide grid. */
void test_fortran_exponents() {
  assert(ParseFortranDouble("1.000000000-120") == 1.0e-120);
  assert(ParseFortranDouble("-2.500000000+101") == -2.5e101);
  assert(ParseFortranDouble("3.000000000E-05") == 3.0e-5);
  assert(ParseFortranDouble("3.000000000D-05") == 3.0e-5);
  bool threw = false;
  try {
    ParseFortranDouble("3.0x");
  }
  catch (const std::exception&) {
    threw = true;
  }
  assert(threw);
}

/** A folder the network could not use is refused when it is read, with the file
 *  named, not discovered later. */
void test_refuses_malformed_folders() {
  const BbnStageSamples good = SolveNeutrinoDecoupling(BaseInput()).stage;
  const auto refused         = [&good](const std::function<void(const fs::path&)>& spoil) {
    const fs::path dir = FreshFolder("classpp-fortepiano-malformed");
    WriteFortepianoBbnFolder(good, dir.string());
    spoil(dir);
    bool threw = false;
    try {
      ReadFortepianoBbnOutput(dir.string());
    }
    catch (const std::exception&) {
      threw = true;
    }
    fs::remove_all(dir);
    return threw;
  };
  const auto drop_last_line = [](const fs::path& file) {
    std::ifstream in(file);
    std::string all;
    std::string line;
    std::string previous;
    bool first = true;
    while (std::getline(in, line)) {
      if (!first) {
        all += previous + "\n";
      }
      previous = line;
      first    = false;
    }
    in.close();
    std::ofstream(file) << all;
  };

  assert(!refused([](const fs::path&) {}));
  const std::vector<std::function<void(const fs::path&)>> spoilers = {
      [](const fs::path& d) { fs::remove(d / "BBN.dat"); },
      [](const fs::path& d) { fs::remove(d / "y_grid.dat"); },
      [&](const fs::path& d) { drop_last_line(d / "rho_tot.dat"); },
      [&](const fs::path& d) { drop_last_line(d / "y_grid.dat"); },
      [](const fs::path& d) {
        std::ofstream(d / "rho_tot.dat", std::ios::app) << "  1.000000000E+00  oops\n";
      },
      [](const fs::path& d) { fs::remove_all(d); },
  };
  for (const auto& spoil : spoilers) {
    assert(refused(spoil));
  }
}

/** The output of a LOW_REHEATING build of v1.4.0. Its rho_tot.dat has the radiation
 *  and, last, the radiation plus the decaying scalar, which is what sets H. Its run
 *  starts colder than its maximum, because the scalar heats the photons first: the rows
 *  before the maximum are dropped, so the network's clock, a falling T_gamma, starts
 *  there. A run that ends with the scalar still there cannot be continued by free
 *  streaming, and is refused. */
void test_low_reheating_format() {
  const BbnStageSamples thermal = SolveNeutrinoDecoupling(BaseInput()).stage;
  const std::size_t n           = thermal.ln_a.size();
  const std::size_t n_y         = thermal.y.size();

  /* Five heating rows in front, each a little colder than the next, with no neutrinos
     yet; and a scalar that decays away over the first half. */
  constexpr std::size_t kHeating = 5;
  BbnStageSamples lr;
  lr.y = thermal.y;
  std::vector<double> scalar;
  for (std::size_t k = 0; k < kHeating; ++k) {
    const double step = 0.01 * static_cast<double>(kHeating - k);
    lr.ln_a.push_back(thermal.ln_a[0] - step);
    lr.z.push_back(thermal.z[0] * std::exp(-2.0 * step)); /* T = z/a rises towards row 0 */
    lr.w.push_back(lr.z.back());
    lr.rho_nu.push_back(0.0);
    lr.rho_rad.push_back(2.0 * thermal.rho_rad[0]);
    scalar.push_back(thermal.rho_rad[0]);
    lr.f_nue.insert(lr.f_nue.end(), n_y, 0.0);
  }
  for (std::size_t i = 0; i < n; ++i) {
    const double phi = i < n / 2 ? thermal.rho_rad[i] * std::exp(-0.05 * static_cast<double>(i))
                                 : 0.0;
    lr.ln_a.push_back(thermal.ln_a[i]);
    lr.z.push_back(thermal.z[i]);
    lr.w.push_back(thermal.w[i]);
    lr.rho_nu.push_back(thermal.rho_nu[i]);
    lr.rho_rad.push_back(thermal.rho_rad[i] + phi);
    scalar.push_back(phi);
    lr.f_nue.insert(lr.f_nue.end(),
                    thermal.f_nue.begin() + static_cast<std::ptrdiff_t>(i * n_y),
                    thermal.f_nue.begin() + static_cast<std::ptrdiff_t>((i + 1) * n_y));
  }

  const fs::path dir = FreshFolder("classpp-fortepiano-low-reheating");
  WriteFortepianoBbnFolder(lr, dir.string(), &scalar);
  const BbnStageSamples read = ReadFortepianoBbnOutput(dir.string());
  assert(read.ln_a.size() == n);
  for (std::size_t i = 0; i < n; ++i) {
    assert(std::fabs(read.ln_a[i] - thermal.ln_a[i]) < 1.0e-9);
    assert(Close(read.rho_rad[i], lr.rho_rad[kHeating + i], 1.0e-9));
  }
  BbnNeutrinoStage stage(read); /* T_gamma falls throughout what was kept */

  /* FortEPiaNO's integrator leaves -6e-18 where f should be 0: read as 0. A negative
     f that is not rounding is refused, by the stage. */
  const std::size_t node   = kHeating * n_y + 11;
  lr.f_nue[node + 3 * n_y] = -6.43e-18;
  WriteFortepianoBbnFolder(lr, dir.string(), &scalar);
  assert(ReadFortepianoBbnOutput(dir.string()).f_nue[11 + 3 * n_y] == 0.0);
  lr.f_nue[node + 3 * n_y] = -1.0e-6;
  WriteFortepianoBbnFolder(lr, dir.string(), &scalar);
  bool refused = false;
  try {
    BbnNeutrinoStage negative(ReadFortepianoBbnOutput(dir.string()));
  }
  catch (const std::exception&) {
    refused = true;
  }
  assert(refused);
  lr.f_nue[node + 3 * n_y] = thermal.f_nue[11 + 3 * n_y];

  /* The scalar still at 1e-3 of the radiation in the last row: refused. */
  scalar.back()     = 1.0e-3 * thermal.rho_rad.back();
  lr.rho_rad.back() = thermal.rho_rad.back() + scalar.back();
  WriteFortepianoBbnFolder(lr, dir.string(), &scalar);
  bool threw = false;
  try {
    ReadFortepianoBbnOutput(dir.string());
  }
  catch (const std::exception&) {
    threw = true;
  }
  assert(threw);
  fs::remove_all(dir);
}

}  // namespace

int main() {
  test_fortran_exponents();
  test_round_trip();
  test_refuses_malformed_folders();
  test_low_reheating_format();
  std::printf("bbn fortepiano tests passed\n");
  return 0;
}
