// Inputs that were ignored without a word, read outside an array or never came back (review of
// 2026-12-28). Each one now either has its effect or is refused with a message that names it.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "cosmology.h"
#include "errors.h"
#include "spectra_module.h"
#include "test_util.h"
#include "thermodynamics_module.h"

namespace {

/* A column of the thermodynamics at z = z_min, z_min + 50, ... below 1500: the table's own redshifts
   depend on the history */
std::vector<double> Samples(FileContent fc, const char* column, double z_min) {
  Cosmology cosmo(fc);
  const OutputTable table = cosmo.GetThermodynamicsModule()->GetOutputTable();
  const OutputColumn z    = table.column("z");
  const OutputColumn y    = table.column(column);
  std::vector<double> samples;
  size_t row = 1;
  for (double at = z_min; at <= 1500.; at += 50.) {
    while (z[row] < at) {
      ++row;
    }
    const double f = (at - z[row - 1]) / (z[row] - z[row - 1]);
    samples.push_back(y[row - 1] + f * (y[row] - y[row - 1]));
  }
  return samples;
}

std::vector<double> FreeElectronFraction(const FileContent& fc) {
  return Samples(fc, "x_e", 50.);
}

/* The energy of decaying dark matter only entered the plasma beside an annihilation. */
void CheckDecayAlone() {
  for (const char* recombination : {"RECFAST", "HyRec"}) {
    FileContent fc = Quiet();
    fc.set("recombination", recombination);
    const std::vector<double> standard = FreeElectronFraction(fc);
    const double cold                  = Samples(fc, "Tb [K]", 5.)[0];
    fc.set("decay", "1e-26");
    /* during reionization x_e is given, and the decays heat the gas in a loop of its own */
    const double hot = Samples(fc, "Tb [K]", 5.)[0];
    std::printf("%s: T_b(z = 5) = %.0f K without and %.0f K with decay\n",
                recombination,
                cold,
                hot);
    assert(cold < 100. && hot > 1000.);
    const std::vector<double> decay = FreeElectronFraction(fc);
    fc.set("annihilation", "1e-30");  // adds nothing by itself
    const std::vector<double> both = FreeElectronFraction(fc);

    double effect     = 0.;
    double difference = 0.;
    for (size_t i = 0; i < decay.size(); ++i) {
      effect     = std::max(effect, std::fabs(decay[i] / standard[i] - 1.));
      difference = std::max(difference, std::fabs(decay[i] / both[i] - 1.));
    }
    std::printf(
        "%s, decay = 1e-26: x_e changes by up to %.2f, and by %.1e with annihilation = 1e-30\n",
        recombination,
        effect,
        difference);
    assert(effect > 1.);  // x_e = 2.8e-4 -> 7.5e-4 at z = 100
    assert(difference < 1e-4);
  }

  FileContent fc = Quiet();
  fc.set("decay", "1e-26");
  const std::vector<double> on_the_spot = FreeElectronFraction(fc);
  fc.set("on the spot", "no");  // was an unread parameter without annihilation
  const std::vector<double> delayed = FreeElectronFraction(fc);
  assert(on_the_spot != delayed);
}

/* RECFAST photoionized with the temperature of the matter: gas that decays heat to 3000 K ionized
   itself completely (x_e = 1 at z = 10, where HyRec has 0.08), or the integration broke down. */
void CheckHeatedGas() {
  std::vector<std::vector<double>> xe;
  for (const char* recombination : {"RECFAST", "HyRec"}) {
    FileContent fc = Quiet();
    fc.set("recombination", recombination);
    fc.set("reio_parametrization", "reio_none");
    fc.set("decay", "5.6e-26");
    xe.push_back(Samples(fc, "x_e", 10.));
  }
  double difference = 0.;
  for (size_t i = 0; i < xe[0].size(); ++i) {
    difference = std::max(difference, std::fabs(xe[0][i] / xe[1][i] - 1.));
  }
  std::printf("x_e with decay = 5.6e-26, RECFAST against HyRec: %.2f\n", difference);
  assert(difference < 0.2);
}

/* In a closed universe the steps in l shrink with the angular scale, and l_linstep = 1 became 0:
   the list of multipoles grew until the memory was full. */
void CheckStepsOfOneMultipole() {
  std::vector<std::vector<double>> tt;
  for (const char* step : {"1", "10"}) {
    FileContent fc = Quiet();
    fc.set("output", "tCl");
    fc.set("Omega_k", "-0.1");
    fc.set("l_max_scalars", "150");
    fc.set("l_linstep", step);
    Cosmology cosmo(fc);
    tt.push_back(cosmo.GetSpectraModule()->cl_output(150).at("tt"));
  }
  double difference = 0.;
  for (int l = 2; l <= 150; ++l) {
    difference = std::max(difference, std::fabs(tt[0][l] / tt[1][l] - 1.));
  }
  std::printf("closed, l_linstep = 1 against 10: %.1e\n", difference);
  assert(difference < 5e-3);
}

template <class E>
void Refuse(std::initializer_list<std::pair<const char*, const char*>> inputs,
            const char* fragment) {
  FileContent fc = Quiet();
  for (const auto& [name, value] : inputs) {
    fc.set(name, value);
  }
  const std::string what = MessageOf<E>([&] { Cosmology(fc).GetThermodynamicsModule(); });
  if (!Contains(what, fragment)) {
    std::printf("expected an error with '%s', got '%s'\n", fragment, what.c_str());
    assert(false);
  }
}

}  // namespace

int main() {
  CheckDecayAlone();
  CheckHeatedGas();
  CheckStepsOfOneMultipole();

  /* a pool without threads crashed, and so did one that the system refused */
  Refuse<std::invalid_argument>({{"threads", "0"}}, "has to be between 1 and 8192");
  Refuse<std::invalid_argument>({{"threads", "-2"}}, "has to be between 1 and 8192");
  Refuse<std::invalid_argument>({{"threads", "100000"}}, "has to be between 1 and 8192");

  /* the entry before the first one was read and written */
  Refuse<std::invalid_argument>({{"Omega_scf", "0.1"},
                                 {"scf_parameters", "10., 0., 0., 0."},
                                 {"scf_tuning_index", "-1"}},
                                "is not an index of the 4 entries");

  /* a reionization that starts today: the table was read before its first row */
  Refuse<std::runtime_error>({{"reio_parametrization", "reio_half_tanh"}, {"z_reio", "0"}},
                             "reionization has to start before today");
  Refuse<std::invalid_argument>({{"reio_parametrization", "reio_inter"},
                                 {"reio_inter_num", "1"},
                                 {"reio_inter_z", "0"},
                                 {"reio_inter_xe", "0"}},
                                "reio_inter needs at least two points");
  std::printf("refused_inputs_test passed\n");
  return 0;
}
