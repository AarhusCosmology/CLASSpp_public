// 'bbn_neutrinos' picks the neutrino stage that 'YHe = network' runs on: the
// momentum-averaged decoupling ('averaged', the default) or a FortEPiaNO run's save_BBN
// output ('fortepiano', with 'bbn_fortepiano_output' naming its folder), or the density
// matrices solved by CLASS ('density_matrix', after a low reheating with
// 'bbn_reheating_temperature') (docs/superpowers/specs/2026-12-17-bbn-neutrino-stage-design.md,
// 2026-12-18-density-matrix-stage-design.md).
//
// The averaged stage, written in FortEPiaNO's format, must give CLASS the default Y_He
// and D/H. A FortEPiaNO stage fixes the radiation content and the electron mass, so a
// run that changes either is refused, as are the keys outside 'YHe = network'.
#include <cassert>
#include <cmath>
#include <exception>
#include <filesystem>
#include <functional>
#include <random>
#include <string>

#include "../tools/bbn_fortepiano_writer.h"
#include "bbn_solver.h"
#include "cosmology.h"
#include "thermodynamics_module.h"

namespace {

FileContent Input() {
  FileContent fc;
  fc.set("YHe", "network");
  fc.set("output", "");
  fc.set("input_verbose", "0");
  fc.set("thermodynamics_verbose", "0");
  fc.set("write warnings", "no");
  return fc;
}

bool Refused(FileContent fc) {
  try {
    Cosmology cosmology{fc};
    cosmology.GetThermodynamicsModule();
  }
  catch (const std::exception&) {
    return true;
  }
  return false;
}

}  // namespace

int main() {
  const std::filesystem::path dir = std::filesystem::temp_directory_path() /
                                    ("classpp_bbn_neutrino_stage_test_" +
                                     std::to_string(std::random_device{}()));
  std::filesystem::create_directories(dir);

  /* The averaged stage at CLASS's own BBN settings, which are BbnInput's defaults. */
  BbnInput in;
  in.neutrino_rates_file = std::string(__CLASSDIR__) + "/bbn/neutrino_decoupling_rates.dat";
  WriteFortepianoBbnFolder(SolveNeutrinoDecoupling(in).stage, dir.string());

  FileContent averaged = Input();
  Cosmology reference{averaged};
  const auto ref = reference.GetThermodynamicsModule();

  FileContent fortepiano = Input();
  fortepiano.set("bbn_neutrinos", "fortepiano");
  fortepiano.set("bbn_fortepiano_output", dir.string());
  Cosmology staged{fortepiano};
  const auto run = staged.GetThermodynamicsModule();
  assert(std::fabs(run->YHe_ - ref->YHe_) < 1.0e-7);
  assert(std::fabs(run->DoverH_ / ref->DoverH_ - 1.0) < 1.0e-7);

  /* Saying 'averaged' is the default. */
  FileContent explicit_default = Input();
  explicit_default.set("bbn_neutrinos", "averaged");
  Cosmology same{explicit_default};
  assert(same.GetThermodynamicsModule()->YHe_ == ref->YHe_);

  const auto with = [&fortepiano](const std::function<void(FileContent&)>& change) {
    FileContent fc = fortepiano;
    change(fc);
    return fc;
  };
  /* The keys exist for the network only, and the folder is required. */
  assert(Refused(with([](FileContent& fc) { fc.set("YHe", "BBN"); })));
  assert(Refused(with([](FileContent& fc) { fc.set("YHe", "0.25"); })));
  FileContent no_folder = Input();
  no_folder.set("bbn_neutrinos", "fortepiano");
  assert(Refused(no_folder));
  FileContent folder_alone = Input();
  folder_alone.set("bbn_fortepiano_output", dir.string());
  assert(Refused(folder_alone));
  assert(Refused(with([](FileContent& fc) { fc.set("bbn_neutrinos", "momentum"); })));
  /* The stage fixes the radiation and the electron mass. */
  assert(Refused(with([](FileContent& fc) { fc.set("N_ur", "4.046"); })));
  assert(Refused(with([](FileContent& fc) {
    fc.set("varying_fundamental_constants", "instantaneous");
    fc.set("varying_me", "1.05");
  })));

  /* 'density_matrix': the 3x3 density matrices solved by CLASS (12 momenta here, for speed,
     below y = 20: twelve nodes up to 30 are too sparse for the cold start after a reheating).
     In a standard history Y_He is the averaged stage's to the distortions' few 1e-5; after a
     reheating at 3 MeV the electron neutrinos are too few, n/p freezes out early, and Y_He
     rises by about 0.008 (0.2530 with 60 momenta). */
  FileContent matrices = Input();
  matrices.set("bbn_neutrinos", "density_matrix");
  matrices.set("bbn_density_matrix_momenta", "12");
  matrices.set("bbn_density_matrix_y_max", "20");
  Cosmology solved{matrices};
  const auto standard = solved.GetThermodynamicsModule();
  assert(std::fabs(standard->YHe_ - ref->YHe_) < 3.0e-4);
  FileContent reheated = matrices;
  reheated.set("bbn_reheating_temperature", "3");
  Cosmology low{reheated};
  const auto after = low.GetThermodynamicsModule();
  assert(after->YHe_ > ref->YHe_ + 5.0e-3);
  assert(after->DoverH_ < ref->DoverH_);
  /* T_RH belongs to it alone, and must be positive. Radiation beside the density matrices
     joins their expansion (unittests/species/bbn_neutrino_sector_test.cpp). */
  FileContent stray = Input();
  stray.set("bbn_reheating_temperature", "3");
  assert(Refused(stray));
  FileContent negative = reheated;
  negative.set("bbn_reheating_temperature", "-1");
  assert(Refused(negative));

  std::filesystem::remove_all(dir);
  return 0;
}
