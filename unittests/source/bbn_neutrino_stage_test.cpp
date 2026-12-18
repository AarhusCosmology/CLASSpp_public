// 'bbn_neutrinos' picks the neutrino stage that 'YHe = network' runs on: the
// momentum-averaged decoupling ('averaged', the default) or a FortEPiaNO run's save_BBN
// output ('fortepiano', with 'bbn_fortepiano_output' naming its folder)
// (docs/superpowers/specs/2026-12-17-bbn-neutrino-stage-design.md).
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

  std::filesystem::remove_all(dir);
  return 0;
}
