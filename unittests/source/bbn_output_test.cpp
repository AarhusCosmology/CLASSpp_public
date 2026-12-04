// 'write bbn' writes <root>bbn.dat, the history of the solved BBN network, through the
// OutputModule as ./class does; with any YHe but 'network' it is refused when the input is
// read, since only the network has a history
// (docs/superpowers/specs/2026-12-04-bbn-history-output-design.md).
#include <cassert>
#include <cstddef>
#include <exception>
#include <filesystem>
#include <fstream>
#include <random>
#include <sstream>
#include <string>

#include "cosmology.h"
#include "output_module.h"

namespace {

FileContent Input(const std::string& YHe, const std::string& root) {
  FileContent fc;
  fc.set("YHe", YHe);
  fc.set("write bbn", "yes");
  fc.set("root", root);
  fc.set("output", "");
  fc.set("input_verbose", "0");
  fc.set("thermodynamics_verbose", "0");
  fc.set("output_verbose", "0");
  fc.set("write warnings", "no");
  fc.set("write parameters", "no");
  return fc;
}

void WriteBbn(FileContent& fc) {
  Cosmology cosmology{fc};
  OutputModule output_module(cosmology.GetInputModule(),
                             cosmology.GetBackgroundModule(),
                             cosmology.GetThermodynamicsModule(),
                             cosmology.GetPerturbationsModule(),
                             cosmology.GetPrimordialModule(),
                             cosmology.GetNonlinearModule(),
                             cosmology.GetSpectraModule(),
                             cosmology.GetLensingModule());
}

}  // namespace

int main() {
  const std::filesystem::path dir = std::filesystem::temp_directory_path() /
                                    ("classpp_bbn_output_test_" +
                                     std::to_string(std::random_device{}()));
  std::filesystem::create_directories(dir);
  const std::string root = (dir / "run_").string();

  FileContent network = Input("network", root);
  WriteBbn(network);

  // The header ends in the column titles; then 400 rows of 14 numbers.
  std::ifstream file(root + "bbn.dat");
  assert(file.is_open());
  std::string line;
  std::string titles;
  std::size_t rows = 0;
  while (std::getline(file, line)) {
    if (line.rfind('#', 0) == 0) {
      titles = line;
      continue;
    }
    std::istringstream values(line);
    double value       = 0.;
    std::size_t number = 0;
    while (values >> value) {
      ++number;
    }
    assert(number == 14);
    ++rows;
  }
  assert(rows == 400);
  assert(titles.find("1:z") != std::string::npos);
  assert(titles.find("4:T_nu/T_g") != std::string::npos);
  assert(titles.find("14:Y_Be7") != std::string::npos);

  // The sBBN table has no history, and says so before anything is computed.
  FileContent table = Input("BBN", root + "table_");
  bool refused      = false;
  try {
    WriteBbn(table);
  }
  catch (const std::exception& e) {
    refused = std::string(e.what()).find("'write bbn' needs 'YHe = network'") != std::string::npos;
  }
  assert(refused);
  assert(!std::filesystem::exists(root + "table_bbn.dat"));

  std::filesystem::remove_all(dir);
  return 0;
}
