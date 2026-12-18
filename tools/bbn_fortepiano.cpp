#include "bbn_fortepiano.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <initializer_list>
#include <sstream>
#include <vector>

#include "bbn_nuclides.h"
#include "errors.h"

double ParseFortranDouble(const std::string& token) {
  std::string text = token;
  for (char& c : text) {
    if (c == 'D' || c == 'd') {
      c = 'E';
    }
  }
  /* A sign after the first character that does not follow an E is an exponent
     whose letter Fortran dropped. */
  for (std::size_t i = 1; i < text.size(); ++i) {
    if ((text[i] == '+' || text[i] == '-') && text[i - 1] != 'E' && text[i - 1] != 'e') {
      text.insert(i, 1, 'E');
      break;
    }
  }
  char* end          = nullptr;
  const double value = std::strtod(text.c_str(), &end);
  class_test_severe(text.empty() || end != text.c_str() + text.size(),
                    "'%s' is not a number",
                    token.c_str());
  return value;
}

namespace {

/** The rows of a whitespace-separated table. Every row has the same number of numbers,
 *  one of `allowed`; it is returned in *columns. */
std::vector<std::vector<double>> ReadTable(const std::string& path,
                                           std::initializer_list<std::size_t> allowed,
                                           std::size_t* columns = nullptr) {
  std::ifstream file(path);
  class_test_severe(!file.is_open(), "cannot open the FortEPiaNO output file '%s'", path.c_str());
  std::vector<std::vector<double>> rows;
  std::string line;
  while (std::getline(file, line)) {
    std::istringstream in(line);
    std::vector<double> row;
    std::string token;
    while (in >> token) {
      try {
        row.push_back(ParseFortranDouble(token));
      }
      catch (const std::exception&) {
        class_stop_severe("malformed number '%s' in '%s', row %zu",
                          token.c_str(),
                          path.c_str(),
                          rows.size() + 1);
      }
    }
    if (row.empty()) {
      continue;
    }
    const bool known = std::find(allowed.begin(), allowed.end(), row.size()) != allowed.end();
    const bool same  = rows.empty() || row.size() == rows.front().size();
    class_test_severe(!known || !same,
                      "'%s', row %zu, has %zu numbers, which is not the number FortEPiaNO "
                      "writes there or not that of the rows before it",
                      path.c_str(),
                      rows.size() + 1,
                      row.size());
    rows.push_back(row);
  }
  class_test_severe(rows.empty(), "the FortEPiaNO output file '%s' is empty", path.c_str());
  if (columns != nullptr) {
    *columns = rows.front().size();
  }
  return rows;
}

/** A scalar this far below the radiation at the last row is gone: freezing a^4 rho
 *  there misses at most this in H, after the network's last weak rate. */
constexpr double kScalarGone = 1.0e-6;

/** FortEPiaNO's integrator leaves an occupation that should be 0 at -6e-18, 3e-17 of the
 *  row's largest (fortepiano-opt, T_RH = 3 MeV, 5 of 15000 values, above 16 MeV
 *  [M]). Below this fraction of the row's largest, a negative f is that rounding and is
 *  read as 0; a larger one is the run's, and the stage refuses it. */
constexpr double kNegativeRounding = 1.0e-12;

}  // namespace

BbnStageSamples ReadFortepianoBbnOutput(const std::string& folder) {
  const auto in_folder = [&folder](const char* name) { return folder + "/" + name; };

  const auto y_rows     = ReadTable(in_folder("y_grid.dat"), {1});
  const std::size_t n_y = y_rows.size();
  /* v1.2.0 writes 4 columns, v1.4.0 adds d(a^4 rho_nu)/dx. */
  const auto bbn = ReadTable(in_folder("BBN.dat"), {4, 5});
  /* 2 columns, or 3 in a LOW_REHEATING build: the last is the one that sets H. */
  std::size_t tot_columns = 0;
  const auto tot          = ReadTable(in_folder("rho_tot.dat"), {2, 3}, &tot_columns);
  const auto diag         = ReadTable(in_folder("nuDens_diag1_BBN.dat"), {2 + n_y});

  class_test_severe(bbn.size() != tot.size() || bbn.size() != diag.size(),
                    "the FortEPiaNO output in '%s' disagrees on its rows: %zu in BBN.dat, %zu in "
                    "rho_tot.dat, %zu in nuDens_diag1_BBN.dat",
                    folder.c_str(),
                    bbn.size(),
                    tot.size(),
                    diag.size());

  const std::size_t last = bbn.size() - 1;
  if (tot_columns == 3) {
    class_test(tot[last][2] > tot[last][1] * (1.0 + kScalarGone),
               "the FortEPiaNO run in '%s' ends at x = %g with the scalar at %g of the "
               "radiation, so the stage cannot be continued by free streaming: run it to a "
               "larger x_fin",
               folder.c_str(),
               bbn[last][0],
               tot[last][2] / tot[last][1] - 1.0);
  }

  /* The rows from the maximum of T_gamma = z m_e / x on: before it the scalar is
     still heating the photons. */
  std::size_t first = 0;
  for (std::size_t i = 1; i < bbn.size(); ++i) {
    if (bbn[i][1] / bbn[i][0] > bbn[first][1] / bbn[first][0]) {
      first = i;
    }
  }

  BbnStageSamples s;
  for (const auto& row : y_rows) {
    s.y.push_back(row[0]);
  }
  for (std::size_t i = first; i < bbn.size(); ++i) {
    const double x = bbn[i][0];
    class_test_severe(
        std::fabs(tot[i][0] / x - 1.0) > 1.0e-9 || std::fabs(diag[i][0] / x - 1.0) > 1.0e-9,
        "the FortEPiaNO output in '%s' disagrees on x in row %zu: %.10g, %.10g, %.10g",
        folder.c_str(),
        i + 1,
        x,
        tot[i][0],
        diag[i][0]);
    class_test_severe(!(x > 0.0), "x = %g in row %zu of '%s'", x, i + 1, folder.c_str());
    s.ln_a.push_back(std::log(x / kElectronMassMeV));
    s.z.push_back(bbn[i][1]);
    s.w.push_back(bbn[i][2]);
    s.rho_nu.push_back(bbn[i][3]);
    s.rho_rad.push_back(tot[i][tot_columns - 1]);
    const double largest = *std::max_element(diag[i].begin() + 2, diag[i].end());
    for (auto it = diag[i].begin() + 2; it != diag[i].end(); ++it) {
      const bool rounding = *it < 0.0 && -*it <= kNegativeRounding * largest;
      s.f_nue.push_back(rounding ? 0.0 : *it);
    }
  }
  return s;
}
