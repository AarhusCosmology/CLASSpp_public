#pragma once

/** Test utility: write a neutrino stage in the format of FortEPiaNO's save_BBN output
 *  (sources/output.f90 and sources/config.f90), so the reader can be tested without
 *  third-party data. FortEPiaNO writes every number as Fortran 1P,E17.9; this writes the
 *  same digits with C's %17.9E, which differs only in keeping the E of a three-digit
 *  exponent, a case bbn_fortepiano_test covers separately.
 *
 *  Without `scalar` it is the v1.2.0 format of a standard build. With it, it is the
 *  v1.4.0 format of a LOW_REHEATING build: BBN.dat gains d(a^4 rho_nu)/dx (written as 0;
 *  the reader does not use it), and rho_tot.dat gains a third column, the radiation plus
 *  the scalar. s.rho_rad is then that sum, and `scalar` its scalar part, one per sample. */

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "bbn_nuclides.h"
#include "bbn_stage.h"
#include "constants.h"

inline void WriteFortepianoBbnFolder(const BbnStageSamples& s,
                                     const std::string& folder,
                                     const std::vector<double>* scalar = nullptr) {
  const auto open = [&folder](const char* name) {
    std::FILE* f = std::fopen((folder + "/" + name).c_str(), "w");
    if (f == nullptr) {
      std::perror(name);
      std::abort();
    }
    return f;
  };
  const std::size_t n_y = s.y.size();

  std::FILE* y_grid = open("y_grid.dat");
  for (double y : s.y) {
    std::fprintf(y_grid, "%17.9E\n", y);
  }
  std::fclose(y_grid);

  std::FILE* bbn  = open("BBN.dat");
  std::FILE* tot  = open("rho_tot.dat");
  std::FILE* diag = open("nuDens_diag1_BBN.dat");
  for (std::size_t i = 0; i < s.ln_a.size(); ++i) {
    /* x = m_e a. */
    const double x = kElectronMassMeV * std::exp(s.ln_a[i]);
    std::fprintf(bbn, "%17.9E%17.9E%17.9E%17.9E", x, s.z[i], s.w[i], s.rho_nu[i]);
    if (scalar != nullptr) {
      std::fprintf(bbn, "%17.9E\n", 0.0);
      std::fprintf(tot, "%17.9E%17.9E%17.9E\n", x, s.rho_rad[i] - (*scalar)[i], s.rho_rad[i]);
    }
    else {
      std::fprintf(bbn, "\n");
      std::fprintf(tot, "%17.9E%17.9E\n", x, s.rho_rad[i]);
    }
    std::fprintf(diag, "%17.9E%17.9E", x, s.z[i]);
    for (std::size_t j = 0; j < n_y; ++j) {
      std::fprintf(diag, "%17.9E", s.f_nue[i * n_y + j]);
    }
    std::fprintf(diag, "\n");
  }
  std::fclose(bbn);
  std::fclose(tot);
  std::fclose(diag);
}
