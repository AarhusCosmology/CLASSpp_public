/** @file ncdm_test_util.h  Set-up shared by the tests of the NCDM family. */
#ifndef NCDM_TEST_UTIL_H
#define NCDM_TEST_UTIL_H

#include <memory>
#include <string>

#include "background.h"
#include "parser.h"
#include "species/dncdm_species.h"
#include "species/ncdm_base_species.h"

inline NcdmSettings TestSettings() {
  NcdmSettings s{};
  s.h           = 0.67;
  s.T_cmb       = 2.7255;
  s.tol_ncdm    = 1e-3;
  s.tol_ncdm_bg = 1e-5;
  s.tol_M_ncdm  = 1e-8;
  return s;
}

inline background MakeBackground() {
  background pba{};
  pba.H0       = 2.2e-4;
  pba.Omega0_g = 5.4e-5;  // finite radiation so the ctor's k_rad guess is regular
  return pba;
}

/** A decaying species "dncdm1", on the automatic grids or on one trapezoid grid of `bins`
 *  equal bins for background and perturbations, which stops at max_q = 15. */
inline std::unique_ptr<DNCDMSpecies> MakeDncdm(const background* pba,
                                               int bins                     = 0,
                                               const NcdmSettings& settings = TestSettings()) {
  FileContent fc;
  fc.set("dncdm1.type", "ncdm_decay_dr");
  fc.set("dncdm1.m", "1.0");
  fc.set("dncdm1.Gamma", "1e3");
  fc.set("dncdm1.Omega_dncdmdr", "0.001");
  if (bins > 0) {
    fc.set("dncdm1.quadrature_strategy", "3");  // qm_trapz
    fc.set("dncdm1.momenta_bins", std::to_string(bins));
  }
  return std::make_unique<DNCDMSpecies>(&fc, "dncdm1", settings, pba, /*bgm=*/nullptr);
}

/** The layout of q_size bins of l_max + 1 multipoles each, starting at slot idx0. */
inline void FillNcdmLayout(NCDMBaseSpecies::PerturbLayout& l, int q_size, int l_max, int idx0) {
  l.q_size = q_size;
  l.l_max  = l_max;
  l.index_per_q.clear();
  for (int iq = 0; iq < q_size; ++iq) {
    l.index_per_q.push_back(idx0 + iq * (l_max + 1));
  }
}

#endif
