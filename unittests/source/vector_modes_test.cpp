// Vector modes (Cyril Pitrou's, class_public v3.4.0; Khalife & Pitrou 2410.03612) on whole runs.
// The numbers were measured on 2026-11-27 at these settings (benchmarks/vectors/test_numbers.py).
// Where two runs should agree exactly, they differ by the rounding of the build, amplified by the
// ODE: 1e-6 to 6e-6 in EE and BB (clang with and without fast-math, GCC 13 with it), against
// 1e-3 or more from a mistake in a basis or a gauge term. Those bounds are kDrift.
//
// - Gauge invariance. The synchronous and the Newtonian gauge give the same C_l. EE and BB agree
//   to ~1e-6; TT to ~1e-3 (oct), the time sampling of the late temperature source, which sits on
//   the j = 1 radial function in one gauge and on j = 2 in the other (perturb_sampling_stepsize
//   0.06 -> 0.0075 takes the oct gap from 5.8e-4 to 6.9e-5 median at l_max_vectors = 1500).
// - The two photon bases solve the same equations in flat space: with long hierarchies they
//   agree to the truncation (< 1e-6).
// - In curved space only the TAM basis is exact for m = 1: it stays gauge invariant, and the
//   optimal basis moves EE at l = 2 by -12.6% / +9.6% (iso) and -52% / +86% (oct) at
//   Omega_k = +-0.05. A mistake in either basis's curved-space terms moves these numbers.
// - ncdm with vector_method = exact, m = 0.5 eV: gauge invariant once both gauges use one
//   momentum grid (tol_ncdm sets both tol_ncdm_synchronous and tol_ncdm_newtonian).
// - CAMB 2.0.5's vector mode is the regular mode of Lewis (astro-ph/0403583), which is `iso`,
//   with the same normalisation (V = sigma = 1 initially, A_v = r_v A_s, n_v = 0 scale
//   invariant): its TT (AccuracyBoost 2, benchmarks/vectors/camb_vec.py) is embedded below.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "cosmology.h"
#include "spectra_module.h"

namespace {

using Cls  = std::map<std::string, std::vector<double>>;
using Keys = std::vector<std::pair<const char*, const char*>>;

constexpr int kLmax     = 500;
constexpr double kDrift = 5e-5;

Cls Spectra(const Keys& keys, int l_max = kLmax) {
  FileContent fc;
  fc.set("output", "tCl,pCl");
  fc.set("modes", "v");
  fc.set("l_max_vectors", std::to_string(l_max));
  for (const auto& [key, value] : keys) {
    fc.set(key, value);
  }
  fc.set("input_verbose", "0");
  fc.set("write warnings", "no");
  fc.set("write parameters", "no");
  Cosmology cosmology{fc};
  return cosmology.GetSpectraModule()->cl_output(l_max);
}

Keys With(Keys keys, const Keys& more) {
  keys.insert(keys.end(), more.begin(), more.end());
  return keys;
}

// max over l in [l_lo, l_hi] of |a/b - 1| for one spectrum
double MaxRel(const Cls& a, const Cls& b, const char* key, int l_lo = 2, int l_hi = kLmax) {
  double dev = 0.;
  for (int l = l_lo; l <= l_hi; ++l) {
    dev = std::max(dev, std::abs(a.at(key)[l] / b.at(key)[l] - 1.));
  }
  return dev;
}

/* Newtonian against synchronous; l_hi leaves out the top of the l range, where the curved-space
   C_l still depend on l_max_vectors (open space, oct BB passes through zero at l = 492) */
void CheckGauges(const Keys& keys, double tt_bound, const char* what, int l_hi = kLmax) {
  const Cls s     = Spectra(With(keys, {{"gauge", "synchronous"}}));
  const Cls n     = Spectra(With(keys, {{"gauge", "newtonian"}}));
  const double tt = MaxRel(n, s, "tt", 2, l_hi);
  const double ee = MaxRel(n, s, "ee", 2, l_hi);
  const double bb = MaxRel(n, s, "bb", 2, l_hi);
  std::printf("%s: newtonian/synchronous TT %.2e EE %.2e BB %.2e\n", what, tt, ee, bb);
  assert(tt < tt_bound);
  assert(ee < kDrift);
  assert(bb < kDrift);
}

void test_gauge_invariance_flat() {
  for (const char* basis : {"tam", "optimal"}) {
    CheckGauges({{"ic_v", "iso"}, {"hierarchy", basis}}, 2e-4, "flat, iso");
    CheckGauges({{"ic_v", "oct"}, {"hierarchy", basis}}, 2e-3, "flat, oct");
  }
}

void test_bases_agree_in_flat_space() {
  const Keys longer = {{"l_max_g_vec", "40"}, {"l_max_pol_g_vec", "40"}, {"l_max_ur_vec", "60"}};
  for (const char* ic : {"iso", "oct"}) {
    const Cls tam = Spectra(With(longer, {{"ic_v", ic}, {"hierarchy", "tam"}}));
    const Cls opt = Spectra(With(longer, {{"ic_v", ic}, {"hierarchy", "optimal"}}));
    for (const char* key : {"tt", "ee", "bb"}) {
      const double dev = MaxRel(tam, opt, key);
      std::printf("flat, %s, long hierarchies, %s: max |tam/optimal - 1| = %.2e\n", ic, key, dev);
      assert(dev < kDrift);
    }
  }
}

void test_curved_space() {
  struct Case {
    const char* ic;
    const char* Omega_k;
    double ee2; /* optimal/TAM - 1, EE at l = 2 */
  };
  for (const Case& c : {Case{"iso", "0.05", -0.1261},
                        Case{"iso", "-0.05", 0.0960},
                        Case{"oct", "0.05", -0.5164},
                        Case{"oct", "-0.05", 0.8599}}) {
    const Keys keys = {{"ic_v", c.ic}, {"Omega_k", c.Omega_k}};
    char what[64];
    std::snprintf(what, sizeof(what), "Omega_k = %s, %s, TAM", c.Omega_k, c.ic);
    CheckGauges(With(keys, {{"hierarchy", "tam"}}), 3e-3, what, 400);

    const Cls tam    = Spectra(With(keys, {{"hierarchy", "tam"}}));
    const Cls opt    = Spectra(With(keys, {{"hierarchy", "optimal"}}));
    const double ee2 = opt.at("ee")[2] / tam.at("ee")[2] - 1.;
    std::printf("Omega_k = %s, %s: EE at l = 2, optimal/TAM - 1 = %+.4f\n", c.Omega_k, c.ic, ee2);
    assert(std::abs(ee2 - c.ee2) < 2e-3);
  }
}

void test_ncdm_exact_gauge_invariance() {
  CheckGauges({{"ic_v", "oct"},
               {"N_ur", "2.0328"},
               {"N_ncdm", "1"},
               {"m_ncdm", "0.5"},
               {"vector_method", "exact"},
               {"tol_ncdm", "1e-5"}},
              2e-3,
              "ncdm exact, m = 0.5 eV, oct");
}

void test_iso_is_camb_regular_mode() {
  const Cls cl = Spectra({{"ic_v", "iso"},
                          {"h", "0.6736"},
                          {"omega_b", "0.02237"},
                          {"omega_cdm", "0.12"},
                          {"A_s", "2.1e-9"},
                          {"r_v", "1"},
                          {"n_v", "0"},
                          {"N_ur", "3.044"},
                          {"N_ncdm", "0"},
                          {"YHe", "0.245"},
                          {"tau_reio", "0.0544"}},
                         1000);
  /* CAMB 2.0.5, vector_mode = 0, massless_neutrinos = 3.044, AccuracyBoost = lAccuracyBoost = 2:
     raw C_l^TT, dimensionless */
  const std::pair<int, double> camb[] = {{2, 2.678490e-09},
                                         {10, 1.017076e-10},
                                         {100, 1.156212e-12},
                                         {500, 3.057541e-14},
                                         {1000, 3.935873e-15}};
  for (const auto& [l, tt] : camb) {
    const double dev = cl.at("tt")[l] / tt - 1.;
    std::printf("iso against CAMB's regular vector mode, TT at l = %d: %+.1e\n", l, dev);
    assert(std::abs(dev) < 2e-3);
  }
}

}  // namespace

int main() {
  /* unbuffered, so that a failed assertion still shows the numbers before it */
  std::setvbuf(stdout, nullptr, _IONBF, 0);
  test_gauge_invariance_flat();
  test_bases_agree_in_flat_space();
  test_curved_space();
  test_ncdm_exact_gauge_invariance();
  test_iso_is_camb_regular_mode();
  std::printf("vector modes test passed\n");
  return 0;
}
