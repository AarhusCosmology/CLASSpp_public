/** The neutrino density matrices (bbn_density_matrix.h) against FortEPiaNO
 *  (docs/superpowers/specs/2026-12-18-density-matrix-stage-design.md).
 *
 *  The references are fortepiano-opt runs (its explanatory.ini and low_reheating_example.ini,
 *  30 momenta, Radau at 1e-6) with the same physics switched on: neutrino-electron
 *  collisions for all entries, oscillations and matter potentials, with and without the
 *  neutrino-neutrino collisions, and with the QED corrections. Measured 2026-12-18 with harness
 *  benchmarks/low_reheating (runs m2_std and m2_lr3). z must agree to 1e-7, ten times
 *  below the solver's tolerance: -ffast-math reorders the LU's sums differently in each
 *  build, which moves z by about 1e-8 (7.5e-9 at T_RH = 3 MeV, measured 2026-12-18). */

#include "bbn_density_matrix.h"

#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

#include "bbn_nuclides.h"
#include "bbn_solver.h"

namespace {

/** z at x = m_e a, from the stage's samples: FortEPiaNO's references are at x = 35, and a
 *  run continues past it until the pairs are gone. */
double ZAt(const BbnStageSamples& s, double x) {
  const double ln_a = std::log(x / kElectronMassMeV);
  std::size_t best  = 0;
  for (std::size_t i = 0; i < s.ln_a.size(); ++i) {
    if (std::fabs(s.ln_a[i] - ln_a) < std::fabs(s.ln_a[best] - ln_a)) {
      best = i;
    }
  }
  assert(std::fabs(s.ln_a[best] - ln_a) < 1.0e-12);
  return s.z[best];
}

/** FortEPiaNO's 30 nodes below y = 20 (its y_grid.dat): the smallest, a middle one and the
 *  largest, to its ten digits. */
void test_momentum_grid() {
  std::vector<double> y;
  std::vector<double> w3;
  std::vector<double> w0;
  NeutrinoMomentumGrid(30, 20.0, &y, &w3, &w0);
  assert(y.size() == 30);
  assert(std::fabs(y[0] / 8.274318080e-02 - 1.0) < 1.0e-9);
  assert(std::fabs(y[14] / 5.298488730e+00 - 1.0) < 1.0e-9);
  assert(std::fabs(y[29] / 1.984007499e+01 - 1.0) < 1.0e-9);
  /* The weights integrate y^3/(e^y + 1) to 7 pi^4/120 up to the cut at 20. */
  double sum = 0.0;
  for (std::size_t i = 0; i < y.size(); ++i) {
    sum += w3[i] / (std::exp(y[i]) + 1.0);
  }
  assert(std::fabs(sum / (7.0 * std::pow(3.141592653589793, 4) / 120.0) - 1.0) < 1.0e-4);
}

void test_standard_against_fortepiano() {
  NeutrinoMatricesInput in;
  in.rtol                          = 1.0e-6;
  in.nunu                          = false;
  in.qed                           = false;
  const NeutrinoMatricesResult res = SolveNeutrinoMatrices(in);
  std::printf("standard: N_eff %.7f (FortEPiaNO 3.034359), z %.10f (1.399081260)\n",
              res.neff,
              ZAt(res.stage, 35.0));
  assert(std::fabs(res.neff - 3.034359) < 3.0e-6);
  assert(std::fabs(ZAt(res.stage, 35.0) / 1.399081260 - 1.0) < 1.0e-7);
}

void test_low_reheating_against_fortepiano() {
  NeutrinoMatricesInput in;
  in.rtol                          = 1.0e-6;
  in.reheating_mev                 = 3.0;
  in.nunu                          = false;
  in.qed                           = false;
  in.x_start                       = 0.001;
  const NeutrinoMatricesResult res = SolveNeutrinoMatrices(in);
  std::printf("T_RH = 3 MeV: N_eff %.7f (FortEPiaNO 2.067476), z %.10f (1.665749746)\n",
              res.neff,
              ZAt(res.stage, 35.0));
  assert(std::fabs(res.neff - 2.067476) < 3.0e-6);
  assert(std::fabs(ZAt(res.stage, 35.0) / 1.665749746 - 1.0) < 1.0e-7);
  /* The stage starts at the photons' hottest point, which is above the network's start. */
  const double t_first = res.stage.z.front() * std::exp(-res.stage.ln_a.front());
  assert(t_first > 8.6);
}

/** With the neutrino-neutrino collisions for all entries (fortepiano-opt's lopt_nunu_full),
 *  on 12 momenta so that the test is quick: FortEPiaNO gives N_eff = 3.035670 and
 *  z = 1.399007323 (run m3_std_n12). With 30 momenta the two agree to 1e-6 as well
 *  (3.034749 both; at T_RH = 3 MeV 2.140262 / 2.140263), in 27 s here. */
void test_nunu_against_fortepiano() {
  NeutrinoMatricesInput in;
  in.rtol                          = 1.0e-6;
  in.momenta                       = 12;
  in.qed                           = false;
  const NeutrinoMatricesResult res = SolveNeutrinoMatrices(in);
  std::printf("nu-nu, 12 momenta: N_eff %.7f (FortEPiaNO 3.035670), z %.10f (1.399007323)\n",
              res.neff,
              ZAt(res.stage, 35.0));
  assert(std::fabs(res.neff - 3.035670) < 3.0e-6);
  assert(std::fabs(ZAt(res.stage, 35.0) / 1.399007323 - 1.0) < 1.0e-7);
}

/** Everything: also the QED corrections to order e^3 (FortEPiaNO's defaults, without the log
 *  term), 12 momenta. FortEPiaNO: N_eff = 3.044934, z = 1.397910407 (run m4_std_n12). With 30
 *  momenta 3.044032 both, and at T_RH = 3 MeV 2.146234 here against 2.146238. */
void test_full_physics_against_fortepiano() {
  NeutrinoMatricesInput in;
  in.rtol                          = 1.0e-6;
  in.momenta                       = 12;
  const NeutrinoMatricesResult res = SolveNeutrinoMatrices(in);
  std::printf("all terms, 12 momenta: N_eff %.7f (FortEPiaNO 3.044934), z %.10f (1.397910407)\n",
              res.neff,
              ZAt(res.stage, 35.0));
  assert(std::fabs(res.neff - 3.044934) < 3.0e-6);
  assert(std::fabs(ZAt(res.stage, 35.0) / 1.397910407 - 1.0) < 1.0e-7);
}

/** The analytic Jacobian against central differences, at states reached in a standard and a
 *  low-reheating run, with all terms. Measured 2026-12-18: below 1e-6 of each row's largest
 *  entry (8 momenta, x = 0.05, 0.3, 2). */
void test_jacobian() {
  for (double trh : {0.0, 3.0}) {
    NeutrinoMatricesInput in;
    in.momenta       = 8;
    in.reheating_mev = trh;
    in.x_start       = trh > 0.0 ? 0.001 : 0.01;
    for (double x : {0.05, 0.3, 2.0}) {
      const double worst = NeutrinoMatricesJacobianError(in, x);
      std::printf("Jacobian, T_RH %g, x %g: %.2e\n", trh, x, worst);
      assert(worst < 1.0e-5);
    }
  }
}

/** The network runs on the stage of a reheating at 1 MeV, where the spectrum at its start
 *  (8.6 MeV) is at w ~ 0.1 and zero at large momenta: a spline of the ratio to Fermi-Dirac
 *  made it fail there until the stage splined ln g (2026-12-18). With 30 momenta Y_p is
 *  0.2678 and N_eff 0.240. */
void test_network_after_a_reheating_at_1_mev() {
  NeutrinoMatricesInput in;
  in.momenta                         = 12;
  in.reheating_mev                   = 1.0;
  in.x_start                         = 0.001;
  const NeutrinoMatricesResult stage = SolveNeutrinoMatrices(in);
  BbnInput bbn;
  bbn.rates_file          = std::string(__CLASSDIR__) + "/bbn/rates_reaclib.dat";
  bbn.neutrino_rates_file = std::string(__CLASSDIR__) + "/bbn/neutrino_decoupling_rates.dat";
  const BbnResult result  = SolveBbn(bbn, BbnNeutrinoStage(stage.stage));
  std::printf("T_RH = 1 MeV, 12 momenta: N_eff %.4f, Y_p %.5f\n", stage.neff, result.Yp_mass);
  assert(stage.neff > 0.2 && stage.neff < 0.3);
  assert(result.Yp_mass > 0.26 && result.Yp_mass < 0.275);
}

}  // namespace

int main() {
  test_momentum_grid();
  test_standard_against_fortepiano();
  test_low_reheating_against_fortepiano();
  test_nunu_against_fortepiano();
  test_full_physics_against_fortepiano();
  test_jacobian();
  test_network_after_a_reheating_at_1_mev();
  std::printf("bbn density matrix tests passed\n");
  return 0;
}
