/** The neutrino density matrices (bbn_density_matrix.h) against FortEPiaNO
 *  (docs/superpowers/specs/2026-12-18-density-matrix-stage-design.md).
 *
 *  The references are fortepiano-opt runs (its explanatory.ini and low_reheating_example.ini,
 *  30 momenta, Radau at 1e-6) with the same physics switched on: neutrino-electron
 *  collisions for all entries, oscillations and matter potentials, with and without the
 *  neutrino-neutrino collisions, and with the QED corrections. Measured 2026-12-18 with harness
 *  benchmarks/low_reheating (runs m2_std and m2_lr3). Those runs have the electron momentum
 *  of the annihilation terms on the nodes and the mixing of the example files, which
 *  Fortepiano() sets; one test is against fortepiano-opt's own electron quadrature
 *  (lopt_ann_quad = 8), published in its LOCAL_OPT.md. z must agree to 1e-7, ten times
 *  below the solver's tolerance: -ffast-math reorders the LU's sums differently in each
 *  build, which moves z by about 1e-8 (7.5e-9 at T_RH = 3 MeV, measured 2026-12-18). */

#include "bbn_density_matrix.h"

#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <string>
#include <vector>

#include "bbn_nuclides.h"
#include "bbn_solver.h"

namespace {

/** The settings of the FortEPiaNO runs the first tests compare with: the electron momentum of
 *  the annihilation terms on the nodes, and the mixing of FortEPiaNO's example files. */
NeutrinoMatricesInput Fortepiano() {
  NeutrinoMatricesInput in;
  in.annihilation_points = 0;
  in.sin2_theta12        = 0.307;
  in.sin2_theta13        = 0.0218;
  in.sin2_theta23        = 0.545;
  in.dm21                = 7.53e-5;
  in.dm31                = 2.5283e-3;
  return in;
}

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
  NeutrinoMatricesInput in         = Fortepiano();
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
  NeutrinoMatricesInput in         = Fortepiano();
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
  NeutrinoMatricesInput in         = Fortepiano();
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

/** The nu-e kernels reused at a fixed x (kernel_reuse, fortepiano-opt's lopt_kern_reuse) against
 *  calculated for every z: the production settings, a reheating at 3 MeV, 12 momenta. Part of
 *  the kernels come from the straight line between two kept sets, and the final N_eff and z
 *  stay within 1e-6, a tenth of the tolerance. The solver then takes a slightly different
 *  sequence of steps: here the two N_eff differ by 7e-9, and each is about 1e-8 from a run at
 *  rtol 1e-8 [measured 2026-12-20]. */
void test_kernel_reuse() {
  NeutrinoMatricesInput in;
  in.momenta                              = 12;
  in.reheating_mev                        = 3.0;
  in.x_start                              = 0.001;
  in.kernel_reuse                         = 0.0;
  const NeutrinoMatricesResult calculated = SolveNeutrinoMatrices(in);
  in.kernel_reuse                         = 1.0e-5;
  const NeutrinoMatricesResult reused     = SolveNeutrinoMatrices(in);
  std::printf(
      "kernel reuse: %lld calculated, %lld kept, %lld on the line, against %lld; "
      "N_eff %.9f against %.9f\n",
      reused.kernels_calculated,
      reused.kernels_kept,
      reused.kernels_line,
      calculated.kernels_calculated,
      reused.neff,
      calculated.neff);
  assert(calculated.kernels_kept == 0 && calculated.kernels_line == 0);
  assert(reused.kernels_line > 0);
  assert(reused.kernels_calculated < calculated.kernels_calculated);
  assert(std::fabs(reused.neff - calculated.neff) < 1.0e-6);
  assert(std::fabs(ZAt(reused.stage, 35.0) / ZAt(calculated.stage, 35.0) - 1.0) < 1.0e-6);
}

/** The state is divided by a Fermi-Dirac spectrum of the comoving temperature StateTemperature,
 *  which is what lets a wide grid run after a reheating well below 1 MeV: at 0.5 MeV with 16
 *  momenta below 60 and the spectrum at temperature 1, the variables at the highest momenta reach
 *  1e14 and more, and the run did not end in 90 s. Now it takes a second, and N_eff is 0.035523,
 *  as with 72 to 120 momenta below 60 and with 86 below 80 (0.0355231, 0.0355230, 0.0355230)
 *  [measured 2026-12-23]. The final z must stay below that temperature, at 0.2 MeV too, and the
 *  temperature is 1 without a reheating and after a high one. */
void test_wide_grid_after_a_low_reheating() {
  assert(StateTemperature(0.0) == 1.0);
  assert(StateTemperature(30.0) == 1.0);
  NeutrinoMatricesInput in;
  in.momenta = 16;
  in.y_max   = 60.0;
  in.x_start = 0.001;
  for (double trh : {0.5, 0.2}) {
    in.reheating_mev                 = trh;
    const NeutrinoMatricesResult res = SolveNeutrinoMatrices(in);
    std::printf("T_RH %g MeV, 16 momenta below 60: N_eff %.7f, final z %.6f, T_s %.6f\n",
                trh,
                res.neff,
                res.z_end,
                StateTemperature(trh));
    assert(res.z_end < StateTemperature(trh));
    if (trh == 0.5) {
      assert(std::fabs(res.neff - 0.035523) < 2.0e-5);
    }
  }
}

/** Everything: also the QED corrections to order e^3 (FortEPiaNO's defaults, without the log
 *  term), 12 momenta. FortEPiaNO: N_eff = 3.044934, z = 1.397910407 (run m4_std_n12). With 30
 *  momenta 3.044032 both, and at T_RH = 3 MeV 2.146234 here against 2.146238. */
void test_full_physics_against_fortepiano() {
  NeutrinoMatricesInput in         = Fortepiano();
  in.rtol                          = 1.0e-6;
  in.momenta                       = 12;
  const NeutrinoMatricesResult res = SolveNeutrinoMatrices(in);
  std::printf("all terms, 12 momenta: N_eff %.7f (FortEPiaNO 3.044934), z %.10f (1.397910407)\n",
              res.neff,
              ZAt(res.stage, 35.0));
  assert(std::fabs(res.neff - 3.044934) < 3.0e-6);
  assert(std::fabs(ZAt(res.stage, 35.0) / 1.397910407 - 1.0) < 1.0e-7);
}

/** The electron quadrature of the annihilation terms against fortepiano-opt's (lopt_ann_quad =
 *  8, its LOCAL_OPT.md of 18 Dec 2026): T_RH = 3 MeV, all terms, Radau at 1e-5, 20 momenta,
 *  the example files' mixing. fortepiano-opt: N_eff = 2.137579; 30 / 40 / 60 momenta 2.136611 /
 *  2.136235 / 2.135934, here 2.136608 / 2.136233 / 2.135931 (measured 2026-12-18), the 3e-6
 *  of the original's thermal mass in the electron pressure (its notes). On the nodes 2.146237
 *  at 30 momenta. */
void test_annihilation_quadrature_against_fortepiano_opt() {
  NeutrinoMatricesInput in         = Fortepiano();
  in.annihilation_points           = 8;
  in.momenta                       = 20;
  in.reheating_mev                 = 3.0;
  in.x_start                       = 0.001;
  const NeutrinoMatricesResult res = SolveNeutrinoMatrices(in);
  std::printf(
      "electron quadrature, T_RH = 3 MeV, 20 momenta: N_eff %.7f (fortepiano-opt "
      "2.137579)\n",
      res.neff);
  assert(std::fabs(res.neff - 2.137579) < 1.0e-5);
}

/** The masses from their sum and the splittings: the sum and the splittings hold above the
 *  ordering's smallest sum, which is the lightest massless; below it the smallest sum's masses
 *  scale down, continuously. */
void test_neutrino_masses() {
  for (NeutrinoOrdering ordering : {NeutrinoOrdering::normal, NeutrinoOrdering::inverted}) {
    NeutrinoMatricesInput in;
    SetNeutrinoMixing(ordering, &in);
    const double minimum = MinimalNeutrinoMassSum(in.dm21, in.dm31);
    const int lightest   = ordering == NeutrinoOrdering::normal ? 0 : 2;
    for (double sum : {minimum, 0.07, 0.12, 0.3}) {
      if (sum < minimum) {
        continue;
      }
      const std::array<double, 3> m = NeutrinoMasses(sum, in.dm21, in.dm31);
      assert(std::fabs(m[0] + m[1] + m[2] - sum) < 1.0e-13);
      assert(std::fabs(m[1] * m[1] - m[0] * m[0] - in.dm21) < 1.0e-12);
      assert(std::fabs(m[2] * m[2] - m[0] * m[0] - in.dm31) < 1.0e-12);
      assert(m[lightest] <= m[0] && m[lightest] <= m[1] && m[lightest] <= m[2]);
    }
    const std::array<double, 3> at_minimum = NeutrinoMasses(minimum, in.dm21, in.dm31);
    assert(at_minimum[lightest] < 1.0e-12);
    const std::array<double, 3> half       = NeutrinoMasses(0.5 * minimum, in.dm21, in.dm31);
    const std::array<double, 3> just_above = NeutrinoMasses(minimum * (1 + 1e-9), in.dm21, in.dm31);
    for (int i = 0; i < 3; ++i) {
      assert(std::fabs(half[i] - 0.5 * at_minimum[i]) < 1.0e-15);
      assert(std::fabs(just_above[i] - at_minimum[i]) < 1.0e-5);
    }
    const std::array<double, 3> zero = NeutrinoMasses(0.0, in.dm21, in.dm31);
    assert(zero[0] == 0.0 && zero[1] == 0.0 && zero[2] == 0.0);
    std::printf("%s ordering: smallest sum %.6f eV\n",
                ordering == NeutrinoOrdering::normal ? "normal" : "inverted",
                minimum);
  }
  bool refused = false;
  try {
    NeutrinoMasses(-0.01, 7.5e-5, 2.5e-3);
  }
  catch (const std::exception&) {
    refused = true;
  }
  assert(refused);
}

/** The analytic Jacobian against central differences, at states reached in a standard and a
 *  low-reheating run, with all terms (8 momenta, x = 0.05, 0.3, 2). Largest differences,
 *  relative to each row's largest entry: 6e-6 without a reheating, and at T_RH = 3 MeV 2e-3 at
 *  x = 0.05 and 2e-4 later [measured 2026-12-26, Apple Clang and GCC on x86]. A slope floor of
 *  R4Scalar that rises with the state's f_eq gives 0.6 at x = 0.05. Do not add a lower T_RH at
 *  that x: at 0.5 to 2 MeV the occupations at large momenta are then below the difference step,
 *  and the check gives 0.2 to 1.5 with any f_eq. */
void test_jacobian() {
  for (double trh : {0.0, 3.0}) {
    NeutrinoMatricesInput in;
    in.momenta       = 8;
    in.reheating_mev = trh;
    in.x_start       = trh > 0.0 ? 0.001 : 0.01;
    for (double x : {0.05, 0.3, 2.0}) {
      const double worst = NeutrinoMatricesJacobianError(in, x);
      std::printf("Jacobian, T_RH %g, x %g: %.2e\n", trh, x, worst);
      const double limit = trh == 0.0 ? 1.0e-4 : (x < 0.1 ? 2.0e-2 : 2.0e-3);
      assert(worst < limit);
    }
  }
}

/** Just after the start of a low reheating the plasma is cold in comoving units (z ~ 0.03), and
 *  neighbouring nodes at large momenta hold occupations many orders of magnitude apart. There
 *  the nu-nu term's r4, interpolated in ln(1/f - 1), is a geometric mean, whose slope has no
 *  bound as an occupation goes to zero, and the Jacobian takes it at no less than 1e-10 f_FD
 *  (Solver::R4Scalar). Measured 2026-12-26 (30 momenta, x = 1.0001e-3): 3e-4 to 1.5e-3 of each
 *  row's largest entry, 0.12 to 0.33 without the floor. Not tighter: below the floor the
 *  right-hand side goes as a power of the occupation, and the differences depend on their step. */
void test_jacobian_early_in_a_reheating() {
  for (double trh : {3.0, 4.9173821038503664, 10.0}) {
    NeutrinoMatricesInput in;
    in.momenta         = 30;
    in.reheating_mev   = trh;
    in.x_start         = 0.001;
    const double worst = NeutrinoMatricesJacobianError(in, 0.0010001);
    std::printf("Jacobian early in a reheating, T_RH %g: %.2e\n", trh, worst);
    assert(worst < 5.0e-3);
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

/* ndf15, with the analytic Jacobian and the RMS norm that radau5 uses, on the standard history. Its
   local errors add up to more than radau5's, hence the smaller tolerance. */
void test_ndf15_agrees_with_radau5() {
  NeutrinoMatricesInput in;
  in.threads                          = 4;
  const NeutrinoMatricesResult radau5 = SolveNeutrinoMatrices(in);
  in.ndf15                            = true;
  in.rtol                             = 1.0e-8;
  const NeutrinoMatricesResult ndf15  = SolveNeutrinoMatrices(in);
  std::printf("ndf15: N_eff %.7f, radau5 %.7f; right-hand sides %lld / %lld\n",
              ndf15.neff,
              radau5.neff,
              ndf15.stats.derivs_evaluations,
              radau5.stats.derivs_evaluations);
  assert(std::fabs(ndf15.neff - radau5.neff) < 1.0e-5);
  /* The Jacobian is the analytic one: a differenced one costs hundreds of them each. */
  assert(ndf15.stats.derivs_evaluations < 1000);
  assert(std::fabs(ndf15.z_end / radau5.z_end - 1.0) < 1.0e-6);
  for (int flavour = 0; flavour < 3; ++flavour) {
    for (std::size_t i = 0; i < ndf15.y.size(); ++i) {
      assert(std::fabs(ndf15.f_flavour[flavour][i] / radau5.f_flavour[flavour][i] - 1.0) < 1.0e-4);
    }
  }
}

int main() {
  test_momentum_grid();
  test_standard_against_fortepiano();
  test_low_reheating_against_fortepiano();
  test_nunu_against_fortepiano();
  test_full_physics_against_fortepiano();
  test_kernel_reuse();
  test_wide_grid_after_a_low_reheating();
  test_annihilation_quadrature_against_fortepiano_opt();
  test_neutrino_masses();
  test_jacobian();
  test_jacobian_early_in_a_reheating();
  test_network_after_a_reheating_at_1_mev();
  std::printf("bbn density matrix tests passed\n");
  test_ndf15_agrees_with_radau5();
  return 0;
}
