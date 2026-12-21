/** The full BBN solve, against the interpolation table it is meant to replace.
 *
 *  Two rules govern how the numbers here are read, and both are deliberate:
 *
 *  - No code is an oracle. PArthENoPE (which produced bbn/sBBN_2017.dat), PRIMAT
 *    and AlterBBN are independent implementations of contested physics.
 *    Agreement raises confidence; it does not make any of them ground truth, and
 *    that includes this one.
 *  - Li7 disagrees with OBSERVATION by roughly a factor three. That is the
 *    cosmological lithium problem, not a defect here, so Li7 is checked against
 *    the range other codes produce and never against data.
 */

#include "bbn_solver.h"

#include <cassert>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "bbn_plasma.h"
#include "bbn_rates.h"
#include "bbn_stage.h"

namespace {

/* The tests below run on the REACLIB file, the default until the tables came: they
   test the solver, and the numbers measured in their comments were measured with it.
   test_rate_files is the one that compares the shipped files. */
std::string RatesFile() {
  return std::string(__CLASSDIR__) + "/bbn/rates_reaclib.dat";
}
std::string TableFile() {
  return std::string(__CLASSDIR__) + "/bbn/sBBN_2017.dat";
}

/** The PArthENoPE grid, read exactly as thermodynamics_module.cpp reads it. */
struct SbbnTable {
  int n_omega = 0;
  int n_delta = 0;
  std::vector<double> omega, delta, Yp;

  double At(int i, int j) const {
    return Yp[static_cast<std::size_t>(j) * n_omega + i];
  }
};

SbbnTable LoadTable() {
  SbbnTable table;
  std::ifstream file(TableFile());
  assert(file.is_open());
  std::string line;
  int row = 0;
  while (std::getline(file, line)) {
    const std::size_t first = line.find_first_not_of(" \t\r");
    if (first == std::string::npos || line[first] < '0' || line[first] > '9') {
      continue;
    }
    std::istringstream in(line);
    if (table.n_omega == 0) {
      in >> table.n_omega >> table.n_delta;
      table.omega.resize(table.n_omega);
      table.delta.resize(table.n_delta);
      table.Yp.resize(static_cast<std::size_t>(table.n_omega) * table.n_delta);
      continue;
    }
    in >> table.omega[row % table.n_omega] >> table.delta[row / table.n_omega] >> table.Yp[row];
    ++row;
  }
  assert(row == static_cast<int>(table.Yp.size()));
  return table;
}

BbnInput BaseInput() {
  BbnInput in;
  in.rates_file          = RatesFile();
  in.neutrino_rates_file = std::string(__CLASSDIR__) + "/bbn/neutrino_decoupling_rates.dat";
  /* The table's own header states it was computed for tau_n = 880.2 s, so the
     comparison is run there. Using the current PDG value instead would compare
     two different physical inputs and call the difference an error. */
  in.tau_n = 880.2;
  return in;
}

/** The headline: Y_p across the table's grid, and which helium convention CLASS's
 *  YHe actually means.
 *
 *  A network produces n_i/n_b. The two candidate conversions differ through the
 *  He4 binding energy by about 0.5%, i.e. ~1.3e-3 in absolute Y_p, so the table
 *  discriminates between them -- and the design deliberately left the question
 *  open for this test rather than assuming an answer.
 *
 *  MEASURED, 2026-09-06, over 42 grid points spanning omega_b in
 *  [0.00998, 0.03493] and DeltaN in [-3, +7]:
 *      Yp = rho_He4/rho_b   mean +9.5e-5, rms 1.2e-4, max |d| 2.2e-4
 *      Yp = 4 * Y_He4       mean +1.4e-3, rms 1.4e-3, max |d| 1.6e-3
 *  The mass fraction wins by a factor of seven, so that is what CLASS is fed.
 *
 *  MEASURED AGAIN, 2026-12-21, over the 20 points below, with the weak rates of
 *  docs/superpowers/specs/2026-12-21-bbn-weak-rate-corrections-design.md (mass
 *  fraction; mean, rms, max |d|):
 *      Born and Coulomb only          -1.29e-3, 1.29e-3, 1.44e-3
 *      with the radiative correction  -7.1e-4,  7.1e-4,  7.8e-4
 *      with the finite nucleon mass   -6.8e-5,  8.4e-5,  1.5e-4
 *      with both (the default)        +5.3e-4,  5.4e-4,  6.6e-4
 *  The 9.5e-5 of September was a cancellation: a Coulomb factor on the positron
 *  channels that should not be there (+1.45e-3) against the two corrections that
 *  were missing (-1.8e-3). The table is PArthENoPE 1.2, whose weak rates predate
 *  PRIMAT's treatment of these corrections; with them this network is 5e-4 above the
 *  table and within 1e-4 of PRIMAT and of PRyMordial (test_weak_corrections_in_Yp).
 *  The choice of convention stands: 4 Y_He4 is 1.9e-3 above the table. */
void test_Yp_against_table() {
  const SbbnTable table = LoadTable();
  double worst_mass     = 0.0;
  double worst_nucleon  = 0.0;

  for (int i : {4, 14, 24, 34, 44}) {
    for (int j : {0, 3, 5, 8}) {
      BbnInput in       = BaseInput();
      in.omega_b        = table.omega[i];
      in.delta_neff     = table.delta[j];
      const BbnResult r = SolveBbn(in);

      const double reference = table.At(i, j);
      worst_mass             = std::max(worst_mass, std::fabs(r.Yp_mass - reference));
      worst_nucleon          = std::max(worst_nucleon, std::fabs(r.Yp_nucleon - reference));
    }
  }

  /* The acceptance target of the design was 5e-4 absolute. The measured 6.6e-4 misses
     it for the reason above; the bound says that it is not more than that. */
  assert(worst_mass < 8.0e-4);
  /* ...and the other convention must fail it, or the comparison would not be
     discriminating and the choice would be unsupported. */
  assert(worst_nucleon > 1.0e-3);
}

/** What each correction to the weak rates is worth in Y_p, against the same
 *  corrections in PRyMordial (Burns, Tait and Valli 2024), run with its switches at
 *  omega_b = 0.02242 and tau_n = 878.4 s in the low-reheating study of December 2026:
 *  radiative (zero temperature, resummed) +5.9e-4, finite nucleon mass +1.21e-3, in
 *  4 Y_He4. MEASURED here, 2026-12-21: +5.82e-4 and +1.212e-3, and +1.805e-3 together.
 *
 *  The absolute value with both is 0.24689, against 0.24703 in PRyMordial and
 *  0.24700 in PRIMAT 0.3.3 at the same lifetime. The 1e-4 that is left was there
 *  before the corrections (0.24660 against 0.24667 with the old rates in both), so it
 *  is not in the weak rates. */
void test_weak_corrections_in_Yp() {
  const auto Yp = [](bool radiative, bool finite_mass) {
    BbnInput in         = BaseInput();
    in.omega_b          = 0.02242;
    in.tau_n            = 878.4;
    in.weak_radiative   = radiative;
    in.weak_finite_mass = finite_mass;
    return SolveBbn(in).Yp_nucleon;
  };
  const double born        = Yp(false, false);
  const double radiative   = Yp(true, false) - born;
  const double finite_mass = Yp(false, true) - born;
  const double both        = Yp(true, true) - born;
  std::printf("weak corrections in Y_p: radiative %+.3e, finite mass %+.3e, both %+.3e (to %.5f)\n",
              radiative,
              finite_mass,
              both,
              born + both);
  assert(std::fabs(radiative - 5.9e-4) < 3.0e-5);
  assert(std::fabs(finite_mass - 1.21e-3) < 3.0e-5);
  /* Each is a small change of the rates, so they add. */
  assert(std::fabs(both - radiative - finite_mass) < 2.0e-5);
  assert(std::fabs(born + both - 0.24703) < 2.0e-4);
}

/** Absolute abundances at the Planck baryon density.
 *
 *  Bounds are the spread across published standard-BBN calculations (PArthENoPE,
 *  PRIMAT, AlterBBN differ at the one-to-few percent level, mostly through which
 *  rate compilation they load), NOT observational values. */
void test_light_element_abundances() {
  BbnInput in       = BaseInput();
  in.omega_b        = 0.02242;
  const BbnResult r = SolveBbn(in);

  /* Published D/H at this omega_b spans roughly 2.44e-5 to 2.58e-5. */
  assert(r.DoverH > 2.30e-5 && r.DoverH < 2.70e-5);
  /* He3/H clusters near 1.04e-5. */
  assert(r.He3overH > 0.90e-5 && r.He3overH < 1.20e-5);
  /* Li7/H predictions cluster near 5e-10. Observations give ~1.6e-10 -- the
     lithium problem. This bound is against the CODES, deliberately. */
  assert(r.Li7overH > 4.0e-10 && r.Li7overH < 6.0e-10);

  /* eta_10 = 273.3 * omega_b to within the mean-mass-per-baryon convention. */
  assert(r.eta10 > 6.0 && r.eta10 < 6.3);

  /* Helium is most of what is not hydrogen, and nothing is negative. */
  for (double Y : r.abundances) {
    assert(Y >= 0.0);
  }
  assert(r.Yp_mass > 0.24 && r.Yp_mass < 0.25);
}

/** The three shipped rate files at the Planck baryon density and tau_n = 879.4 s.
 *
 *  MEASURED 2026-12-21, with the weak rates as they were then:
 *      file                 D/H         He3/H       Li7/H        4 Y_He4
 *      rates_reaclib        2.5088e-5   1.0369e-5   4.857e-10    0.246751
 *      rates_primat2024     2.4369e-5   1.0389e-5   5.540e-10    0.246790
 *      rates_pis2020        2.5103e-5   1.0469e-5   5.409e-10    0.246672
 *  The references are other codes with the same rates, not these numbers: PRIMAT
 *  itself gives 2.4371e-5, 1.0401e-5 and 5.561e-10 and PRyMordial 2.4348e-5, 1.0386e-5
 *  and 5.554e-10 (both with the twelve reactions only, and with weak rates that raise
 *  D/H by 0.07% over ours), and PArthENoPE 3.0, whose three deuterium rates
 *  rates_pis2020 has, 2.51e-5 (Gariazzo et al. 2022; 2.5096e-5 from its public source).
 *  With the fits of rates_reaclib the same comparison was 2.9% and 13% off in D/H and
 *  Li7/H, most of it d(p,gamma)He3 from before LUNA and Be7(n,p)Li7.
 *
 *  Helium does not care: the three files are within 1.2e-4 of each other. */
void test_rate_files() {
  const auto solve = [](const char* file) {
    BbnInput in   = BaseInput();
    in.rates_file = std::string(__CLASSDIR__) + file;
    in.omega_b    = 0.02242;
    in.tau_n      = 879.4;
    return SolveBbn(in);
  };
  const BbnResult reaclib = solve("/bbn/rates_reaclib.dat");
  const BbnResult primat  = solve("/bbn/rates_primat2024.dat");
  const BbnResult pis     = solve("/bbn/rates_pis2020.dat");
  std::printf("  rate files: D/H %.4e %.4e %.4e  He3/H %.4e %.4e %.4e  Li7/H %.4e %.4e %.4e\n",
              reaclib.DoverH,
              primat.DoverH,
              pis.DoverH,
              reaclib.He3overH,
              primat.He3overH,
              pis.He3overH,
              reaclib.Li7overH,
              primat.Li7overH,
              pis.Li7overH);

  /* PRIMAT's rates give PRIMAT's abundances. */
  assert(std::fabs(primat.DoverH / 2.4371e-5 - 1.0) < 3.0e-3);
  assert(std::fabs(primat.He3overH / 1.0401e-5 - 1.0) < 5.0e-3);
  assert(std::fabs(primat.Li7overH / 5.561e-10 - 1.0) < 1.0e-2);
  /* PArthENoPE's deuterium rates give PArthENoPE's deuterium, 3% above. */
  assert(std::fabs(pis.DoverH / 2.51e-5 - 1.0) < 5.0e-3);
  assert(pis.DoverH / primat.DoverH > 1.025 && pis.DoverH / primat.DoverH < 1.035);
  /* The REACLIB fits were the same 3% above PRIMAT, for another reason. */
  assert(reaclib.DoverH / primat.DoverH > 1.025 && reaclib.DoverH / primat.DoverH < 1.035);
  assert(std::fabs(reaclib.Yp_nucleon - primat.Yp_nucleon) < 1.0e-4);
  assert(std::fabs(pis.Yp_nucleon - primat.Yp_nucleon) < 2.0e-4);
}

/** The entropy transfer across e+- annihilation.
 *
 *  (aT)^3 must grow by 11/4 in the instantaneous, massless-electron limit, so the
 *  neutrinos must decouple instantaneously and the plasma be free. The
 *  solver measures this rather than assuming it -- that is what makes the eta
 *  normalization exact -- so agreement with (11/4)^(1/3) to a few times 1e-4 is a
 *  check on the entire plasma sector and the expansion together. */
void test_entropy_transfer() {
  const double ideal = std::pow(11.0 / 4.0, 1.0 / 3.0); /* 1.4010197 */

  /* The approach is from BELOW, and second order in the starting temperature.
     At a finite T9_initial the pairs are not perfectly relativistic, so slightly
     less than the full 11/4 of entropy is available to transfer. Measured
     fractional deficit: -8.09e-5 at T9_initial = 100, -2.02e-5 at 200,
     -5.05e-6 at 400, -7.86e-7 at 1000 -- a factor of four per doubling.

     Measuring the order from the doubling TRIPLE is deliberate: a single refine
     pair |f(2h) - f(h)| is the coarse run's error, not the fine one's, and would
     overstate the accuracy of the finer result. */
  auto deficit_at = [&](double T9_start) {
    BbnInput in         = BaseInput();
    in.neutrino_heating = false;
    in.qed_plasma       = false;
    in.T9_initial       = T9_start;
    const BbnResult r   = SolveBbn(in);
    assert(r.aT_ratio < ideal);
    return ideal - r.aT_ratio;
  };
  const double deficit[3] = {deficit_at(100.0), deficit_at(200.0), deficit_at(400.0)};

  const double order_low  = std::log2(deficit[0] / deficit[1]);
  const double order_high = std::log2(deficit[1] / deficit[2]);
  assert(order_low > 1.7 && order_low < 2.3);
  assert(order_high > 1.7 && order_high < 2.3);

  /* And the default start is already close enough that this is not a limiting
     error anywhere else. */
  assert(deficit[0] / ideal < 2.0e-4);
}

/** N_eff of the Standard Model, piece by piece, against the literature.
 *
 *  Instantaneous decoupling gives 3; the QED equation of state adds ~0.010 and the
 *  heating of the neutrinos by the annihilating pairs ~0.035, together ~0.044
 *  (Mangano et al. 2005; Bennett et al. 2020, arXiv:2008.01074; Escudero 2020,
 *  arXiv:2001.04466). One temperature for all flavours and no chemical potential is
 *  not the full density-matrix calculation, so the total is checked to 3.04, not
 *  3.044.
 *
 *  MEASURED 2026-11-28: 3.00097 instantaneous (the 1e-3 is the finite start, as in
 *  test_entropy_transfer), +0.00962 from QED, +0.03500 from the heating, 3.04528
 *  with both. */
void test_standard_model_neff() {
  auto neff = [](bool heating, bool qed) {
    BbnInput in         = BaseInput();
    in.neutrino_heating = heating;
    in.qed_plasma       = qed;
    return SolveNeutrinoDecoupling(in).neff_standard;
  };
  const double instantaneous = neff(false, false);
  const double qed_only      = neff(false, true) - instantaneous;
  const double heating_only  = neff(true, false) - instantaneous;
  const double both          = neff(true, true);

  assert(std::fabs(instantaneous - 3.0) < 2.0e-3);
  assert(qed_only > 0.008 && qed_only < 0.011);
  assert(heating_only > 0.030 && heating_only < 0.040);
  assert(both > 3.040 && both < 3.048);

  /* With the heating the start no longer biases it: the neutrinos are in
     equilibrium there, whatever the pairs' residual mass does. */
  for (double T9_start : {60.0, 200.0}) {
    BbnInput in   = BaseInput();
    in.T9_initial = T9_start;
    assert(std::fabs(SolveNeutrinoDecoupling(in).neff_standard - both) < 1.0e-5);
  }

  /* The full solve reports the same N_eff as the decoupling alone. */
  assert(std::fabs(SolveBbn(BaseInput()).neff_standard - both) < 1.0e-5);
}

/** The N_eff shift of a varying electron mass, against Escudero et al.'s own code.
 *
 *  The reference is Schoeneberg's N_eff(m_e) table for the H0 World Cup
 *  (schoeneberg/class_public_versions, branch class-bbn-me,
 *  external/bbn/meBBN_2025_primat_linx_Neff.dat), made with nudec_BSM_v2. Over its
 *  3012 points it is a cubic in m_e alone to 1e-7, independent of omega_b and
 *  tau_n:
 *      N_eff = 3.04437 + 0.0658955 d + 0.0278357 d^2 - 0.0030562 d^3,  d = m_e - 1.
 *  A heavier electron annihilates earlier, while the neutrinos are more coupled,
 *  so they take more of its entropy.
 *
 *  MEASURED 2026-11-28: our shift is 2.6% larger at every m_e in [0.8, 1.2]
 *  (-0.01235 against -0.01204 at 0.8, +0.01464 against +0.01427 at 1.2). nudec's
 *  default carries a chemical potential, which ours does not. */
void test_electron_mass_neff() {
  const double lab = SolveNeutrinoDecoupling(BaseInput()).neff_standard;
  for (double m_e : {0.8, 0.9, 1.1, 1.2}) {
    BbnInput in            = BaseInput();
    in.electron_mass       = m_e;
    const double shift     = SolveNeutrinoDecoupling(in).neff_standard - lab;
    const double d         = m_e - 1.0;
    const double reference = d * (0.0658955 + d * (0.0278357 - d * 0.0030562));
    assert(std::fabs(shift / reference - 1.0) < 0.04);
  }
}

/** Helium and deuterium at a varying electron mass, against PRIMAT.
 *
 *  The reference is Schoeneberg's PRIMAT table for the H0 World Cup (same branch,
 *  external/bbn/meBBN_2025_primat.dat): 3071 scattered points over omega_b in
 *  [0.0183, 0.0256] and m_e in [0.8, 1.2]. A cubic in (omega_b, m_e) fits its
 *  helium mass fraction to 9e-6 rms and ln(D/H) to 7e-4 rms; the numbers below
 *  are that fit's differences from m_e = 1, so the codes' different nuclear rates
 *  and N_eff baselines drop out and the response to m_e is what is compared.
 *
 *  MEASURED 2026-11-28 at omega_b = 0.0224: Delta Y_p agrees to 0.2% or better
 *  (-0.01623 against -0.01625 at m_e = 0.8, +0.02094 against +0.02095 at 1.2), and
 *  Delta ln(D/H) to 3% (-0.1154 against -0.1187, +0.0805 against +0.0826). */
void test_electron_mass_abundances() {
  struct Reference {
    double omega_b, m_e, delta_Yp, delta_ln_DH;
  };
  const Reference reference[] = {
      {0.0224, 0.8, -0.01625, -0.1187},
      {0.0224, 0.9, -0.00902, -0.0530},
      {0.0224, 1.1, +0.01020, +0.0440},
      {0.0224, 1.2, +0.02095, +0.0826},
      {0.019, 0.8, -0.01661, -0.1174},
      {0.025, 1.2, +0.02069, +0.0829},
  };
  for (const Reference& ref : reference) {
    BbnInput lab_in         = BaseInput();
    lab_in.tau_n            = 878.4;
    lab_in.omega_b          = ref.omega_b;
    const BbnResult lab     = SolveBbn(lab_in);
    BbnInput varied_in      = lab_in;
    varied_in.electron_mass = ref.m_e;
    const BbnResult varied  = SolveBbn(varied_in);

    const double delta_Yp    = varied.Yp_mass - lab.Yp_mass;
    const double delta_ln_DH = std::log(varied.DoverH / lab.DoverH);
    assert(std::fabs(delta_Yp / ref.delta_Yp - 1.0) < 0.01);
    assert(std::fabs(delta_ln_DH / ref.delta_ln_DH - 1.0) < 0.05);
  }
}

/** Self-convergence. Reported as a comparison of successive refinements, not as
 *  a single refine pair: |f(2h) - f(h)| is the COARSE run's error, so a lone
 *  pair would overstate the accuracy of the fine one. */
void test_self_convergence() {
  BbnInput in = BaseInput();

  in.tolerance             = 1.0e-6;
  const BbnResult loose    = SolveBbn(in);
  in.tolerance             = 1.0e-8;
  const BbnResult tight    = SolveBbn(in);
  in.tolerance             = 1.0e-10;
  const BbnResult tightest = SolveBbn(in);

  const double coarse_step = std::fabs(loose.Yp_mass - tight.Yp_mass);
  const double fine_step   = std::fabs(tight.Yp_mass - tightest.Yp_mass);
  /* Refining must actually buy something, and the default tolerance must sit far
     inside the 5e-4 acceptance target. */
  assert(fine_step < coarse_step);
  assert(fine_step < 1.0e-5);
  assert(std::fabs(tight.DoverH / tightest.DoverH - 1.0) < 1.0e-3);
}

/** Independence from where the integration starts and stops.
 *
 *  The starting temperature is the sharper of the two: above T9 = 10 the REACLIB
 *  fits are extrapolations and the solver holds their argument fixed, relying on
 *  every heavy nuclide being in nuclear statistical equilibrium up there. If that
 *  reasoning were wrong, the answer would depend on T9_initial. */
void test_endpoint_independence() {
  BbnInput in               = BaseInput();
  const BbnResult reference = SolveBbn(in);

  for (double T9_start : {60.0, 200.0, 400.0}) {
    BbnInput start    = BaseInput();
    start.T9_initial  = T9_start;
    const BbnResult r = SolveBbn(start);
    assert(std::fabs(r.Yp_mass - reference.Yp_mass) < 1.0e-4);
    assert(std::fabs(r.DoverH / reference.DoverH - 1.0) < 5.0e-3);
  }

  for (double T9_stop : {0.02, 0.005}) {
    BbnInput stop     = BaseInput();
    stop.T9_final     = T9_stop;
    const BbnResult r = SolveBbn(stop);
    assert(std::fabs(r.Yp_mass - reference.Yp_mass) < 1.0e-5);
    assert(std::fabs(r.DoverH / reference.DoverH - 1.0) < 1.0e-3);
  }
}

/** The neutron lifetime is the single weak-sector input, and Y_p must respond to
 *  it: a longer-lived neutron leaves more neutrons at freeze-out and more helium.
 *  The published sensitivity is dY_p/dtau_n ~ 2e-4 per second. */
void test_neutron_lifetime_sensitivity() {
  BbnInput in                 = BaseInput();
  in.tau_n                    = 870.0;
  const BbnResult short_lived = SolveBbn(in);
  in.tau_n                    = 890.0;
  const BbnResult long_lived  = SolveBbn(in);

  assert(long_lived.Yp_mass > short_lived.Yp_mass);
  const double slope = (long_lived.Yp_mass - short_lived.Yp_mass) / 20.0;
  assert(slope > 1.0e-4 && slope < 3.0e-4);
}

/** The rho_extra seam must actually reach the expansion rate. Extra radiation
 *  makes the universe expand faster, freezing out more neutrons and raising Y_p,
 *  exactly as a positive DeltaN_eff does. */
void test_rho_extra_seam() {
  BbnInput plain          = BaseInput();
  const BbnResult without = SolveBbn(plain);

  BbnInput seeded = BaseInput();
  /* One extra neutrino-like species, expressed through the seam rather than
     through delta_neff, must reproduce delta_neff = 1 closely. */
  const double T_nu_initial = MeVFromT9(plain.T9_initial);
  seeded.rho_extra          = [T_nu_initial](double a) {
    return BbnPlasma::RhoNeutrino(T_nu_initial / a, 1.0);
  };
  const BbnResult via_seam = SolveBbn(seeded);

  BbnInput counted          = BaseInput();
  counted.delta_neff        = 1.0;
  const BbnResult via_delta = SolveBbn(counted);

  assert(via_seam.Yp_mass > without.Yp_mass);
  assert(std::fabs(via_seam.Yp_mass - via_delta.Yp_mass) < 1.0e-6);
}

/** The stage's sampling must not change the answer.
 *
 *  `weak_table_points` is the number of samples the momentum-averaged decoupling hands
 *  the network: the splines of its thermal history and the weak-rate table are both
 *  built on them. Until 2026-12-17 the network also had an exact path, evaluating the
 *  phase-space integrals at every step (weak_table_points = 0), and the table moved
 *  Y_p by 1.8e-10 against it at 512 nodes [measured 2026-09-06]. With the network on a
 *  stage there is no T_nu between samples to evaluate them at, so the reference is
 *  now four times the default sampling.
 *
 *  455 is kept from the code review of #534: tau_end * 454 / 454.0 rounds one ULP
 *  past tau_end, and the last sample was then never written. */
void test_stage_sampling_is_converged() {
  BbnInput dense            = BaseInput();
  dense.weak_table_points   = 2048;
  const BbnResult reference = SolveBbn(dense);

  for (int points : {512, 455}) {
    BbnInput in          = BaseInput();
    in.weak_table_points = points;
    const BbnResult r    = SolveBbn(in);
    assert(std::fabs(r.Yp_mass - reference.Yp_mass) < 1.0e-8);
    assert(std::fabs(r.DoverH / reference.DoverH - 1.0) < 1.0e-7);
    assert(std::fabs(r.Li7overH / reference.Li7overH - 1.0) < 1.0e-5);
  }

  /* A deliberately starved stage must be measurably worse, or the bound above
     would be satisfied by any sampling and would test nothing. */
  BbnInput starved          = BaseInput();
  starved.weak_table_points = 8;
  const BbnResult coarse    = SolveBbn(starved);
  assert(std::fabs(coarse.Yp_mass - reference.Yp_mass) > 1.0e-8);
}

/** The network runs on a stage: SolveBbn(input) is the momentum-averaged decoupling
 *  handed to it, and nothing else
 *  (docs/superpowers/specs/2026-12-17-bbn-neutrino-stage-design.md). */
void test_default_is_the_averaged_stage() {
  const BbnInput in      = BaseInput();
  const BbnResult direct = SolveBbn(in);
  const BbnResult staged = SolveBbn(in, BbnNeutrinoStage(SolveNeutrinoDecoupling(in).stage));
  assert(staged.Yp_mass == direct.Yp_mass);
  assert(staged.DoverH == direct.DoverH);
  assert(staged.neff_standard == direct.neff_standard);
}

/** The electron-neutrino spectrum reaches the n <-> p rates, and only them.
 *
 *  Fewer electron neutrinos at the same expansion rate slow the n <-> p conversion,
 *  so it freezes out earlier, with more neutrons and more helium. That is the half of
 *  low-temperature reheating that no temperature can describe (scoping note of
 *  2026-12-17, section 2). */
void test_spectrum_reaches_the_network() {
  const BbnInput in             = BaseInput();
  const BbnStageSamples samples = SolveNeutrinoDecoupling(in).stage;
  const BbnResult thermal       = SolveBbn(in, BbnNeutrinoStage(samples));

  BbnStageSamples fewer = samples;
  for (double& f : fewer.f_nue) {
    f *= 0.9;
  }
  const BbnResult depleted = SolveBbn(in, BbnNeutrinoStage(fewer));
  assert(depleted.Yp_mass > thermal.Yp_mass + 1.0e-3);
  /* The energy density is the stage's own, not recomputed from the spectrum. */
  assert(depleted.neff_standard == thermal.neff_standard);
}

/** The stage's energy density is what sets H. Adding one free-streaming species to
 *  it must do what delta_neff = 1 does in the decoupling, up to the small response
 *  of the decoupling itself to the faster expansion. */
void test_stage_density_sets_the_expansion() {
  const BbnInput in             = BaseInput();
  const BbnStageSamples samples = SolveNeutrinoDecoupling(in).stage;
  const BbnResult plain         = SolveBbn(in, BbnNeutrinoStage(samples));

  BbnStageSamples heavier = samples;
  for (double& rho : heavier.rho_rad) {
    rho += BbnPlasma::RhoNeutrino(1.0, 1.0); /* comoving: T a = 1 */
  }
  const BbnResult added = SolveBbn(in, BbnNeutrinoStage(heavier));

  BbnInput counted          = in;
  counted.delta_neff        = 1.0;
  const BbnResult via_delta = SolveBbn(counted);

  assert(added.Yp_mass > plain.Yp_mass + 0.01);
  assert(std::fabs(added.Yp_mass - via_delta.Yp_mass) < 1.0e-5);
}

/** A stage must cover the network. It must start at or above T9_initial, and it may
 *  end before T9_final only once the pairs are gone, after which free streaming
 *  continues it exactly. */
void test_stage_must_cover_the_network() {
  const BbnInput in             = BaseInput();
  const BbnStageSamples samples = SolveNeutrinoDecoupling(in).stage;
  const BbnResult full          = SolveBbn(in, BbnNeutrinoStage(samples));

  const auto until = [&samples](double T_mev) {
    BbnStageSamples cut = samples;
    std::size_t keep    = 0;
    while (keep < cut.ln_a.size() && cut.z[keep] / std::exp(cut.ln_a[keep]) >= T_mev) {
      ++keep;
    }
    const std::size_t n_y = cut.y.size();
    cut.ln_a.resize(keep);
    cut.z.resize(keep);
    cut.rho_rad.resize(keep);
    cut.rho_nu.resize(keep);
    cut.w.resize(keep);
    cut.f_nue.resize(keep * n_y);
    return cut;
  };
  const auto rejects = [&in](const BbnStageSamples& s) {
    try {
      SolveBbn(in, BbnNeutrinoStage(s));
    }
    catch (const std::exception&) {
      return true;
    }
    return false;
  };

  /* Ended at m_e/T = 24, after the pairs: continued by free streaming. MEASURED
     2026-12-17: Y_p moves by 5e-11, ln D/H by 2.2e-8 and N_eff by 2.2e-8. N_eff moves
     as much (3.7e-8) when the cut is at m_e/T = 80, where nothing heats the neutrinos
     any more, so that is the decoupling's dense output at an interior sample, good to
     its rtol of 1e-8, against the end point, which ndf15 steps onto. */
  const BbnResult continued = SolveBbn(in, BbnNeutrinoStage(until(kElectronMassMeV / 24.0)));
  assert(std::fabs(continued.Yp_mass - full.Yp_mass) < 1.0e-8);
  assert(std::fabs(continued.DoverH / full.DoverH - 1.0) < 1.0e-7);
  assert(std::fabs(continued.neff_standard - full.neff_standard) < 1.0e-7);

  /* Ended at m_e/T = 5, with the pairs still annihilating: refused. */
  assert(rejects(until(kElectronMassMeV / 5.0)));

  /* Started below T9_initial: refused. */
  BbnStageSamples late   = samples;
  const std::size_t drop = 10;
  const std::size_t n_y  = late.y.size();
  late.ln_a.erase(late.ln_a.begin(), late.ln_a.begin() + drop);
  late.z.erase(late.z.begin(), late.z.begin() + drop);
  late.rho_rad.erase(late.rho_rad.begin(), late.rho_rad.begin() + drop);
  late.rho_nu.erase(late.rho_nu.begin(), late.rho_nu.begin() + drop);
  late.w.erase(late.w.begin(), late.w.begin() + drop);
  late.f_nue.erase(late.f_nue.begin(), late.f_nue.begin() + drop * n_y);
  assert(rejects(late));
}

/** Malformed inputs must fail rather than return an abundance.
 *
 *  SolveBbn is a library entry point, reachable without going through
 *  InputModule's parsing, so it cannot rely on that layer having checked
 *  anything. weak_table_points = 1 is the sharp one: the sampling grid divides by
 *  (points - 1). */
void test_input_guards() {
  const auto rejects = [](const BbnInput& in) {
    try {
      SolveBbn(in);
    }
    catch (const std::exception&) {
      return true;
    }
    return false;
  };

  BbnInput no_rates = BaseInput();
  no_rates.rates_file.clear();
  assert(rejects(no_rates));

  BbnInput inverted   = BaseInput();
  inverted.T9_initial = 0.01;
  inverted.T9_final   = 100.0;
  assert(rejects(inverted));

  for (double bad_tau : {0.0, -878.4}) {
    BbnInput in = BaseInput();
    in.tau_n    = bad_tau;
    assert(rejects(in));
  }

  BbnInput bad_omega = BaseInput();
  bad_omega.omega_b  = 0.0;
  assert(rejects(bad_omega));

  BbnInput bad_tol  = BaseInput();
  bad_tol.tolerance = 0.0;
  assert(rejects(bad_tol));

  /* 0 once meant the exact integrals at every step; with the network on a stage the
     samples are what the network has, so too few of them is refused. */
  for (int bad_points : {0, 1, 2, 3, -8}) {
    BbnInput in          = BaseInput();
    in.weak_table_points = bad_points;
    assert(rejects(in));
  }

  for (double bad_mass : {0.0, -1.0, 3.0}) {
    BbnInput in      = BaseInput();
    in.electron_mass = bad_mass;
    assert(rejects(in));
  }

  /* The heating cannot run without its coefficients, and says so. */
  BbnInput no_coefficients = BaseInput();
  no_coefficients.neutrino_rates_file.clear();
  assert(rejects(no_coefficients));
  BbnInput decoupling_alone = no_coefficients;
  decoupling_alone.rates_file.clear();
  bool decoupling_rejects = false;
  try {
    SolveNeutrinoDecoupling(decoupling_alone);
  }
  catch (const std::exception&) {
    decoupling_rejects = true;
  }
  assert(decoupling_rejects);
}

/** The history: the table CLASS writes as bbn.dat and classy returns from get_bbn().
 *
 *  Its last row is the end state the result reports, so it is checked against the
 *  result rather than against numbers of its own: D/H, Y_p, eta and N_eff must come
 *  out of the table exactly as the solver computed them. Along the way, every row
 *  must conserve baryon number, sum_i A_i Y_i = 1, which no column of the result
 *  sees. */
void test_history_table() {
  const BbnInput in      = BaseInput();
  const BbnResult r      = SolveBbn(in);
  const OutputTable& h   = r.history;
  const std::size_t rows = static_cast<std::size_t>(in.history_rows);
  const std::size_t last = rows - 1;
  const char* abundance[] =
      {"Y_n", "Y_p", "Y_D", "Y_T", "Y_He3", "Y_He4", "Y_Li6", "Y_Li7", "Y_Be7"};

  const std::vector<std::string> expected = {"z",
                                             "t [s]",
                                             "T_g [K]",
                                             "T_nu/T_g",
                                             "eta",
                                             "Y_n",
                                             "Y_p",
                                             "Y_D",
                                             "Y_T",
                                             "Y_He3",
                                             "Y_He4",
                                             "Y_Li6",
                                             "Y_Li7",
                                             "Y_Be7"};
  assert(h.names() == expected);
  assert(h.rows() == rows);
  assert(!h.notes().empty());

  /* The two ends of the integration, and time order in between. */
  const OutputColumn T = h.column("T_g [K]");
  const OutputColumn t = h.column("t [s]");
  const OutputColumn z = h.column("z");
  assert(std::fabs(T[0] / (in.T9_initial * 1.0e9) - 1.0) < 1.0e-14);
  assert(std::fabs(T[last] / (in.T9_final * 1.0e9) - 1.0) < 1.0e-14);
  for (std::size_t i = 1; i < rows; ++i) {
    assert(T[i] < T[i - 1] && t[i] > t[i - 1] && z[i] < z[i - 1]);
  }
  /* Cosmic time: 1/(2H) at the start, 0.74 s (MeV/T)^2 with g* = 10.75 (0.00997 s),
     and 1.32 s (MeV/T)^2 at the end, once the pairs are gone. */
  assert(t[0] > 0.0099 && t[0] < 0.0101);
  assert(std::fabs((t[last] - t[0]) / r.time_final - 1.0) < 1.0e-12);
  const double T_end_mev = MeVFromT9(in.T9_final);
  assert(std::fabs(t[last] * T_end_mev * T_end_mev / 1.32 - 1.0) < 0.01);
  /* After the pairs, T_g a is constant to today. */
  assert(std::fabs((1.0 + z[last]) / (in.T9_final * 1.0e9 / in.T_cmb) - 1.0) < 1.0e-12);
  /* Before them, T_g a grows by (11/4)^(1/3) and a bit (test_entropy_transfer). */
  const double aT_growth = (1.0 + z[0]) / (1.0 + z[last]) * T[last] / T[0];
  /* aT_ratio is the pre-pass's, without the network: the baryons' share of the
     plasma moves it, measured -8.7e-9. */
  assert(std::fabs(aT_growth / r.aT_ratio - 1.0) < 1.0e-7);

  /* The neutrinos start in equilibrium and end as hot as N_eff says. */
  const OutputColumn ratio = h.column("T_nu/T_g");
  assert(std::fabs(ratio[0] - 1.0) < 1.0e-12);
  const double neff_end = 3.0 * std::pow(11.0 / 4.0, 4.0 / 3.0) * std::pow(ratio[last], 4.0);
  assert(std::fabs(neff_end / r.neff_standard - 1.0) < 1.0e-10);

  /* eta falls while the pairs heat the photons, and ends on omega_b's value. */
  const OutputColumn eta = h.column("eta");
  assert(eta[0] > 2.5 * eta[last]);
  assert(std::fabs(eta[last] / r.eta_final - 1.0) < 1.0e-6);

  /* The last row is the reported abundances, and D/H follows from it. */
  /* ndf15 interpolates the last sample to a hair from its final step: measured, only
     Y_n moves, by 1.6e-14 of its 1e-16, which is below the absolute floor. */
  for (int i = 0; i < kBbnNumNuclides; ++i) {
    assert(std::fabs(h.column(abundance[i])[last] / r.abundances[i] - 1.0) < 1.0e-12);
  }
  assert(std::fabs(h.column("Y_D")[last] / h.column("Y_p")[last] / r.DoverH - 1.0) < 1.0e-12);

  /* Baryon number, row by row. */
  double worst = 0.0;
  for (std::size_t row = 0; row < rows; ++row) {
    double baryons = 0.0;
    for (int i = 0; i < kBbnNumNuclides; ++i) {
      baryons += kNuclides[i].A * h.column(abundance[i])[row];
    }
    worst = std::fmax(worst, std::fabs(baryons - 1.0));
  }
  /* Measured 7.7e-12, at rtol 1e-8. */
  assert(worst < 1.0e-9);
  std::printf("BBN history: %zu rows, sum A_i Y_i - 1 at worst %.2e\n", rows, worst);

  /* The last row is the end point for every range, not only the default one. These
     three put tau_end * 399 / 399.0 one ULP past tau_end, so ndf15 never wrote the
     last row: it stayed zero, and z with it (code review of #534). */
  for (const auto& [T9_start, T9_stop] :
       {std::pair{100.0, 0.002}, std::pair{1000.0, 0.02}, std::pair{50.0, 0.03}}) {
    BbnInput range         = BaseInput();
    range.T9_initial       = T9_start;
    range.T9_final         = T9_stop;
    const BbnResult ranged = SolveBbn(range);
    const OutputTable& hr  = ranged.history;
    assert(std::fabs(hr.column("T_g [K]")[last] / (T9_stop * 1.0e9) - 1.0) < 1.0e-14);
    assert(std::fabs(hr.column("Y_p")[last] / ranged.abundances[kNucP] - 1.0) < 1.0e-12);
    assert(std::fabs(hr.column("eta")[last] / ranged.eta_final - 1.0) < 1.0e-6);
    assert(std::fabs((1.0 + hr.column("z")[last]) / (T9_stop * 1.0e9 / range.T_cmb) - 1.0) <
           1.0e-12);
  }

  /* A row count that cannot hold both ends is refused. */
  BbnInput one_row     = BaseInput();
  one_row.history_rows = 1;
  bool refused         = false;
  try {
    SolveBbn(one_row);
  }
  catch (const std::exception&) {
    refused = true;
  }
  assert(refused);
}
}  // namespace

int main() {
  test_Yp_against_table();
  test_weak_corrections_in_Yp();
  test_light_element_abundances();
  test_rate_files();
  test_entropy_transfer();
  test_standard_model_neff();
  test_electron_mass_neff();
  test_electron_mass_abundances();
  test_self_convergence();
  test_endpoint_independence();
  test_neutron_lifetime_sensitivity();
  test_rho_extra_seam();
  test_stage_sampling_is_converged();
  test_default_is_the_averaged_stage();
  test_spectrum_reaches_the_network();
  test_stage_density_sets_the_expansion();
  test_stage_must_cover_the_network();
  test_input_guards();
  test_history_table();
  std::printf("bbn solver tests passed\n");
  return 0;
}
