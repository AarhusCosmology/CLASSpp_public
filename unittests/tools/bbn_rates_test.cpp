/** Reaction-rate data file, its guards, and detailed balance.
 *
 *  The point of the detailed-balance check is that it is INDEPENDENT: the
 *  reverse rate the solver uses is built from per-nuclide thermal scales, while
 *  the expectation here groups the masses into a single ratio. Both come from the
 *  same physics, but a transposed index or a dropped degeneracy in one would not
 *  appear in the other.
 */

#include "bbn_rates.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>

#include "constants.h"

namespace {

std::string RatesFile() {
  return std::string(__CLASSDIR__) + "/bbn/rates_reaclib.dat";
}
/** The three shipped files: REACLIB fits only, and the two with tables. */
const char* const kShippedFiles[] = {"/bbn/rates_reaclib.dat",
                                     "/bbn/rates_primat2024.dat",
                                     "/bbn/rates_pis2020.dat"};
std::string Shipped(const char* name) {
  return std::string(__CLASSDIR__) + name;
}
std::string TempFile(const char* name) {
  return std::string("/tmp/bbn_rates_test_") + name;
}

bool Close(double a, double b, double rtol) {
  return std::fabs(a - b) <= rtol * std::fabs(b);
}

/* (1 MeV)^3 in cm^-3, recomputed here rather than shared, so that a wrong
   conversion constant in bbn_rates.cpp cannot agree with itself. */
const double kMeV3ToInvCm3 = std::pow(1.0 / 1.973269804e-11, 3.0);

/** Reverse/forward ratio, grouping masses instead of forming a thermal scale per
 *  nuclide. Independent arithmetic, same physics. */
double ExpectedReverseOverForward(const BbnReaction& r, double T9) {
  const double T = MeVFromT9(T9);

  double ratio      = ReactionPrefactor(r.reactants, r.n_reactants) /
                      ReactionPrefactor(r.products, r.n_products);
  double mass_ratio = 1.0;
  assert(r.n_reactants <= static_cast<int>(std::size(r.reactants)) &&
         r.n_products <= static_cast<int>(std::size(r.products)));
  for (int i = 0; i < r.n_reactants; ++i) {
    ratio      *= kNuclides[r.reactants[i]].g;
    mass_ratio *= NuclearMassMeV(kNuclides[r.reactants[i]]);
  }
  for (int i = 0; i < r.n_products; ++i) {
    ratio      /= kNuclides[r.products[i]].g;
    mass_ratio /= NuclearMassMeV(kNuclides[r.products[i]]);
  }

  /* One leftover factor of (m T / 2 pi)^{3/2} per unbalanced massive particle. */
  const int surplus  = r.n_reactants - r.n_products;
  ratio             *= std::pow(mass_ratio, 1.5);
  ratio             *= std::pow(T / (2.0 * _PI_), 1.5 * surplus);
  ratio             *= std::pow(kMeV3ToInvCm3, surplus);

  return ratio * std::exp(-ReactionQValueMeV(r) / T);
}

void test_network_topology_is_conserved() {
  for (const auto& rxn : kReactions) {
    int A_in  = 0;
    int Z_in  = 0;
    int A_out = 0;
    int Z_out = 0;
    for (int i = 0; i < rxn.n_reactants; ++i) {
      A_in += kNuclides[rxn.reactants[i]].A;
      Z_in += kNuclides[rxn.reactants[i]].Z;
    }
    for (int i = 0; i < rxn.n_products; ++i) {
      A_out += kNuclides[rxn.products[i]].A;
      Z_out += kNuclides[rxn.products[i]].Z;
    }
    assert(A_in == A_out);
    assert(Z_in == Z_out);
    /* Every reaction in this network is exothermic in the written direction. */
    assert(ReactionQValueMeV(rxn) > 0.0);
  }
  /* Spot-check two Q-values against their measured values, so a corrupted mass
     table cannot pass merely by being self-consistent. */
  assert(Close(ReactionQValueMeV(kReactions[kRxnNPG]), 2.2246, 1.0e-4));
  assert(Close(ReactionQValueMeV(kReactions[kRxnTDN]), 17.589, 1.0e-4));
}

void test_identical_particle_prefactors() {
  /* d + d must carry 1/2; li7 + p -> he4 + he4 must carry it on the product side. */
  assert(ReactionPrefactor(kReactions[kRxnDDN].reactants, 2) == 0.5);
  assert(ReactionPrefactor(kReactions[kRxnDDN].products, 2) == 1.0);
  assert(ReactionPrefactor(kReactions[kRxnLi7PA].reactants, 2) == 1.0);
  assert(ReactionPrefactor(kReactions[kRxnLi7PA].products, 2) == 0.5);
}

void test_detailed_balance() {
  const BbnRates rates(RatesFile());
  for (int r = 0; r < kBbnNumReactions; ++r) {
    for (double T9 : {0.05, 0.2, 1.0, 3.0, 10.0}) {
      const double got  = rates.ReverseOverForward(r, T9);
      const double want = ExpectedReverseOverForward(kReactions[r], T9);
      assert(Close(got, want, 1.0e-10));
      /* And the composed reverse rate is exactly forward times that ratio. */
      assert(Close(rates.Reverse(r, T9), rates.Forward(r, T9) * got, 1.0e-12));
    }
  }
}

void test_rates_are_positive_and_finite() {
  for (const char* file : kShippedFiles) {
    const BbnRates rates(Shipped(file));
    for (int r = 0; r < kBbnNumReactions; ++r) {
      for (double T9 = 0.01; T9 <= 100.0; T9 *= 1.4) {
        const double f = rates.Forward(r, T9);
        assert(std::isfinite(f) && f >= 0.0);
        assert(std::isfinite(rates.Reverse(r, T9)));
      }
    }
  }
}

/* The fit ceiling: above kReaclibT9Max the fit argument is frozen, so the forward
   rate stops changing -- while the reverse rate keeps responding to temperature
   through the Q-value, because that is thermodynamics rather than a fit. Without
   the ceiling the a5*T9^{5/3} term reaches exp(207) at T9 = 100. */
void test_fit_ceiling() {
  /* A tabulated rate is held at the ceiling in the same way as a fit. */
  for (const char* file : kShippedFiles) {
    const BbnRates shipped(Shipped(file));
    for (int r = 0; r < kBbnNumReactions; ++r) {
      const double at_max = shipped.Forward(r, kReaclibT9Max);
      assert(Close(shipped.Forward(r, 50.0), at_max, 1.0e-14));
      assert(Close(shipped.Forward(r, 100.0), at_max, 1.0e-14));
      assert(shipped.Forward(r, 1.0) != at_max);
    }
  }
  const BbnRates rates(RatesFile());
  /* The reverse rate must still vary above the ceiling, or equilibrium would be
     frozen at the wrong composition. */
  assert(!Close(rates.ReverseOverForward(kRxnNPG, 100.0),
                rates.ReverseOverForward(kRxnNPG, 50.0),
                1.0e-6));
}

/* Absence must be fatal, never silently zero: a reaction with no coefficients
   would evaluate to a perfectly valid-looking rate of exactly zero. */
void test_guards_fail_loudly() {
  bool threw = false;
  try {
    BbnRates missing("/nonexistent/rates.dat");
  }
  catch (const std::exception&) {
    threw = true;
  }
  assert(threw);

  /* A file naming a reaction the code does not know. */
  const std::string unknown = TempFile("unknown.dat");
  {
    std::ofstream out(unknown);
    out << "not_a_reaction  xx  1 0 0 0 0 0 0\n";
  }
  threw = false;
  try {
    BbnRates bad(unknown);
  }
  catch (const std::exception&) {
    threw = true;
  }
  assert(threw);

  /* A file that is well-formed but incomplete. */
  const std::string incomplete = TempFile("incomplete.dat");
  {
    std::ofstream out(incomplete);
    out << kReactions[kRxnNPG].name << "  xx  1 0 0 0 0 0 0\n";
  }
  threw = false;
  try {
    BbnRates partial(incomplete);
  }
  catch (const std::exception&) {
    threw = true;
  }
  assert(threw);

  /* A malformed coefficient row. */
  const std::string malformed = TempFile("malformed.dat");
  {
    std::ofstream out(malformed);
    out << kReactions[kRxnNPG].name << "  xx  1 2 3\n";
  }
  threw = false;
  try {
    BbnRates bad_row(malformed);
  }
  catch (const std::exception&) {
    threw = true;
  }
  assert(threw);
}

/** One REACLIB set, a constant rate exp(2), for every reaction but `except`: what a test
 *  file needs for the reactions it does not tabulate. */
std::string AllReactionsAsFits(int except) {
  std::string lines;
  for (int r = 0; r < kBbnNumReactions; ++r) {
    if (r != except) {
      lines += std::string(kReactions[r].name) + "  xx  2 0 0 0 0 0 0\n";
    }
  }
  return lines;
}

/** A smooth rate with the temperature dependence of a charged-particle reaction:
 *  T9^(-2/3) exp(-4.26 / T9^(1/3)) with a slowly varying factor. */
double SmoothRate(double T9) {
  return 4.0e8 * std::pow(T9, -2.0 / 3.0) * std::exp(-4.26 / std::cbrt(T9)) * (1.0 + 0.3 * T9);
}

/** The temperatures of the published tables, which the shipped files use. */
const double kTableT9[] = {0.001, 0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.01,
                           0.011, 0.012, 0.013, 0.014, 0.015, 0.016, 0.018, 0.02,  0.025, 0.03,
                           0.04,  0.05,  0.06,  0.07,  0.08,  0.09,  0.1,   0.11,  0.12,  0.13,
                           0.14,  0.15,  0.16,  0.18,  0.2,   0.25,  0.3,   0.35,  0.4,   0.45,
                           0.5,   0.6,   0.7,   0.8,   0.9,   1.0,   1.25,  1.5,   1.75,  2.0,
                           2.5,   3.0,   3.5,   4.0,   5.0,   6.0,   7.0,   8.0,   9.0,   10.0};

/** A tabulated rate returns its points, and between them the spline of ln(rate) in
 *  ln(T9) follows a smooth rate on the published temperatures.
 *
 *  MEASURED 2026-12-21 for the rate above: between the points the spline is off by
 *  1.8e-5 at worst over 0.01 <= T9 <= 10 and by 4.4e-6 below T9 = 0.5. */
void test_table_interpolates() {
  const std::string file = TempFile("table.dat");
  {
    std::ofstream out(file);
    out.precision(17);
    for (double T9 : kTableT9) {
      out << kReactions[kRxnDPG].name << "  xx  table  " << T9 << "  " << SmoothRate(T9) << "\n";
    }
    out << AllReactionsAsFits(kRxnDPG);
  }
  const BbnRates rates(file);
  const double avogadro = 6.02214076e23;
  for (double T9 : kTableT9) {
    assert(Close(rates.Forward(kRxnDPG, T9) * avogadro, SmoothRate(T9), 1.0e-13));
  }
  double worst     = 0.0;
  double worst_low = 0.0;
  for (double T9 = 0.01; T9 < 10.0; T9 *= 1.013) {
    const double off = std::fabs(rates.Forward(kRxnDPG, T9) * avogadro / SmoothRate(T9) - 1.0);
    worst            = std::max(worst, off);
    if (T9 < 0.5) {
      worst_low = std::max(worst_low, off);
    }
  }
  std::printf("  table: spline off by %.1e at worst, %.1e below T9 = 0.5\n", worst, worst_low);
  assert(worst < 1.0e-4);
  assert(worst_low < 2.0e-5);
  /* The other reactions are still their fits. */
  assert(Close(rates.Forward(kRxnNPG, 1.0) * avogadro, std::exp(2.0), 1.0e-14));

  /* Below its first point a table is not extrapolated. */
  bool threw = false;
  try {
    (void) rates.Forward(kRxnDPG, 0.0005);
  }
  catch (const std::exception&) {
    threw = true;
  }
  assert(threw);
}

/** The shipped tables are the published numbers. Three rows of each deuterium
 *  reaction, typed from the papers and not from the file: Moscoso et al. (2021),
 *  table 4, and Gomez Inesta et al. (2017), table 3. And the d(p,gamma)He3 fit of
 *  the REACLIB file, Descouvemont et al. (2004), is 6 to 11% below the table between
 *  T9 = 0.3 and 2, which is the difference the LUNA measurement made. */
void test_shipped_tables_are_the_published_rates() {
  const BbnRates rates(Shipped("/bbn/rates_primat2024.dat"));
  const double avogadro = 6.02214076e23;
  struct Row {
    int reaction = 0;
    double T9    = 0.0;
    double rate  = 0.0;
  };
  const Row rows[] = {
      {kRxnDPG, 0.1, 5.755e+00},
      {kRxnDPG, 0.5, 1.290e+02},
      {kRxnDPG, 1.0, 3.640e+02},
      {kRxnDDN, 0.1, 2.516e+05},
      {kRxnDDN, 0.5, 5.788e+06},
      {kRxnDDN, 1.0, 1.440e+07},
      {kRxnDDP, 0.1, 2.418e+05},
      {kRxnDDP, 0.5, 5.113e+06},
      {kRxnDDP, 1.0, 1.233e+07},
  };
  for (const Row& row : rows) {
    assert(Close(rates.Forward(row.reaction, row.T9) * avogadro, row.rate, 1.0e-12));
  }
  const BbnRates reaclib(RatesFile());
  for (double T9 : {0.3, 0.5, 1.0, 2.0}) {
    const double ratio = reaclib.Forward(kRxnDPG, T9) / rates.Forward(kRxnDPG, T9);
    assert(ratio > 0.88 && ratio < 0.95);
  }
}

/** What a table must not be. */
void test_table_guards_fail_loudly() {
  const auto refused = [](const std::string& name, const std::string& table_lines) {
    const std::string file = TempFile(name.c_str());
    {
      std::ofstream out(file);
      out << table_lines << AllReactionsAsFits(kRxnDPG);
    }
    try {
      BbnRates bad(file);
    }
    catch (const std::exception&) {
      return true;
    }
    return false;
  };
  const std::string dpg  = std::string(kReactions[kRxnDPG].name) + "  xx  table  ";
  const std::string p1   = dpg + "0.01 1\n";
  const std::string p2   = dpg + "0.1 2\n";
  const std::string p3   = dpg + "1 3\n";
  const std::string p4   = dpg + "10 4\n";
  const std::string good = p1 + p2 + p3 + p4;
  assert(!refused("table_good.dat", good));
  /* Fewer than four points. */
  assert(refused("table_short.dat", p2 + p3 + p4));
  /* Temperatures that do not increase. */
  assert(refused("table_order.dat", p1 + p3 + p2 + p4));
  /* A rate that is not positive. */
  assert(refused("table_sign.dat", p1 + dpg + "0.1 0\n" + p3 + p4));
  /* A table that ends below the ceiling. */
  assert(refused("table_low.dat", p1 + p2 + p3 + dpg + "5 4\n"));
  /* A point with a missing number. */
  assert(refused("table_cut.dat", good + dpg + "20\n"));
  /* The same reaction as a table and as a fit. */
  const std::string fit = std::string(kReactions[kRxnDPG].name) + "  xx  1 0 0 0 0 0 0\n";
  assert(refused("table_both.dat", good + fit));
}

}  // namespace

int main() {
  test_network_topology_is_conserved();
  test_identical_particle_prefactors();
  test_detailed_balance();
  test_rates_are_positive_and_finite();
  test_fit_ceiling();
  test_guards_fail_loudly();
  test_table_interpolates();
  test_shipped_tables_are_the_published_rates();
  test_table_guards_fail_loudly();
  std::printf("bbn rates tests passed\n");
  return 0;
}
