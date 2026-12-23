#pragma once

/** @file bbn_rates.h Forward rates from a data file, as REACLIB fits or as tables; reverse
 *  rates by detailed balance.
 *
 *  Design: docs/superpowers/specs/2026-09-06-bbn-nuclear-network-design.md section 4, and
 *  docs/superpowers/specs/2026-12-21-bbn-tabulated-rates-design.md for the tables.
 *
 *  Forward rates are DATA, read from the file named by bbn_rates_file. A reaction is given
 *  either by REACLIB seven-parameter sets, which sum, or by a table of the rate against T9,
 *  which is the form the recent evaluations are published in. Reverse rates are not data:
 *  they are computed here from the nuclide degeneracies and masses in
 *  bbn_nuclides.h. There is deliberately no way to supply a reverse rate, so a
 *  wrong rate file produces a wrong abundance -- which a test can catch -- rather
 *  than a violation of detailed balance, which shows up only as a slow drift away
 *  from nuclear statistical equilibrium and looks like a solver problem.
 */

#include <string>
#include <vector>

#include "bbn_reactions.h"

/** Rate units, stated once because getting them wrong is the classic BBN bug:
 *
 *    two-body forward       <sigma v>            [cm^3 s^-1]   (already /N_A)
 *    two-body reverse       <sigma v>            [cm^3 s^-1]
 *    radiative-capture reverse (photodisintegration)           [s^-1]
 *
 *  The asymmetry is real, not an inconsistency: a radiative capture a+b -> c has
 *  two massive particles on one side and one on the other, so detailed balance
 *  carries a leftover thermal factor with dimensions of number density. */
class BbnRates {
 public:
  /** Loads and validates the whole network. Throws (severe) if the file is
   *  missing, malformed, names a reaction the code does not know, or omits one it
   *  does. There are no defaults: a missing rate must fail loudly rather than
   *  quietly produce a plausible-looking abundance.
   *
   *  A line is either `<reaction> <label> a0 ... a6`, one REACLIB set, or
   *  `<reaction> <label> table <T9> <rate>`, one point of a table. A reaction with
   *  both kinds of line is refused, and so is a table with fewer than four points,
   *  with temperatures that do not increase, with a rate that is not positive, or
   *  that ends below kReaclibT9Max. */
  explicit BbnRates(const std::string& rates_file);

  /** Forward rate at T9 = T / 10^9 K. Throws (severe) below the first point of a
   *  tabulated rate: a table is not extrapolated downwards. */
  double Forward(int reaction, double T9) const;

  /** Reverse rate at T9, by detailed balance from the forward rate. */
  double Reverse(int reaction, double T9) const;

  /** Reverse/forward ratio -- the pure detailed-balance factor, independent of
   *  any rate data. Exposed so bbn_rates_test can check it against an
   *  independently computed Saha equilibrium without going through a rate file. */
  double ReverseOverForward(int reaction, double T9) const;

 private:
  /** One REACLIB seven-parameter set. Several may apply to one reaction; they sum. */
  struct FitSet {
    double a[7];
  };

  /** Detailed balance factorizes as C * T^(3/2 * surplus) * exp(-Q/T), where the
   *  constant collects the degeneracies, the masses and the unit conversion. None
   *  of that depends on temperature, so it is formed once in the constructor
   *  rather than rebuilt per nuclide per reaction on every right-hand side --
   *  which is where a pow() call per nuclide used to come from. */
  struct DetailedBalance {
    double constant; /**< C, including the identical-particle prefactors */
    double q_mev;    /**< Q-value, positive for exothermic */
    int surplus;     /**< massive reactants minus massive products */
  };

  /** A tabulated rate: the natural cubic spline of ln(N_A <sigma v>) in ln(T9) through the
   *  points of the file. Empty for a reaction given by fit sets. */
  struct Table {
    std::vector<double> ln_t9;
    std::vector<double> ln_rate;
    std::vector<double> dd; /**< second derivatives of the spline at the points */
  };

  std::vector<std::vector<FitSet>> sets_; /**< indexed by BbnReactionIndex */
  std::vector<Table> tables_;             /**< indexed by BbnReactionIndex */
  std::vector<DetailedBalance> balance_;  /**< indexed by BbnReactionIndex */
  std::string source_file_;
};

/** The thermal number-density scale (m T / 2 pi hbar^2)^{3/2} in cm^-3 of the
 *  Maxwell-Boltzmann equilibrium density n^eq = g (scale) exp((mu - m)/T). m is the NUCLEAR
 *  mass: the atomic electrons take no part in the reaction, and unlike in the Q-value these
 *  factors do not cancel when the two sides have different particle counts. Detailed balance
 *  takes it at T = 1 MeV, once per nuclide, and puts the powers of T in later. */
double ThermalScale(const BbnNuclide& nuc, double T_mev);

/** Temperature conversions. T9 is the natural variable for reaction rates
 *  (REACLIB is written in it); MeV is the natural variable for everything else. */
/** Upper end of the REACLIB fits' validity, and of the tables. Above this the
 *  argument of a fit or a table is held fixed; see the comment in BbnRates::Forward
 *  for why that is safe and why simply starting the integration lower is not. */
inline constexpr double kReaclibT9Max = 10.0;

inline constexpr double kMeVPerT9 = 8.617333262e-2; /* k_B * 10^9 K, in MeV */

constexpr double MeVFromT9(double T9) {
  return T9 * kMeVPerT9;
}
