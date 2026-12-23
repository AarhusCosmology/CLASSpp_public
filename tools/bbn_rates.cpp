#include "bbn_rates.h"

#include <cmath>
#include <fstream>
#include <sstream>

#include "arrays.h"
#include "bbn_plasma.h"
#include "constants.h"
#include "cubic_spline.h"
#include "errors.h"

namespace {

constexpr double kAvogadro = 6.02214076e23;

}  // namespace

double ThermalScale(const BbnNuclide& nuc, double T_mev) {
  const double theta = NuclearMassMeV(nuc) * T_mev / (2.0 * _PI_);
  return std::pow(theta, 1.5) / BbnPlasma::InvCm3ToMeV3();
}

BbnRates::BbnRates(const std::string& rates_file) : source_file_(rates_file) {
  sets_.resize(kBbnNumReactions);
  tables_.resize(kBbnNumReactions);

  std::ifstream file(rates_file);
  class_test_severe(!file.is_open(),
                    "could not open BBN reaction-rate file '%s'",
                    rates_file.c_str());

  std::string line;
  int line_number = 0;

  while (std::getline(file, line)) {
    ++line_number;
    const std::size_t first = line.find_first_not_of(" \t\r");
    if (first == std::string::npos || line[first] == '#') {
      continue;
    }

    /* Two kinds of line: seven REACLIB coefficients, or the word 'table' and one
       point (T9, rate) of a tabulated rate. */
    std::istringstream in(line);
    std::string name;
    std::string label;
    std::string kind;
    FitSet set{};
    double point_t9   = 0.0;
    double point_rate = 0.0;
    in >> name >> label;
    const std::streampos after_label = in.tellg();
    in >> kind;
    const bool is_point = kind == "table";
    if (is_point) {
      in >> point_t9 >> point_rate;
    }
    else {
      in.clear();
      in.seekg(after_label);
      for (double& coefficient : set.a) {
        in >> coefficient;
      }
    }
    class_test_severe(in.fail(),
                      "malformed line %d of BBN rate file '%s': expected "
                      "<reaction> <label> a0..a6 or <reaction> <label> table <T9> <rate>, "
                      "got '%s'",
                      line_number,
                      rates_file.c_str(),
                      line.c_str());

    /* Name matching is the whole safety story of the data file: it may supply
       numbers for reactions the code knows about, and nothing else. An unknown
       name is far more likely to be a typo silently disabling a real rate than a
       deliberate extension, so it is fatal rather than ignored. */
    int reaction = -1;
    for (int r = 0; r < kBbnNumReactions; ++r) {
      if (name == kReactions[r].name) {
        reaction = r;
        break;
      }
    }
    class_test_severe(reaction < 0,
                      "BBN rate file '%s' line %d names reaction '%s', which is not in "
                      "the network defined by tools/bbn_reactions.h",
                      rates_file.c_str(),
                      line_number,
                      name.c_str());

    if (is_point) {
      /* A table is a function, so its points must come in order and be positive;
         checked here, where the line number is known. */
      Table& table = tables_[reaction];
      class_test_severe(!(point_t9 > 0.0) || !(point_rate > 0.0),
                        "BBN rate file '%s' line %d: a table point needs a positive T9 and a "
                        "positive rate, got %g and %g",
                        rates_file.c_str(),
                        line_number,
                        point_t9,
                        point_rate);
      class_test_severe(!table.ln_t9.empty() && std::log(point_t9) <= table.ln_t9.back(),
                        "BBN rate file '%s' line %d: the table of '%s' must have increasing T9",
                        rates_file.c_str(),
                        line_number,
                        name.c_str());
      table.ln_t9.push_back(std::log(point_t9));
      table.ln_rate.push_back(std::log(point_rate));
    }
    else {
      sets_[reaction].push_back(set);
    }
  }

  /* Absence must fail, not skip: a reaction with no coefficients would evaluate
     to exactly zero, which is a physically meaningful (and wrong) rate rather
     than an obvious error. And a reaction given twice, by a fit and by a table,
     has no meaning: summing them would double the rate. */
  for (int r = 0; r < kBbnNumReactions; ++r) {
    Table& table      = tables_[r];
    const int n       = static_cast<int>(table.ln_t9.size());
    const bool is_fit = !sets_[r].empty();
    class_test_severe(!is_fit && n == 0,
                      "BBN rate file '%s' supplies no rate for reaction '%s'",
                      rates_file.c_str(),
                      kReactions[r].name);
    class_test_severe(is_fit && n > 0,
                      "BBN rate file '%s' gives reaction '%s' both as fit sets and as a table",
                      rates_file.c_str(),
                      kReactions[r].name);
    if (n == 0) {
      continue;
    }
    class_test_severe(n < 4,
                      "BBN rate file '%s': the table of reaction '%s' has %d points, fewer "
                      "than the four a cubic spline needs",
                      rates_file.c_str(),
                      kReactions[r].name,
                      n);
    class_test_severe(table.ln_t9.back() < std::log(kReaclibT9Max) - 1.0e-12,
                      "BBN rate file '%s': the table of reaction '%s' ends at T9 = %g, below "
                      "the %g up to which rates are needed",
                      rates_file.c_str(),
                      kReactions[r].name,
                      std::exp(table.ln_t9.back()),
                      kReaclibT9Max);

    table.dd.resize(n);
    array_spline_table_columns(table.ln_t9.data(),
                               n,
                               table.ln_rate.data(),
                               1,
                               table.dd.data(),
                               _SPLINE_NATURAL_);
  }

  /* Detailed balance, precomputed. At equilibrium the two directions have equal
     rates per volume, so
         pref_f lambda_f prod_R n_i^eq  =  pref_r lambda_r prod_P n_j^eq
     and every chemical potential cancels because the reaction conserves them.
     What survives is degeneracies, thermal scales and the Q-value -- and only the
     last two carry any temperature dependence. */
  balance_.resize(kBbnNumReactions);
  for (int r = 0; r < kBbnNumReactions; ++r) {
    const BbnReaction& rxn = kReactions[r];
    DetailedBalance& db    = balance_[r];

    db.constant = ReactionPrefactor(rxn.reactants, rxn.n_reactants) /
                  ReactionPrefactor(rxn.products, rxn.n_products);
    for (int i = 0; i < rxn.n_reactants; ++i) {
      const BbnNuclide& nuc  = kNuclides[rxn.reactants[i]];
      db.constant           *= nuc.g * ThermalScale(nuc, 1.0);
    }
    for (int i = 0; i < rxn.n_products; ++i) {
      const BbnNuclide& nuc  = kNuclides[rxn.products[i]];
      db.constant           /= nuc.g * ThermalScale(nuc, 1.0);
    }
    db.q_mev   = ReactionQValueMeV(rxn);
    db.surplus = rxn.n_reactants - rxn.n_products;
  }
}

double BbnRates::Forward(int reaction, double T9) const {
  /* REACLIB fits are valid over roughly T9 in [0.01, 10] and MUST NOT be
     extrapolated above that: the a4*T9 and a5*T9^{5/3} terms are fitting
     conveniences, not physics, and at T9 = 100 they produce exp(207) -- a rate
     wrong by ninety orders of magnitude, which presents as the integrator
     failing rather than as a bad rate.
 
     Holding the fit argument at its ceiling is safe because of what the rate
     does up there. Above T9 ~ 10 every nuclide heavier than a nucleon sits in
     nuclear statistical equilibrium, where the ABUNDANCES are fixed by detailed
     balance and the rate magnitude only decides how quickly equilibrium is
     restored. So the ceiling is applied to the fit argument alone: the
     Q-value and thermal factors in ReverseOverForward always see the true
     temperature, and the equilibrium the network relaxes to is therefore still
     exactly right. bbn_solver_test checks this by varying T9_initial.
 
     The integration cannot simply start below the ceiling instead: at T9 = 10
     the weak rates are only ~1.6 times H, so the n/p ratio is already leaving
     equilibrium and an equilibrium initial condition would be wrong. */
  const double T9_fit = T9 < kReaclibT9Max ? T9 : kReaclibT9Max;
  const double log_t9 = std::log(T9_fit);

  /* A tabulated rate, held at its value at the ceiling in the same way. A table
     is not extrapolated downwards: below its first point the rate falls like
     exp(-const / T9^(1/3)), which no continuation of a spline in ln(T9) follows,
     so a temperature below the table is an error and not a number. */
  const Table& table = tables_[reaction];
  if (!table.ln_t9.empty()) {
    class_test_severe(log_t9 < table.ln_t9.front() - 1.0e-12,
                      "the tabulated rate of BBN reaction '%s' in '%s' starts at T9 = %g and "
                      "was asked for at T9 = %g",
                      kReactions[reaction].name,
                      source_file_.c_str(),
                      std::exp(table.ln_t9.front()),
                      T9);
    const int lo = SplineInterval(table.ln_t9, log_t9);
    return std::exp(
               SplineAt(table.ln_t9, table.ln_rate.data(), table.dd.data(), 1, 0, lo, log_t9)) /
           kAvogadro;
  }

  double rate            = 0.0;
  const double cube_root = std::cbrt(T9_fit);

  for (const FitSet& set : sets_[reaction]) {
    /* The JINA REACLIB seven-parameter form. Verified against pynucastro's own
       evaluator over T9 in [0.01, 10] by scripts/gen_bbn_rates.py at generation
       time, so a transposed coefficient cannot reach this file unnoticed. */
    const double exponent  = set.a[0] + set.a[1] / T9_fit + set.a[2] / cube_root +
                             set.a[3] * cube_root + set.a[4] * T9_fit +
                             set.a[5] * T9_fit * cube_root * cube_root + set.a[6] * log_t9;
    rate                  += std::exp(exponent);
  }

  /* The file carries N_A<sigma v>; the network works in number densities. */
  return rate / kAvogadro;
}

double BbnRates::ReverseOverForward(int reaction, double T9) const {
  const DetailedBalance& db = balance_[reaction];
  const double T_mev        = MeVFromT9(T9);

  /* Every reaction in this network has surplus 0 (two bodies on each side) or 1
     (radiative capture), so the temperature power is either absent or a single
     T^{3/2}; the general pow() remains only as a fallback. */
  double thermal = 1.0;
  if (db.surplus == 1) {
    thermal = T_mev * std::sqrt(T_mev);
  }
  else if (db.surplus != 0) {
    thermal = std::pow(T_mev, 1.5 * db.surplus);
  }

  /* Exothermic Q > 0 suppresses the reverse direction. This underflows to zero
     at low temperature for the large-Q reactions, which is correct and is why it
     is written as a bare exp rather than guarded: zero is a finite number, and
     the -ffast-math builds only forbid materialising infinities. */
  return db.constant * thermal * std::exp(-db.q_mev / T_mev);
}

double BbnRates::Reverse(int reaction, double T9) const {
  return Forward(reaction, T9) * ReverseOverForward(reaction, T9);
}
