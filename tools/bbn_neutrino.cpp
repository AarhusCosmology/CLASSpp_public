#include "bbn_neutrino.h"

#include <array>
#include <cmath>
#include <fstream>
#include <sstream>

#include "arrays.h"
#include "constants.h"
#include "errors.h"

namespace {

/** Fermi constant, MeV^-2 (PDG). */
constexpr double kFermiMeV = 1.1663787e-11;

/** hbar in MeV s, turning an energy density per MeV^-1 into one per second. */
const double kHbarMeVs = _h_P_ / (2.0 * _PI_) / (1.0e6 * _eV_);

/** The neutrino-electron couplings below 10 MeV, with the electroweak radiative
 *  corrections to the neutral current, as nudec_BSM_v2 uses them. The electron
 *  flavour has the charged current on top of the neutral one; mu and tau share
 *  their couplings. */
constexpr double kGeL  = 0.727;
constexpr double kGeR  = 0.233;
constexpr double kGmuL = -0.273;
constexpr double kGmuR = 0.233;

constexpr double kXe  = 4.0 * (kGeL * kGeL + kGeR * kGeR);
constexpr double kYe  = 4.0 * kGeL * kGeR;
constexpr double kXmu = 4.0 * (kGmuL * kGmuL + kGmuR * kGmuR);
constexpr double kYmu = 4.0 * kGmuL * kGmuR;

/** Summed over e, mu and tau, which is all the common temperature needs. */
constexpr double kXsum = kXe + 2.0 * kXmu;
constexpr double kYsum = kYe + 2.0 * kYmu;

/** Columns of the coefficient file: m_e/T, then fa1..fa4, fs1..fs4, fn1..fn4. */
constexpr int kColumns = 13;

}  // namespace

BbnNeutrinoTransfer::BbnNeutrinoTransfer(const std::string& rates_file, double electron_mass_mev)
    : m_e_(electron_mass_mev) {
  std::ifstream file(rates_file);
  class_test_severe(!file.is_open(),
                    "could not open the neutrino decoupling rate file '%s'",
                    rates_file.c_str());

  /* fa3, fa4 and the scattering's fs3, fs4 multiply chemical-potential terms that
     vanish at mu = 0, and the fn are number-density rates, which a thermal
     spectrum without mu does not carry. Only fa1, fa2, fs1 and fs2 are kept. */
  std::vector<double> tau;
  std::string line;
  while (std::getline(file, line)) {
    const std::size_t first = line.find_first_not_of(" \t\r");
    if (first == std::string::npos || line[first] == '#') {
      continue;
    }
    std::istringstream in(line);
    std::array<double, kColumns> row{};
    for (double& value : row) {
      in >> value;
    }
    class_test_severe(in.fail(),
                      "malformed row in the neutrino decoupling rate file '%s': %s",
                      rates_file.c_str(),
                      line.c_str());
    /* The file closes with a row at m_e/T = 1e20 holding zeros, an end marker for
       its own interpolation. Here the coupling past the uniform grid is zero by
       construction instead (see Rate), so the marker is dropped. */
    if (row[0] >= 1.0e10) {
      continue;
    }
    tau.push_back(row[0]);
    values_.push_back(kXsum * row[1] + kYsum * row[2]);
    values_.push_back(kXsum * row[5] + kYsum * row[6]);
  }

  n_ = static_cast<int>(tau.size());
  class_test_severe(n_ < 4 || tau.front() != 0.,
                    "the neutrino decoupling rate file '%s' must start at m_e/T = 0 and have "
                    "at least 4 rows, has %d",
                    rates_file.c_str(),
                    n_);
  tau_step_ = (tau.back() - tau.front()) / (n_ - 1);
  for (int i = 0; i < n_; ++i) {
    class_test_severe(std::fabs(tau[i] - i * tau_step_) > 1.0e-6 * tau_step_,
                      "the neutrino decoupling rate file '%s' must be on a uniform grid in m_e/T",
                      rates_file.c_str());
  }

  second_.resize(values_.size());
  array_spline_table_lines(tau.data(), n_, values_.data(), 2, second_.data(), _SPLINE_EST_DERIV_);
}

double BbnNeutrinoTransfer::Rate(double T_gamma_mev, double T_nu_mev) const {
  /* Past the table (m_e/T = 50 in the shipped file) the coefficients are below
     1e-35: the pairs are gone, and with them the coupling. */
  const double position = m_e_ / T_gamma_mev / tau_step_;
  if (position >= n_ - 1) {
    return 0.0;
  }

  int lo          = static_cast<int>(position);
  const double b  = position - lo;
  const double a  = 1.0 - b;
  const double h2 = tau_step_ * tau_step_ / 6.0;
  const double ca = (a * a * a - a) * h2;
  const double cb = (b * b * b - b) * h2;

  const std::size_t i0      = static_cast<std::size_t>(lo) * 2;
  const std::size_t i1      = i0 + 2;
  const double annihilation = a * values_[i0] + b * values_[i1] + ca * second_[i0] +
                              cb * second_[i1];
  const double scattering   = a * values_[i0 + 1] + b * values_[i1 + 1] + ca * second_[i0 + 1] +
                              cb * second_[i1 + 1];

  /* T^9 - T_nu^9 factored through T - T_nu: at the start the two agree to ~1e-6,
     and the difference of the ninth powers would lose six digits to cancellation. */
  const double T     = T_gamma_mev;
  const double Tn    = T_nu_mev;
  const double ratio = T / Tn;
  double term        = std::pow(Tn, 8); /* T^k Tn^(8-k), from k = 0 */
  double powers      = term;
  for (int k = 1; k < 9; ++k) {
    term   *= ratio;
    powers += term;
  }
  const double gap  = T - Tn;
  const double t4n4 = T * T * T * T * Tn * Tn * Tn * Tn;

  const double prefactor = 32.0 * kFermiMeV * kFermiMeV / std::pow(_PI_, 5) / kHbarMeVs;
  return prefactor * gap * (annihilation * powers + 1.75 * scattering * t4n4);
}
