// The quartic scalar-tensor field (Rock 'n' Roll at xi_st = 0, Early Modified Gravity otherwise)
// once it oscillates, at the H0 World Cup's normalisation lambda_st = 10^(2 alpha)/M_pl^2 with
// M_pl^2 = 1.4502e113/Mpc^2 (its chains' z_c and f_EDE are reproduced only so):
//
// 1. The background table resolves the oscillation. a phi oscillates at a fixed conformal
//    frequency, so per e-fold the field turns ever faster: at the default step the table had
//    6 to 8 rows per period today, and the spectra read it aliased (TT 1.5% off at low l at
//    sigma_i = 0.9, alpha = 2.5). The period is measured here from the solved field's zero
//    crossings, not from the species' own estimate.
// 2. A point whose parametric resonance (Lame band 3/2 < k^2/(lambda a^2 A^2) < sqrt 3) has
//    grown the field's perturbation into the late metric is refused, as a computation error;
//    one below that runs. Which it is does not depend on the output, whose k grid may step over the
//    band: EMG at the H0 Olympics' lambda was refused with mPk and accepted with tCl (#569).
// 3. Late T1 sources, the gravitational slip psi - phi, are kept under modified gravity: EMG
//    with sigma_i = 0.03 lost 2.8% of TT at l = 440 to the cut above l = 400, and the cut sat on
//    the l = 400 sample itself, so the background step decided whether it was applied.
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <utility>

#include "background_module.h"
#include "cosmology.h"
#include "spectra_module.h"

namespace {

std::string Lambda(double alpha) {
  std::array<char, 64> buffer{};
  std::snprintf(buffer.data(), buffer.size(), "%.12e", std::pow(10., 2. * alpha) / 1.4502e113);
  return buffer.data();
}

FileContent Quartic(double alpha, double phi_ini, double xi) {
  FileContent fc;
  fc.set("phi_ini_st", std::to_string(phi_ini));
  fc.set("xi_st", std::to_string(xi));
  fc.set("lambda_st", Lambda(alpha));
  fc.set("input_verbose", "0");
  fc.set("write warnings", "no");
  fc.set("write parameters", "no");
  return fc;
}

void CheckTableResolvesOscillation() {
  constexpr double kDefaultStep = 7.e-3;
  FileContent fc                = Quartic(2.4, 0.9, 0.);
  fc.set("output", "");
  Cosmology cosmo(fc);
  const OutputTable t = cosmo.GetBackgroundModule()->GetOutputTable();
  const auto z        = t.column("z");
  const auto phi      = t.column("phi_st");
  const std::size_t n = t.rows();
  const double ln_a_0 = -std::log1p(z[0]);
  const double step   = -ln_a_0 / static_cast<double>(n - 1);
  int crossings       = 0;
  double first_ln_a   = 0.;
  double last_ln_a    = 0.;
  for (std::size_t i = 1; i < n; ++i) {
    const double ln_a = -std::log1p(z[i]);
    if (ln_a < -1.) {  // the last e-fold, where the field turns fastest
      continue;
    }
    if (phi[i - 1] * phi[i] < 0.) {
      if (crossings == 0) {
        first_ln_a = ln_a;
      }
      last_ln_a = ln_a;
      ++crossings;
    }
  }
  assert(crossings > 4);
  const double period          = 2. * (last_ln_a - first_ln_a) / (crossings - 1);
  const double rows_per_period = period / step;
  std::printf("table: %zu rows, step %.3g in ln a (default %.3g), %.1f rows per period today\n",
              n,
              step,
              kDefaultStep,
              rows_per_period);
  assert(step < kDefaultStep / 2.);
  assert(rows_per_period > 18.);
}

void CheckResonanceRefused() {
  {
    FileContent fc = Quartic(2.6, 0.3, 0.);
    fc.set("output", "tCl");
    fc.set("l_max_scalars", "600");
    Cosmology cosmo(fc);
    cosmo.GetSpectraModule();
  }
  FileContent fc = Quartic(3.5, 0.3, 0.);
  fc.set("output", "tCl");
  fc.set("l_max_scalars", "600");
  bool refused = false;
  try {
    Cosmology cosmo(fc);
    cosmo.GetSpectraModule();
  }
  catch (const std::invalid_argument&) {
    assert(false && "a resonant point is a computation error, not an input error");
  }
  catch (const std::runtime_error& e) {
    refused = std::string(e.what()).find("parametric resonance") != std::string::npos;
    std::printf("refused: %.120s...\n", e.what());
  }
  assert(refused);
}

void CheckRefusalIndependentOfOutput() {
  // The share of the field in the 00 equation reaches 6 in the band at the first lambda, and 0.02 at
  // the second.
  for (const auto& [lambda, resonant] :
       {std::pair{"3.42e-108", true}, std::pair{"5e-109", false}}) {
    for (const char* output : {"mPk", "tCl", "tCl, mPk"}) {
      FileContent fc = Quartic(0., 0.49, 0.3);
      fc.set("lambda_st", lambda);
      fc.set("output", output);
      bool refused = false;
      try {
        Cosmology cosmo(fc);
        cosmo.GetPerturbationsModule();
      }
      catch (const std::runtime_error& e) {
        refused = std::string(e.what()).find("parametric resonance") != std::string::npos;
        assert(refused && "another error");
      }
      std::printf("lambda_st = %s, output = %s: %s\n",
                  lambda,
                  output,
                  refused ? "refused" : "accepted");
      assert(refused == resonant);
    }
  }
}

void CheckLateSlipKept() {
  constexpr int kLmax = 1000;
  auto tt             = [&](bool neglect_nothing) {
    FileContent fc = Quartic(1.0, 0.03, 0.001 / (0.03 * 0.03));
    fc.set("output", "tCl");
    fc.set("l_max_scalars", std::to_string(kLmax));
    if (neglect_nothing) {
      fc.set("transfer_neglect_late_source", "1e5");
    }
    Cosmology cosmo(fc);
    return cosmo.GetSpectraModule()->cl_output(kLmax).at("tt");
  };
  const auto cut  = tt(false);
  const auto full = tt(true);
  double worst    = 0.;
  int l_worst     = 0;
  for (int l = 2; l <= kLmax; ++l) {
    const double d = std::fabs(cut[l] / full[l] - 1.);
    if (d > worst) {
      worst   = d;
      l_worst = l;
    }
  }
  std::printf("late slip: TT %.2g off the run that neglects nothing (l = %d)\n", worst, l_worst);
  assert(worst < 2.e-4);
}

}  // namespace

int main() {
  CheckTableResolvesOscillation();
  CheckResonanceRefused();
  CheckRefusalIndependentOfOutput();
  CheckLateSlipKept();
  std::printf("quartic scalar-tensor: all checks passed\n");
  return 0;
}
