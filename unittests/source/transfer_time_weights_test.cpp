// The line-of-sight integrals over the graded times of the perturbation module use the weights of a
// natural cubic spline. The trapezoidal rule, used until 2026-12-26, is of second order there: at the
// default perturb_sampling_stepsize it moved C_l^TT and C_l^EE by 1.1e-3 at l < 100
// (docs/superpowers/specs/2026-12-26-line-of-sight-spline-weights-design.md).
//
// At the defaults the C_l must agree with those of a five times finer time sampling. The spline
// leaves 2.5e-4 in TT and 2.0e-4 in EE at l >= 10, most of it not from the rule.
//
// The last interval ends today and can have any length. A spline through the last sample has large
// weights of opposite sign in the last two samples when it is short: +439 and -374 Mpc for 3 Mpc
// after steps of 125 Mpc, which moved EE by 6.9e-3 at l = 2. The second part of the test looks for a
// time step that ends in such an interval.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include "cosmology.h"
#include "perturbations_module.h"
#include "spectra_module.h"

namespace {

constexpr int kLmax = 600;

FileContent Input(int l_max, double stepsize) {
  FileContent fc;
  fc.set("output", "tCl,pCl");
  fc.set("l_max_scalars", std::to_string(l_max));
  fc.set("input_verbose", "0");
  fc.set("write warnings", "no");
  fc.set("write parameters", "no");
  if (stepsize > 0.) {
    fc.set("perturb_sampling_stepsize", std::to_string(stepsize));
  }
  return fc;
}

std::map<std::string, std::vector<double>> UnlensedCl(double stepsize) {
  FileContent fc = Input(kLmax, stepsize);
  Cosmology cosmology{fc};
  return cosmology.GetSpectraModule()->cl_output(kLmax);
}

struct Quadrupole {
  double ee;
  double last_step_ratio;  // last step of the time sampling over the one before it
};

Quadrupole BransDicke(double stepsize) {
  constexpr int l_max = 10;
  FileContent fc      = Input(l_max, stepsize);
  fc.set("N_st", "0");
  fc.set("xi_st", "0.0025");
  fc.set("phi_ini_st", "20.");
  Cosmology cosmology{fc};
  const std::vector<double>& tau = cosmology.GetPerturbationsModule()->tau_sampling_;
  const size_t n                 = tau.size();
  return {cosmology.GetSpectraModule()->cl_output(l_max).at("ee")[2],
          (tau[n - 1] - tau[n - 2]) / (tau[n - 2] - tau[n - 3])};
}

}  // namespace

int main() {
  const auto cl   = UnlensedCl(0.);
  const auto fine = UnlensedCl(0.02);

  double tt_max = 0.;
  double ee_max = 0.;
  for (int l = 10; l <= kLmax; ++l) {
    tt_max = std::max(tt_max, std::abs(cl.at("tt")[l] / fine.at("tt")[l] - 1.));
    ee_max = std::max(ee_max, std::abs(cl.at("ee")[l] / fine.at("ee")[l] - 1.));
  }
  std::printf("time integration: TT max %.2e, EE max %.2e\n", tt_max, ee_max);
  assert(tt_max < 4e-4);
  assert(ee_max < 4e-4);

  double stepsize       = 0.1;
  Quadrupole quadrupole = BransDicke(stepsize);
  for (int i = 1; (i < 100) && (quadrupole.last_step_ratio > 0.04); ++i) {
    stepsize   = 0.1 + 5e-5 * i;
    quadrupole = BransDicke(stepsize);
  }
  const double change = quadrupole.ee / BransDicke(0.02).ee - 1.;
  std::printf("time step %g, last interval %.3f of the one before: EE at l = 2 moves by %.2e\n",
              stepsize,
              quadrupole.last_step_ratio,
              change);
  assert(quadrupole.last_step_ratio <= 0.04);
  assert(std::abs(change) < 1e-3);
  std::printf("transfer time weights test passed\n");
  return 0;
}
