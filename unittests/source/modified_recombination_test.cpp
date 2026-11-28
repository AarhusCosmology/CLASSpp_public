// The four-parameter recombination history (H0 World Cup 2607.13283 eq. mod_rec): the table's x_e
// is the standard x_e at z - Delta z times the Gaussian bump, clamped at both ends of the table.
// kappa' follows x_e, T_b stays the standard history's, and the inputs it cannot serve are refused.
// Spec: docs/superpowers/specs/2026-11-28-four-parameter-recombination-design.md
#include <algorithm>
#include <cassert>
#include <cmath>
#include <map>
#include <string>
#include <vector>

#include "cosmology.h"
#include "parser.h"
#include "thermodynamics_module.h"

namespace {

// Without reionization the thermodynamics table below z_initial is the recombination table.
FileContent Inputs(const std::map<std::string, std::string>& extra) {
  FileContent fc;
  fc.set("h", "0.6781");
  fc.set("omega_b", "0.02238");
  fc.set("omega_cdm", "0.1201");
  fc.set("output", "");
  fc.set("reio_parametrization", "reio_none");
  for (const auto& [key, value] : extra) {
    fc.set(key, value);
  }
  return fc;
}

bool Close(double a, double b, double rel) {
  return std::fabs(a - b) <= rel * std::fabs(b);
}

bool Refused(const std::map<std::string, std::string>& extra) {
  try {
    FileContent fc = Inputs(extra);
    Cosmology cosmo(fc);
  }
  catch (const std::exception&) {
    return true;
  }
  return false;
}

void FollowsTheFormula(double Delta_z) {
  const double A          = 0.3;
  const double z_gauss    = 928.;
  const double sigma      = 163.;
  FileContent standard_fc = Inputs({});
  FileContent modified_fc = Inputs({{"modrec_Delta_z", std::to_string(Delta_z)},
                                    {"modrec_A_gauss", std::to_string(A)},
                                    {"modrec_z_gauss", std::to_string(z_gauss)},
                                    {"modrec_sigma_gauss", std::to_string(sigma)}});
  Cosmology standard(standard_fc);
  Cosmology modified(modified_fc);
  const auto& thermo = *standard.GetThermodynamicsModule();
  const auto& mod    = *modified.GetThermodynamicsModule();

  // The table's nodes are the integers 0 ... z_initial - 1, so every z and z - Delta z below is
  // a node and nothing is interpolated.
  const auto& ppr     = modified.GetInputModule()->precision_;
  const double z_last = ppr.recfast_z_initial * (ppr.recfast_Nz0 - 1) / ppr.recfast_Nz0;
  for (double z : {0., 30., 99., 100., 500., 928., 1100., 1300., 1600., 3000., 19950.}) {
    const auto at_z     = thermo.GetThermodynamicsAtZ(z);
    const auto shifted  = thermo.GetThermodynamicsAtZ(std::clamp(z - Delta_z, 0., z_last));
    const auto mod_at_z = mod.GetThermodynamicsAtZ(z);
    const double u      = (z - z_gauss) / sigma;
    const double xe     = shifted[thermo.index_th_xe_] * (1. + A * std::exp(-0.5 * u * u));
    assert(Close(mod_at_z[mod.index_th_xe_], xe, 1e-12));
    assert(Close(mod_at_z[mod.index_th_dkappa_] / at_z[thermo.index_th_dkappa_],
                 xe / at_z[thermo.index_th_xe_],
                 1e-12));
    assert(Close(mod_at_z[mod.index_th_Tb_], at_z[thermo.index_th_Tb_], 1e-14));
  }
}

}  // namespace

int main() {
  FollowsTheFormula(100.);   // z < 100 reads the bottom of the table
  FollowsTheFormula(-100.);  // z > z_initial - 101 reads its top

  assert(Refused({{"modrec_A_gauss", "0.3"}}));  // no z_gauss, sigma_gauss
  assert(Refused(
      {{"modrec_A_gauss", "0.3"}, {"modrec_z_gauss", "1000"}, {"modrec_sigma_gauss", "0"}}));
  assert(Refused(
      {{"modrec_A_gauss", "-1"}, {"modrec_z_gauss", "1000"}, {"modrec_sigma_gauss", "100"}}));
  assert(
      Refused({{"modrec_Delta_z", "20"}, {"output", "tCl"}, {"perturbed recombination", "yes"}}));
  assert(!Refused({{"modrec_Delta_z", "20"}}));
  return 0;
}
