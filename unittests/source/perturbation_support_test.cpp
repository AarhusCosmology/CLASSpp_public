// What a species cannot evolve, it says: SupportsIsocurvatureInitialConditions(). The perturbation
// module asks every species once, before it integrates anything, and refuses the run with the
// species' name. (The gauges are in species/gauge_invariance_test.cpp.)
#include <cassert>
#include <cstdio>
#include <stdexcept>
#include <string>

#include "cosmology.h"
#include "test_util.h"

namespace {

FileContent MatterPower() {
  FileContent fc = Quiet();
  fc.set("output", "mPk");
  fc.set("P_k_max_1/Mpc", "0.1");
  return fc;
}

/* The message of the severe error (std::invalid_argument) the perturbation module throws,
   or "" if it was built. */
std::string PerturbationsMessage(FileContent fc) {
  return MessageOf<std::invalid_argument>([&]() { Cosmology{fc}.GetPerturbationsModule(); });
}

FileContent IdmDr() {
  FileContent fc = MatterPower();
  fc.set("Omega_idm_dr", "0.01");
  fc.set("xi_idr", "0.5");
  fc.set("a_idm_dr", "1e3");
  return fc;
}

FileContent Drmd() {
  FileContent fc = MatterPower();
  fc.set("f_idm_drmd", "0.1");
  fc.set("delta_Neff_drmd", "0.5");
  fc.set("z_stop", "1e4");
  fc.set("G_over_aH_drmd_ini", "1.0");
  return fc;
}

FileContent Dcdm() {
  FileContent fc = MatterPower();
  fc.set("Omega_dcdmdr", "0.12");
  fc.set("Gamma_dcdm", "10.0");
  return fc;
}

void ExpectIsocurvatureRefused(FileContent fc, const std::string& species) {
  fc.set("ic", "ad,cdi");
  const std::string message = PerturbationsMessage(fc);
  if (!(Contains(message, species) && Contains(message, "adiabatic"))) {
    std::printf("%s with cdi: got \"%s\"\n", species.c_str(), message.c_str());
    assert(false);
  }
  std::printf("%s refuses isocurvature initial conditions: ok\n", species.c_str());
}

/* A switch in tensor modes reaches every species' CopyPerturbationsAcrossSwitch, but only
   scalar workspaces hold species approximations: DRMD must not ask for its regime there. */
void TestDrmdRunsWithTensors() {
  FileContent fc = Drmd();
  fc.set("output", "tCl,mPk");
  fc.set("modes", "s,t");
  fc.set("r", "0.1");
  fc.set("l_max_scalars", "200");
  fc.set("l_max_tensors", "200");
  const std::string message = PerturbationsMessage(fc);
  if (!message.empty()) {
    std::printf("IDM_DRMD_IDR_DRMD with tensor modes: got \"%s\"\n", message.c_str());
    assert(false);
  }
  std::printf("IDM_DRMD_IDR_DRMD with tensor modes: ok\n");
}

}  // namespace

int main() {
  ExpectIsocurvatureRefused(Dcdm(), "DCDM_DR");
  ExpectIsocurvatureRefused(IdmDr(), "IDM_DR_IDR");
  ExpectIsocurvatureRefused(Drmd(), "IDM_DRMD_IDR_DRMD");

  TestDrmdRunsWithTensors();

  return 0;
}
