// When an approximation is switched on or off, the new variables are made from the old ones with
// the background, the metric and the tight-coupling shear of that moment. The explicit evolvers
// leave these at the last output time before it. The momenta of a massive neutrino were then
// collapsed to its fluid with the wrong scale factor: P(k) was up to 3e-3 off for 5 eV, and a tighter
// tolerance hardly helped.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <vector>

#include "cosmology.h"
#include "input_module.h"
#include "perturbations_module.h"

namespace {

/* delta_m today at every wavenumber. The output of the C_l gives the evolvers output times. */
std::vector<double> MatterToday(const char* evolver, const char* tolerance) {
  FileContent fc;
  for (const auto& [name, value] :
       std::initializer_list<std::pair<const char*, const char*>>{{"output", "tCl,mPk"},
                                                                  {"l_max_scalars", "300"},
                                                                  {"P_k_max_1/Mpc", "0.5"},
                                                                  {"omega_cdm", "0.05"},
                                                                  {"N_ur", "2"},
                                                                  {"N_ncdm", "1"},
                                                                  {"m_ncdm", "5"},
                                                                  {"evolver_perturbations",
                                                                   evolver},
                                                                  {"tol_perturb_integration",
                                                                   tolerance},
                                                                  {"write warnings", "no"},
                                                                  {"write parameters", "no"}}) {
    fc.set(name, value);
  }
  Cosmology cosmology{fc};
  const auto& pert   = cosmology.GetPerturbationsModule();
  const int md       = pert->index_md_scalars_;
  const auto& source = pert->sources_[md][pert->index_tp_delta_m_];
  return {source.end() - pert->k_size_[md], source.end()};
}

}  // namespace

int main() {
  const std::vector<double> reference = MatterToday("1", "1e-7");  // ndf15
  /* rkdp45, etd, tsit5 */
  for (const char* evolver : {"2", "3", "4"}) {
    const std::vector<double> delta = MatterToday(evolver, "1e-5");
    double worst                    = 0.;
    for (size_t i = 0; i < delta.size(); ++i) {
      worst = std::max(worst, std::fabs(delta[i] / reference[i] - 1.));
    }
    std::printf("evolver %s against ndf15, delta_m today: %.1e\n", evolver, worst);
    assert(worst < 2e-5);
  }
  std::printf("approximation_switch_test passed\n");
  return 0;
}
