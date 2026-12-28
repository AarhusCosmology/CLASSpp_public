// Histories of reionization whose x_e or Thomson cross-section jumps (#586).
//
// The sampling of reionization shrinks its step until kappa' changes by 1% from one row to the next.
// Across a jump no step is small enough, and once z - dz was z again it never ended. A straight piece
// of 0.05 in z takes the place of the jump now. Its width matters when it falls into reionization: g'
// is a spike there, and with 1e-7 in z TT was up to 1e4 times too high.
//
// 1. The constants may change at any redshift: at 30, 40 and 45 (an error, no end, no end) TT and EE
//    are those of a change at 60, as is z_reio.
// 2. A change in the middle of reionization (z = 8), and bins whose x_e jumps at their edges, give TT
//    and EE that do not depend on the source sampling more than LambdaCDM's do.
// 3. A steep but smooth history is not a jump, and tau_reio finds its z_reio, also with one.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include "cosmology.h"
#include "spectra_module.h"
#include "test_util.h"
#include "thermodynamics_module.h"

namespace {

constexpr int kLmax = 1500;

FileContent Spectra(const char* sampling = "0.1") {
  FileContent fc = Quiet();
  fc.set("output", "tCl, pCl");
  fc.set("l_max_scalars", std::to_string(kLmax));
  fc.set("perturb_sampling_stepsize", sampling);
  return fc;
}

FileContent Varying(const char* z, const char* sampling = "0.1") {
  FileContent fc = Spectra(sampling);
  fc.set("tau_reio", "0.054");
  fc.set("YHe", "0.245");
  fc.set("varying_fundamental_constants", "instantaneous");
  fc.set("varying_me", "1.03");
  fc.set("varying_transition_redshift", z);
  return fc;
}

FileContent Bins(const char* sampling) {
  FileContent fc = Spectra(sampling);
  fc.set("reio_parametrization", "reio_bins_tanh");
  fc.set("binned_reio_num", "3");
  fc.set("binned_reio_z", "6.5, 9, 11.5");
  fc.set("binned_reio_xe", "1.0, 0.02, 0.02");
  fc.set("binned_reio_step_sharpness", "0.3");
  return fc;
}

struct Result {
  std::map<std::string, std::vector<double>> cl;
  double z_reio;
};

Result Run(FileContent fc) {
  Cosmology cosmo(fc);
  return {cosmo.GetSpectraModule()->cl_output(kLmax),
          cosmo.GetThermodynamicsModule()->z_reionization_};
}

double Difference(const Result& a, const Result& b, const char* spectrum) {
  double worst = 0.;
  for (int l = 2; l <= kLmax; ++l) {
    worst = std::max(worst, std::fabs(a.cl.at(spectrum)[l] / b.cl.at(spectrum)[l] - 1.));
  }
  return worst;
}

}  // namespace

int main() {
  run("the constants change before reionization", []() {
    const Result reference = Run(Varying("60"));
    for (const char* z : {"30", "40", "45"}) {
      const Result r  = Run(Varying(z));
      const double tt = Difference(r, reference, "tt");
      const double ee = Difference(r, reference, "ee");
      std::printf("  at z = %s: TT %.1e, EE %.1e, z_reio %.4f (%.4f)\n",
                  z,
                  tt,
                  ee,
                  r.z_reio,
                  reference.z_reio);
      expect(tt < 1e-3 && ee < 2e-3, "TT and EE");
      expect(std::fabs(r.z_reio - reference.z_reio) < 2e-3, "z_reio");
    }
  });

  run("a jump during reionization", []() {
    FileContent coarse_lcdm = Spectra("0.1");
    FileContent fine_lcdm   = Spectra("0.02");
    const Result coarse[]   = {Run(coarse_lcdm), Run(Varying("8", "0.1")), Run(Bins("0.1"))};
    const Result fine[]     = {Run(fine_lcdm), Run(Varying("8", "0.02")), Run(Bins("0.02"))};
    const char* name[]      = {"LambdaCDM", "constants at z = 8", "bins"};
    for (int i = 0; i < 3; ++i) {
      const double tt = Difference(coarse[i], fine[i], "tt");
      const double ee = Difference(coarse[i], fine[i], "ee");
      std::printf("  %s: a finer source sampling moves TT by %.1e, EE by %.1e\n", name[i], tt, ee);
      expect(tt < 2e-3 && ee < 2e-3, "converged");
    }
  });

  run("steep but smooth histories", []() {
    // They are no jumps: every step is resolved, tau_reio is met, and z_reio grows with it. Taken for
    // jumps, these had x_e < 0, or a tau(z_reio) with steps that the search could not close.
    for (const char* width : {"0.03", "0.01", "0.001"}) {
      for (const char* scheme : {"reio_camb", "reio_half_tanh"}) {
        double z_before = 0.;
        for (const double tau : {0.045, 0.0476, 0.054, 0.0541, 0.07}) {
          FileContent fc = Quiet();
          fc.set("YHe", "0.245");
          fc.set("reio_parametrization", scheme);
          fc.set("reionization_width", width);
          fc.set("tau_reio", std::to_string(tau));
          Cosmology cosmo(fc);
          const auto thermo = cosmo.GetThermodynamicsModule();
          expect(std::fabs(thermo->tau_reionization_ / tau - 1.) < 1.1e-4, "tau_reio");
          expect(thermo->z_reionization_ > z_before, "z_reio grows with tau_reio");
          z_before        = thermo->z_reionization_;
          const auto x_e  = thermo->GetOutputTable().column("x_e");
          double smallest = 1.;
          for (const double x : x_e) {
            smallest = std::min(smallest, x);
          }
          expect(smallest > 1e-4, "x_e > 0");
        }
      }
    }
  });

  run("tau_reio with a jump during reionization", []() {
    // tau has to be a continuous function of z_reio across the jump
    for (int i = 0; i < 60; ++i) {
      FileContent fc = Quiet();
      fc.set("YHe", "0.245");
      fc.set("varying_fundamental_constants", "instantaneous");
      fc.set("varying_me", "1.1");
      fc.set("varying_transition_redshift", "7.5");
      fc.set("tau_reio", std::to_string(0.04 + 0.0005 * i));
      Cosmology cosmo(fc);
      expect(cosmo.GetThermodynamicsModule()->z_reionization_ > 0., "found");
    }
  });

  std::printf(failures ? "%d checks FAILED\n" : "all checks passed\n", failures);
  return failures ? 1 : 0;
}
