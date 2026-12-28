// P(k) between the wavenumbers the code solved for, and the integration that gives it (#586).
//
// 1. Up to P_k_max, P(k) is that of a run that goes on to larger k. Between the last two
//    wavenumbers, a spline of P itself was 1% off; the one-k function interpolates P relative to a
//    smooth shape now, and the many-k function ln P with an estimated slope at the ends.
// 2. So are the parts of P(k) of the initial conditions, also a negative one.
// 3. The sign-switching Lambda's P(k) does not depend on the tolerance of the integrator more than
//    LambdaCDM's: a step could pass over the switch, and P(k) was 2.4% off at z_t = 1.8. The
//    integration stops around it (PerturbationBreaks); breaks outside the integration are skipped,
//    and the statistics count the steps of all pieces.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "cosmology.h"
#include "nonlinear_module.h"
#include "perturbations_module.h"
#include "test_util.h"

namespace {

FileContent Matter(const char* output, const char* k_max) {
  FileContent fc = Quiet();
  fc.set("output", output);
  fc.set("P_k_max_1/Mpc", k_max);
  return fc;
}

double PkAt(const NonlinearModule& nl, double k, double* parts = nullptr) {
  double pk;
  nl.nonlinear_pk_at_k_and_z(pk_linear, k, 0., nl.index_pk_m_, &pk, parts);
  return pk;
}

std::vector<double> PkAt(const NonlinearModule& nl, std::vector<double> k) {
  std::vector<double> z = {0.};
  std::vector<double> pk(k.size());
  nl.nonlinear_pk_at_kvec_and_zvec(pk_linear,
                                   nl.index_pk_m_,
                                   k.data(),
                                   static_cast<int>(k.size()),
                                   z.data(),
                                   1,
                                   pk.data());
  return pk;
}

}  // namespace

int main() {
  run("up to P_k_max", []() {
    FileContent fc_ref = Matter("mPk", "10");
    Cosmology reference(fc_ref);
    const auto ref = reference.GetNonlinearModule();
    for (const char* output : {"mPk", "tCl, mPk"}) {
      for (const double k_max : {1., 2., 3.}) {
        FileContent fc = Matter(output, std::to_string(k_max).c_str());
        Cosmology cosmo(fc);
        const auto nl = cosmo.GetNonlinearModule();
        std::vector<double> k;
        for (int i = 0; i <= 40; ++i) {
          k.push_back(k_max * (0.8 + 0.2 * i / 40.));
        }
        const std::vector<double> pks = PkAt(*nl, k);
        double one                    = 0.;
        double many                   = 0.;
        for (size_t i = 0; i < k.size(); ++i) {
          const double exact = PkAt(*ref, k[i]);
          one                = std::max(one, std::fabs(PkAt(*nl, k[i]) / exact - 1.));
          many               = std::max(many, std::fabs(pks[i] / exact - 1.));
        }
        std::printf("  %s, P_k_max = %g: %.1e (one k), %.1e (many)\n", output, k_max, one, many);
        expect(one < 3e-4, "one k");
        expect(many < 3e-4, "many k");
      }
    }
  });

  run("the parts of the initial conditions", []() {
    // the last interval of the coarse run, against one with more wavenumbers that goes further
    FileContent fc_coarse = Matter("mPk", "1");
    FileContent fc_fine   = Matter("mPk", "3");
    fc_fine.set("k_per_decade_for_pk", "60");
    for (FileContent* fc : {&fc_coarse, &fc_fine}) {
      fc->set("ic", "ad, cdi");
      fc->set("f_cdi", "0.3");
      fc->set("c_ad_cdi", "0.5");  // the cross part is negative
    }
    Cosmology coarse(fc_coarse);
    Cosmology fine(fc_fine);
    const auto nl     = coarse.GetNonlinearModule();
    const auto nl_ref = fine.GetNonlinearModule();
    for (const double k : {0.85, 0.95}) {
      std::vector<double> part(nl->ic_ic_size_);
      std::vector<double> ref(nl->ic_ic_size_);
      PkAt(*nl, k, part.data());
      PkAt(*nl_ref, k, ref.data());
      std::printf("  k = %g:", k);
      for (int i = 0; i < nl->ic_ic_size_; ++i) {
        std::printf(" %.3g (%.1e off)", part[i], part[i] / ref[i] - 1.);
        expect(std::fabs(part[i] / ref[i] - 1.) < 1e-3, "each part");
      }
      std::printf("\n");
      expect(part[1] < 0., "a negative part");
    }
  });

  run("the breaks of the integration", []() {
    // The steps of all pieces are counted: the histogram, summed on its own, has as many.
    FileContent fc = Matter("mPk", "1");
    fc.set("z_switch_lambda", "1.8");
    fc.set("evolver_perturbations", "2");  // rkdp45, which collects histograms
    fc.set("evolver_histograms", "yes");
    Cosmology cosmo(fc);
    const auto pt              = cosmo.GetPerturbationsModule();
    long long in_the_histogram = 0;
    for (const long long n : pt->erk_histograms_.err_accepted) {
      in_the_histogram += n;
    }
    std::printf("  accepted steps %lld, in the histogram %lld\n",
                pt->evolver_stats_.steps_accepted,
                in_the_histogram);
    expect(pt->evolver_stats_.steps_accepted == in_the_histogram, "the statistics of all pieces");

    // Breaks before the background table (a wide switch) and at today are skipped.
    for (const char* eta : {"0.05", "0.15", "4.3280851226668915"}) {
      for (const char* evolver : {"1", "2", "3"}) {
        FileContent wide = Matter("mPk", "1");
        wide.set("z_switch_lambda", eta[0] == '4' ? "1" : "1.8");
        wide.set("eta_switch_lambda", eta);
        wide.set("evolver_perturbations", evolver);
        Cosmology run_wide(wide);
        expect(PkAt(*run_wide.GetNonlinearModule(), 0.1) > 0., "a wide switch runs");
      }
    }
  });

  run("the sign-switching Lambda", []() {
    for (const char* z_switch : {"1.8", "2.0", "3.0"}) {
      std::vector<std::vector<double>> pk;
      std::vector<double> k;
      for (int i = 0; i <= 70; ++i) {
        k.push_back(0.3 + 0.01 * i);
      }
      for (const char* tolerance : {"1e-4", "1e-6"}) {  // the default, and a hundredth of it
        FileContent fc = Matter("mPk", "2");
        fc.set("z_switch_lambda", z_switch);
        fc.set("tol_perturb_integration", tolerance);
        Cosmology cosmo(fc);
        pk.push_back(PkAt(*cosmo.GetNonlinearModule(), k));
      }
      double worst = 0.;
      for (size_t i = 0; i < k.size(); ++i) {
        worst = std::max(worst, std::fabs(pk[0][i] / pk[1][i] - 1.));
      }
      std::printf("  z_t = %s: %.1e\n", z_switch, worst);
      expect(worst < 1e-4, "P(k) at the default tolerance");
    }
  });

  std::printf(failures ? "%d checks FAILED\n" : "all checks passed\n", failures);
  return failures ? 1 : 0;
}
