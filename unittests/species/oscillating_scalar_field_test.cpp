// The scalar field where it oscillates, tracks, or closes the budget (#586).
//
// 1. The frequency the axion's potential reports is that of the field: m for n = 1, and
//    0.8472 sqrt(lambda) A for n = 2, the quartic well V = lambda phi^4/4.
// 2. The background table has twenty rows per period: an n = 2 field turns ever faster per e-fold,
//    and at the default step it had 4.5, which put TT three orders of magnitude off.
// 3. The parametric resonance of an n = 2 field that oscillates long enough is refused, whatever
//    the output, as a computation error; the same field peaking later runs.
// 4. A field too fast to follow is refused at once.
// 5. A field that closes the budget (Omega_scf < 0) does so: H(z = 0) = H0, with h given or shot
//    for 100*theta_s. The exponential's was never tuned, and the axion's met the closure value of
//    the first guess of h.
// 6. A density the axion cannot reach is an error; the search doubled the mass without end.
// 7. The attractor initial condition is the attractor: Omega_scf = 4/lambda^2 from the first row,
//    so that Neff, read there, counts the field.
#include <cassert>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "background_module.h"
#include "cosmology.h"
#include "perturbations_module.h"
#include "scalar_field_potential.h"
#include "test_util.h"

namespace {

FileContent Axion(const char* n, const char* theta) {
  FileContent fc = Quiet();
  fc.set("scf_potential", "axion");
  fc.set("n_axion", n);
  fc.set("Theta_initial_scf", theta);
  return fc;
}

FileContent AxionPeak(const char* n, const char* log10_z) {
  FileContent fc = Axion(n, "2.7");
  fc.set("f_peak_scf", "0.1");
  fc.set("log10_z_peak_scf", log10_z);
  return fc;
}

double HTodayOverH0(FileContent fc) {
  Cosmology cosmo(fc);
  const auto& bg = *cosmo.GetBackgroundModule();
  const double H = bg.background_table_[(bg.bt_size_ - 1) * bg.bg_size_ + bg.index_bg_H_];
  return H / cosmo.GetInputModule()->background_.H0;
}

}  // namespace

int main() {
  run("the frequency of the axion field", []() {
    const ScalarFieldPotential axion = AxionScalarFieldPotential();
    constexpr double kM              = 3.;
    constexpr double kF              = 0.2;
    constexpr double kA              = 1e-3;  // the amplitude, well inside the power law
    for (const double n : {1., 2.}) {
      const std::vector<double> params = {kM, kF, n, 1.};
      const double omega               = axion.oscillation_frequency(axion.V(kA, params), params);
      // V = m^2 f^2 (phi^2/(2 f^2))^n: for n = 2, lambda = m^2/f^2
      const double expected = (n == 1.) ? kM : 0.8472131 * kM / kF * kA;
      std::printf("  n = %g: omega = %.6g, expected %.6g\n", n, omega, expected);
      expect(std::fabs(omega / expected - 1.) < 2e-5, "omega");
    }
  });

  run("the table resolves the oscillation", []() {
    FileContent fc = AxionPeak("2", "3.5");
    Cosmology cosmo(fc);
    const OutputTable t = cosmo.GetBackgroundModule()->GetOutputTable();
    const auto z        = t.column("z");
    const auto phi      = t.column("phi_scf");
    int crossings       = 0;
    int first           = 0;
    int last            = 0;
    for (int i = 1; i < static_cast<int>(t.rows()); ++i) {
      if (z[i] < 1.7 && phi[i - 1] * phi[i] < 0.) {  // the last e-fold
        first = (crossings++ == 0) ? i : first;
        last  = i;
      }
    }
    const double rows = 2. * (last - first) / (crossings - 1);
    std::printf("  %zu rows, %.1f per period in the last e-fold\n", t.rows(), rows);
    expect(crossings > 10 && rows > 18., "twenty rows per period");
  });

  run("the resonance is refused, whatever the output", []() {
    for (const auto& [log10_z, resonant] : {std::pair{"3.2", false}, std::pair{"3.5", true}}) {
      for (const char* output : {"mPk", "tCl"}) {
        FileContent fc = AxionPeak("2", log10_z);
        fc.set("output", output);
        const std::string what = MessageOf<std::runtime_error>([&]() {
          Cosmology cosmo(fc);
          cosmo.GetPerturbationsModule();
        });
        std::printf("  log10 z = %s, %s: %s\n", log10_z, output, what.empty() ? "runs" : "refused");
        expect(Contains(what, "parametric resonance") == resonant, "refused if resonant");
      }
    }
  });

  run("a field too fast to follow",
      []() { ExpectThrow<std::runtime_error>(AxionPeak("1", "3.5"), "too fast to follow", true); });

  run("a field that closes the budget", []() {
    FileContent exponential = Quiet();
    exponential.set("attractor_ic_scf", "no");
    exponential.set("scf_parameters", "1, 0, 0, 0, 16, 0");
    exponential.set("scf_tuning_index", "4");
    FileContent axion = Axion("1", "2.5");
    axion.set("f_axion", "0.5");
    for (const auto& [name, fc] :
         {std::pair{"exponential", exponential}, std::pair{"axion", axion}}) {
      for (const auto& [key, value] :
           {std::pair{"h", "0.67"}, std::pair{"100*theta_s", "1.0411"}}) {
        FileContent closing = fc;
        closing.set("Omega_Lambda", "0");
        closing.set("Omega_fld", "0");
        closing.set("Omega_scf", "-1");
        closing.set(key, value);
        const double ratio = HTodayOverH0(closing);
        std::printf("  %s, %s given: H(z=0)/H0 - 1 = %.1e\n", name, key, ratio - 1.);
        expect(std::fabs(ratio - 1.) < 1e-5, "H(z = 0) = H0");
      }
    }
  });

  run("an initial phi where the potential vanishes", []() {
    // V = (phi - 12)^2 exp(-phi) with the search for phi_ini started at 12: V'/V is 0/0 there
    FileContent fc = Quiet();
    fc.set("h", "0.67");
    fc.set("Omega_fld", "0");
    fc.set("Omega_scf", "0.3");
    fc.set("attractor_ic_scf", "no");
    fc.set("scf_parameters", "1, 2, 0, 12, 12, 0");
    fc.set("scf_tuning_index", "4");
    expect(std::fabs(HTodayOverH0(fc) - 1.) < 1e-5, "H(z = 0) = H0");
  });

  run("a density out of reach", []() {
    FileContent fc = Axion("1", "1");
    fc.set("f_axion", "0.5");
    fc.set("Omega_scf", "0.3");  // at most 0.07 for any mass
    ExpectThrow<std::runtime_error>(fc, "no sign change", true);
    fc.set("Omega_scf", "0.05");
    expect(std::fabs(HTodayOverH0(fc) - 1.) < 1e-5, "one within reach");
  });

  run("the attractor", []() {
    constexpr double kLambda = 17.3;
    FileContent fc           = Quiet();
    fc.set("q.type", "scalar_field");
    fc.set("q.Omega", "0.01");
    fc.set("q.shooting_parameter", "17.3");
    fc.set("q.parameters", "17.3, 0, 0, 0");
    Cosmology cosmo(fc);
    const OutputTable t = cosmo.GetBackgroundModule()->GetOutputTable();
    const double omega  = t.column("(.)rho_q")[0] / t.column("(.)rho_crit")[0];
    std::printf("  Omega at the start %.6f, 4/lambda^2 = %.6f\n", omega, 4. / kLambda / kLambda);
    expect(std::fabs(omega * kLambda * kLambda / 4. - 1.) < 1e-3, "Omega = 4/lambda^2");
  });

  std::printf(failures ? "%d checks FAILED\n" : "all checks passed\n", failures);
  return failures ? 1 : 0;
}
