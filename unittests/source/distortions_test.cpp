// The sky-averaged spectral distortion: against class_public's numbers, the conservation of energy,
// and the inputs it refuses.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "background_module.h"
#include "cosmology.h"
#include "distortions_module.h"
#include "errors.h"
#include "perturbations_module.h"
#include "test_util.h"
#include "thermodynamics_module.h"

namespace {

FileContent Distorted() {
  FileContent fc = Quiet();
  fc.set("output", "Sd");
  fc.set("h", "0.6736");
  fc.set("omega_b", "0.02237");
  fc.set("omega_cdm", "0.12");
  fc.set("YHe", "0.2454");
  fc.set("A_s", "2.1e-9");
  fc.set("n_s", "0.9649");
  return fc;
}

double Derived(FileContent fc, const std::string& name) {
  return Cosmology(fc).GetDerivedParameter(name);
}

void CheckRatio(const char* what, double value, double reference, double tolerance) {
  std::printf("%s: %.5e, class_public %.5e, ratio %.4f\n",
              what,
              value,
              reference,
              value / reference);
  assert(std::fabs(value / reference - 1.) < tolerance);
}

/* class_public v3 (sd_branching_approx = exact, PIXIE). Its mu is 0.36% higher: 0.21% because its
   table uses z_th = 2.021e6, where the Green's function conserves energy for 2.0e6, 0.05% because
   it takes the Green's function, made at T = 2.726 K, as one for 2.7255 K, and the rest from z_th's
   dependence on the cosmology and the heat. Its acoustic heat leaves out the factor (1+R)^(-1/2) for
   the baryons. What that does to mu and y is taken from our own code, without and with it, so this is not a test
   of the factor: CheckAcousticHeat is. */
void CheckAgainstClassPublic() {
  FileContent fc         = Distorted();
  constexpr double kMu   = 1. - 0.004;
  constexpr double kY    = 1. - 0.066;
  constexpr double kCool = -5.28e-10; /* y of the cooling baryons, which has no such factor */
  auto y                 = [&](double theirs) { return (theirs - kCool) * kY + kCool; };
  CheckRatio("mu, LambdaCDM", Derived(fc, "mu_sd"), 1.90655e-8 * kMu, 0.005);
  CheckRatio("y, LambdaCDM", Derived(fc, "y_sd"), y(3.43502e-9), 0.005);

  fc.set("alpha_s", "0.01");
  CheckRatio("mu, running", Derived(fc, "mu_sd"), 2.90896e-8 * kMu, 0.005);
  CheckRatio("y, running", Derived(fc, "y_sd"), y(3.76127e-9), 0.005);

  /* its DM_annihilation_efficiency = 1.11265e-23 is per Joule, ours per kg; and
     chi_type = Galli_2013_file, our default, while its own default gives y = 3.866e-10 */
  fc = Distorted();
  fc.set("sd_only_exotic", "yes");
  fc.set("annihilation", "1e-6");
  CheckRatio("mu, annihilation", Derived(fc, "mu_sd"), 3.02701e-9, 0.005);
  CheckRatio("y, annihilation", Derived(fc, "y_sd"), 3.92285e-10, 0.002);
}

/* The heat of the acoustic waves against that of the photon perturbations themselves, with the source
   of Chluba, Khatri & Sunyaev (arXiv:1202.0057, with polarisation): a sum over waves, each of which
   oscillates. The factor for the baryons is 0.94 and
   0.90 here. The remaining 4% is matter, which weakens the waves that enter the horizon late: a better formula
   may come closer to 1. */
void CheckAcousticHeat(const char* omega_b) {
  constexpr double z    = 5000.;
  constexpr double kMin = 0.12; /* k_min_acc_diss */
  constexpr double kMax = 3.5;  /* twice k_D */
  constexpr int kRuns   = 10;
  constexpr int kEach   = 30;
  constexpr double step = (kMax - kMin) / (kRuns * kEach - 1);

  double sum = 0.;

  for (int run = 0; run < kRuns; run++) {
    std::string list;
    for (int i = 0; i < kEach; i++) {
      list += (i > 0 ? "," : "") + std::to_string(kMin + (run * kEach + i) * step);
    }
    FileContent fc = Distorted();
    fc.set("omega_b", omega_b);
    fc.set("output", "mTk");
    fc.set("gauge", "newtonian");
    fc.set("P_k_max_1/Mpc", "3.6");
    fc.set("k_output_values", list);
    Cosmology cosmo(fc);
    const auto& tables = cosmo.GetPerturbationsModule()->GetPerturbationTables(0);
    assert(tables.size() == kEach);
    for (int i = 0; i < kEach; i++) {
      const double k       = kMin + (run * kEach + i) * step;
      const OutputColumn a = tables[i].column("a");
      const size_t after   = std::ranges::lower_bound(a, 1. / (1. + z)) - a.begin();
      const double b       = (1. / (1. + z) - a[after - 1]) / (a[after] - a[after - 1]);
      auto at              = [&](const char* name) {
        const OutputColumn column = tables[i].column(name);
        return (1. - b) * column[after - 1] + b * column[after];
      };
      const double slip    = (at("theta_g") - at("theta_b")) / (3. * k);
      const double theta_2 = at("shear_g") / 2.;
      const double source  = 3. * slip * slip + 4.5 * theta_2 * theta_2 -
                             0.5 * theta_2 * (at("pol0_g") + at("pol2_g")) / 4.;
      const bool at_end    = (run == 0 && i == 0) || (run == kRuns - 1 && i == kEach - 1);
      sum += (at_end ? 0.5 : 1.) * step / k * 2.1e-9 * std::pow(k / 0.05, 0.9649 - 1.) * source;
    }
  }

  FileContent fc = Distorted();
  fc.set("omega_b", omega_b);
  Cosmology cosmo(fc);
  const auto background     = cosmo.GetBackgroundModule();
  const auto thermodynamics = cosmo.GetThermodynamicsModule();
  std::vector<double> back  = background->GetBackgroundAtZ(z);
  std::vector<double> thermo(thermodynamics->th_size_);
  int last = 0;
  thermodynamics->thermodynamics_at_z(z,
                                      thermodynamics->inter_normal_,
                                      &last,
                                      back.data(),
                                      thermo.data());
  const double H      = back[background->index_bg_H_];
  const double dkappa = thermo[thermodynamics->index_th_dkappa_];
  const double real   = 4. * sum * dkappa * (1. + z) / H;

  const OutputTable heat = cosmo.GetDistortionsModule()->GetHeatingOutputTable();
  const OutputColumn zs  = heat.column("z");
  size_t row             = 0;
  while (zs[row + 1] > z) {
    row++;
  }
  const double formula = heat.column("dQ_acoustic")[row];
  std::printf(
      "omega_b = %s: acoustic heat at z = 5000 %.4e, from the perturbations %.4e, ratio %.4f\n",
      omega_b,
      formula,
      real,
      real / formula);
  assert(real / formula > 0.94 && real / formula < 1.01);
}

/* Our own value, closely: z_th = 2.021e6 would move it by 0.2%. What fixes z_th is the energy in
   CosmoTherm's table, which scripts/make_distortions_greens_function.py checks. */
void CheckUnchanged() {
  const double mu = Derived(Distorted(), "mu_sd");
  assert(std::fabs(mu / 1.89197e-8 - 1.) < 5e-4);
}

/* Dark radiation that is a fluid does not damp the waves at horizon entry as neutrinos do: A is
   larger, and mu with it. At the same total radiation only the amplitude differs. */
void CheckFluidRadiation() {
  FileContent fc = Distorted();
  fc.set("N_ur", "3.544");
  const double neutrinos = Derived(fc, "mu_sd");
  fc.set("N_ur", "3.044");
  fc.set("N_wzdr", "0.5");
  fc.set("log10_zt_wzdr", "4.3");
  fc.set("rg_wzdr", "1e-3");
  const double fluid = Derived(fc, "mu_sd");
  std::printf("Delta N = 0.5 as neutrinos: mu = %.4e, as a fluid: %.4e\n", neutrinos, fluid);
  assert(fluid / neutrinos > 1.02 && fluid / neutrinos < 1.05);
}

/* What the photons got is in the distortion or in their temperature, whatever the fit calls mu and
   y: a check of the units, the interpolation and the fit, but not of z_th, which only moves energy from
   one to the other. The channels cover nearly the whole spectrum here. */
void CheckEnergy() {
  FileContent fc = Distorted();
  fc.set("sd_detector_nu_min", "3.");
  fc.set("sd_detector_nu_max", "2200.");
  fc.set("sd_detector_nu_delta", "1.");
  Cosmology cosmo(fc);
  const auto distortions = cosmo.GetDistortionsModule();

  const OutputTable spectrum = distortions->GetOutputTable();
  const OutputColumn nu      = spectrum.column("nu [GHz]");
  const OutputColumn total   = spectrum.column("DI_tot [Jy/sr]");
  const OutputColumn shift   = spectrum.column("DI_g [Jy/sr]");
  double intensity           = 0.;
  double shift_intensity     = 0.;
  for (size_t i = 1; i < nu.size(); i++) {
    intensity       += 0.5 * (nu[i] - nu[i - 1]) * (total[i] + total[i - 1]);
    shift_intensity += 0.5 * (nu[i] - nu[i - 1]) * (shift[i] + shift[i - 1]);
  }
  /* a temperature shift g carries 4 g of the energy, which calibrates the units */
  const double found = 4. * distortions->g_ * (1. + intensity / shift_intensity);

  const OutputTable history = distortions->GetHeatingOutputTable();
  const OutputColumn z      = history.column("z");
  const OutputColumn heat   = history.column("dQ_tot");
  double injected           = 0.;
  for (size_t i = 1; i < z.size(); i++) {
    injected += 0.5 * std::log((1. + z[i - 1]) / (1. + z[i])) * (heat[i] + heat[i - 1]);
  }
  std::printf("energy: %.5e injected, %.5e in the spectrum\n", injected, found);
  assert(std::fabs(found / injected - 1.) < 1e-3);
}

/* The other outputs must not move the distortion, nor the distortion need them. */
void CheckWithOtherOutput() {
  FileContent fc     = Distorted();
  const double alone = Derived(fc, "mu_sd");
  fc.set("output", "mPk,Sd");
  const double with_pk = Derived(fc, "mu_sd");
  std::printf("mu alone %.8e, beside P(k) %.8e\n", alone, with_pk);
  assert(std::fabs(with_pk / alone - 1.) < 1e-6);
}

void CheckRefused(const char* what, const FileContent& input, const std::string& message) {
  const std::string error = MessageOf<std::exception>([&] {
    FileContent fc = input;
    Cosmology(fc).GetDistortionsModule();
  });
  std::printf("%s: %s\n", what, error.c_str());
  assert(Contains(error, message));
}

void CheckRefusals() {
  FileContent fc = Distorted();
  fc.set("ic", "ad,cdi");
  CheckRefused("isocurvature", fc, "adiabatic initial conditions only");

  fc = Distorted();
  fc.set("sd_detector_name", "COBE");
  CheckRefused("unknown spectrometer", fc, "is not known");

  fc.set("sd_detector_name", "PIXIE");
  fc.set("sd_detector_nu_min", "100.");
  CheckRefused("name and channels", fc, "not both");

  fc = Distorted();
  fc.set("sd_detector_nu_min", "100.");
  fc.set("sd_detector_nu_max", "130.");
  fc.set("sd_detector_nu_delta", "15.");
  CheckRefused("three channels", fc, "between four and 1e5");

  for (const auto& [name, value] : {std::pair{"sd_z_size", "1"},
                                    {"sd_z_min", "6e6"},
                                    {"sd_k_per_decade", "0"},
                                    {"k_min_acc_diss", "0"},
                                    {"k_min_acc_diss", "3e5"}}) {
    FileContent bad = Distorted();
    bad.set(name, value);
    CheckRefused(name, bad, name);
  }
  fc.set("sd_detector_nu_delta", "1e-8");
  CheckRefused("too many channels", fc, "between four and 1e5");
  fc.set("sd_detector_nu_delta", "15.");

  FileContent nothing = Distorted();
  nothing.set("sd_only_exotic", "yes");
  CheckRefused("no heat", nothing, "leaves no heat");

  nothing = Distorted();
  nothing.set("non linear", "halofit");
  CheckRefused("halofit without a spectrum", nothing, "no linear computation");

  fc.set("sd_detector_nu_max", "3000.");
  CheckRefused("beyond the table", fc, "does not cover the channels");

  fc = Distorted();
  fc.set("P_k_ini type", "external_Pk");
  fc.set("command", "cat external_Pk/Pk_example.dat");
  fc.set("allow_unread_parameters", "yes");  // A_s and n_s
  CheckRefused("external P(k) up to k = 10", fc, "k_max_acc_diss");

  /* mu without 'Sd' */
  fc = Distorted();
  fc.set("output", "");
  fc.set("allow_unread_parameters", "yes");
  const std::string error = MessageOf<std::exception>([&] { Derived(fc, "mu_sd"); });
  assert(Contains(error, "add 'Sd'"));
}

}  // namespace

int main() {
  CheckAgainstClassPublic();
  CheckAcousticHeat("0.02237");
  CheckAcousticHeat("0.035");
  CheckUnchanged();
  CheckFluidRadiation();
  CheckEnergy();
  CheckWithOtherOutput();
  CheckRefusals();
  return 0;
}
