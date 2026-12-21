/** The neutrino stage that the BBN network runs on: a thermal history and an
 *  electron-neutrino spectrum, sampled in ln a by whatever code computed them
 *  (docs/superpowers/specs/2026-12-17-bbn-neutrino-stage-design.md).
 *
 *  The stage only stores and interpolates. These tests pin the three ways that can go
 *  wrong without any physics noticing: an interpolation that is less accurate than
 *  the network needs, a frozen continuation that is not exactly free streaming, and
 *  samples that the network could not use being accepted.
 */

#include "bbn_stage.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

bool Close(double a, double b, double rtol) {
  return std::fabs(a - b) <= rtol * std::fabs(b);
}

/** A stand-in history: T_gamma a slides from 1 to 1.4 across "annihilation" near
 *  a = 1/0.3 MeV^-1, and the neutrinos are thermal at T_nu a = r(ln a), heated from 1
 *  to 1.002. The shapes are smooth and otherwise arbitrary. */
double ZOf(double ln_a) {
  return 1.0 + 0.4 / (1.0 + std::exp(-2.0 * (ln_a - std::log(1.0 / 0.3))));
}
double ROf(double ln_a) {
  return 1.0 + 0.002 / (1.0 + std::exp(-2.0 * (ln_a - std::log(1.0 / 0.5))));
}
double Fd(double x) {
  return 1.0 / (std::exp(x) + 1.0);
}

/** w = 1 for all samples unless `w_follows`, when it is the spectrum's own r. */
BbnStageSamples ThermalSamples(int n_samples, int n_y, double y_max, bool w_follows = false) {
  BbnStageSamples s;
  const double first = std::log(1.0 / 10.0); /* T_free = 10 MeV */
  const double last  = std::log(1.0 / 0.01); /* T_free = 10 keV */
  /* Quadratic in j, dense where the Fermi-Dirac shape bends: on a uniform grid of the
     same 81 points the ratio's spline is 500 times worse near y = 0.4 [M]. */
  for (int j = 0; j < n_y; ++j) {
    const double u = j / (n_y - 1.0);
    s.y.push_back(y_max * u * u);
  }
  for (int i = 0; i < n_samples; ++i) {
    const double ln_a = first + (last - first) * i / (n_samples - 1.0);
    const double r    = ROf(ln_a);
    s.ln_a.push_back(ln_a);
    s.z.push_back(ZOf(ln_a));
    s.rho_rad.push_back(3.0 + ZOf(ln_a)); /* comoving: smooth and positive is all it needs */
    s.rho_nu.push_back(r * r * r * r);
    s.w.push_back(w_follows ? r : 1.0);
    for (double y : s.y) {
      s.f_nue.push_back(Fd(y / r));
    }
  }
  return s;
}

/** A thermal spectrum must come back to the accuracy the weak rates need, between
 *  the grid points as well as on them. The ratio f (e^y + 1) is what is splined; for
 *  a heated thermal spectrum it bends near y ~ 1 and is a slow exponential beyond. */
void test_thermal_spectrum_is_reproduced() {
  const BbnNeutrinoStage stage(ThermalSamples(64, 81, 40.0));
  double worst = 0.0;
  for (int i = 0; i < stage.Samples(); i += 7) {
    const double ln_a = stage.LnA(i);
    const double a    = std::exp(ln_a);
    const double r    = ROf(ln_a);
    for (double y = 0.013; y < 35.0; y += 0.37) {
      const double f = stage.Occupation(i, ln_a, y / a);
      worst          = std::max(worst, std::fabs(f / Fd(y / r) - 1.0));
    }
  }
  /* Measured 2.5e-9. */
  assert(worst < 1.0e-8);
}

/** Stored against its own temperature, a thermal spectrum's ratio is 1 and comes
 *  back to rounding, at any momentum and with any grid. */
void test_spectrum_against_its_own_temperature() {
  const BbnNeutrinoStage stage(ThermalSamples(16, 5, 20.0, true));
  for (int i = 0; i < stage.Samples(); ++i) {
    const double ln_a = stage.LnA(i);
    const double a    = std::exp(ln_a);
    const double r    = ROf(ln_a);
    for (double y = 0.013; y < 60.0; y += 0.37) {
      assert(Close(stage.Occupation(i, ln_a, y / a), Fd(y / r), 1.0e-13));
    }
    assert(Close(stage.TailTemperature(i, ln_a), r / a, 1.0e-15));
  }
}

/** At the start of the network after a low reheating the neutrinos are still being
 *  produced, at a fraction of the comoving temperature 1/a, and they are not thermal:
 *  here a filling 0.8/(1 + (y/2)^2) of a spectrum at w = 0.28, as FortEPiaNO has it at
 *  T_gamma = 8.6 MeV for T_RH = 3 MeV, on FortEPiaNO's 30 nodes. Stored against its w
 *  the spectrum comes back to 3.2e-6 of its largest y^2 f, against 1/a to 7.5e-5
 *  (measured 2026-12-18; with a spline of g rather than ln g it was 1.0e-5 and 9.1e-4). */
void test_cold_spectrum_against_its_w() {
  /* y_grid.dat of FortEPiaNO's low-reheating example (Ny = 30, y_max = 20). */
  const std::vector<double> nodes = {0.0827431808, 0.193683286, 0.344387641, 0.535166932,
                                     0.766116605,  1.037296,    1.34875854,  1.70055969,
                                     2.09275964,   2.52542438,  2.99862629,  3.51244436,
                                     4.0669644,    4.66227923,  5.29848873,  5.97570001,
                                     6.6940275,    7.45359308,  8.2545262,   9.096964,
                                     9.98105147,   10.9069416,  11.8747954,  12.8847823,
                                     13.9370801,   15.0318754,  16.1693635,  17.3497488,
                                     18.5732449,   19.840075};
  constexpr double kW             = 0.28;
  const auto f     = [](double y) { return 0.8 / (1.0 + 0.25 * y * y) * Fd(y / kW); };
  const auto worst = [&](double w) {
    BbnStageSamples s;
    s.y = nodes;
    for (int i = 0; i < 4; ++i) {
      s.ln_a.push_back(-4.0 + 0.01 * i);
      s.z.push_back(kW);
      s.rho_rad.push_back(1.0);
      s.rho_nu.push_back(0.1);
      s.w.push_back(w);
      for (double y : nodes) {
        s.f_nue.push_back(f(y));
      }
    }
    const BbnNeutrinoStage stage(s);
    const double a = std::exp(stage.LnA(1));
    double peak    = 0.0;
    double err     = 0.0;
    for (double y = 0.09; y < 19.8; y += 0.01) {
      peak = std::max(peak, y * y * f(y));
      err  = std::max(err, y * y * std::fabs(stage.Occupation(1, stage.LnA(1), y / a) - f(y)));
    }
    return err / peak;
  };
  const double own  = worst(kW);
  const double unit = worst(1.0);
  std::printf("cold spectrum: worst y^2 |df| / max y^2 f = %.2e against w, %.2e against 1/a\n",
              own,
              unit);
  assert(own < 1.0e-5);
  assert(unit > 10.0 * own);
}

/** Early after a low reheating at 1 MeV the spectrum is colder still (w = 0.04 at 12.7 MeV)
 *  and exactly 0 at the larger momenta. A spline of g = f (e^{y/w} + 1) then rang over
 *  hundreds of decades and gave f = -3e110 between nodes, and the network failed. The stage
 *  splines ln g with f floored at 1e-30 of its largest: f stays in [0, 1], and comes back
 *  to 1.25e-2 of the largest y^2 f (measured 2026-12-18) across a cut of 23 e-folds between
 *  two nodes. */
void test_spectrum_with_zeros() {
  const std::vector<double> nodes = {0.0827431808, 0.193683286, 0.344387641, 0.535166932,
                                     0.766116605,  1.037296,    1.34875854,  1.70055969,
                                     2.09275964,   2.52542438,  2.99862629,  3.51244436,
                                     4.0669644,    4.66227923,  5.29848873,  5.97570001,
                                     6.6940275,    7.45359308,  8.2545262,   9.096964,
                                     9.98105147,   10.9069416,  11.8747954,  12.8847823,
                                     13.9370801,   15.0318754,  16.1693635,  17.3497488,
                                     18.5732449,   19.840075};
  constexpr double kW             = 0.04;
  const auto f = [](double y) { return y < 2.0 ? 0.3 / (1.0 + 4.0 * y * y) * Fd(y / kW) : 0.0; };
  BbnStageSamples s;
  s.y = nodes;
  for (int i = 0; i < 4; ++i) {
    s.ln_a.push_back(-4.0 + 0.01 * i);
    s.z.push_back(kW);
    s.rho_rad.push_back(1.0);
    s.rho_nu.push_back(1.0e-6);
    s.w.push_back(kW);
    for (double y : nodes) {
      s.f_nue.push_back(f(y));
    }
  }
  const BbnNeutrinoStage stage(s);
  const double a = std::exp(stage.LnA(1));
  double peak    = 0.0;
  double err     = 0.0;
  for (double y = 0.01; y < 30.0; y *= 1.01) {
    const double got = stage.Occupation(1, stage.LnA(1), y / a);
    assert(got >= 0.0 && got <= 1.0);
    peak = std::max(peak, y * y * f(y));
    err  = std::max(err, y * y * std::fabs(got - f(y)));
  }
  std::printf("spectrum with zeros: worst y^2 |df| / max y^2 f = %.2e\n", err / peak);
  assert(err / peak < 3.0e-2);
}

/** The thermal history between samples: cubic splines of the comoving z and
 *  rho a^4, which vary slowly, turned back into T_gamma and rho. */
void test_history_between_samples() {
  const BbnNeutrinoStage stage(ThermalSamples(400, 11, 20.0));
  double worst_T   = 0.0;
  double worst_rho = 0.0;
  for (int i = 0; i + 1 < stage.Samples(); ++i) {
    const double mid = 0.5 * (stage.LnA(i) + stage.LnA(i + 1));
    worst_T = std::max(worst_T, std::fabs(stage.TGamma(mid) * std::exp(mid) / ZOf(mid) - 1.0));
    const double a4 = std::exp(4.0 * mid);
    worst_rho = std::max(worst_rho, std::fabs(stage.RhoRad(mid) * a4 / (3.0 + ZOf(mid)) - 1.0));
    const double r = ROf(mid);
    assert(Close(stage.RhoNu(mid) * a4, r * r * r * r, 1.0e-8));

    /* The one-call form the network uses is the same numbers, to rounding: under
       -ffast-math the compiler may round a^-4 differently where it inlines it. */
    const BbnStageState at = stage.At(mid);
    assert(Close(at.z, stage.Z(mid), 1.0e-14) && Close(at.T_gamma, stage.TGamma(mid), 1.0e-14));
    assert(Close(at.rho_rad, stage.RhoRad(mid), 1.0e-14));
    assert(Close(at.rho_nu, stage.RhoNu(mid), 1.0e-14));
  }
  assert(worst_T < 1.0e-8);
  assert(worst_rho < 1.0e-8);
}

/** The inverse, which the network uses to start at T9_initial and to place the
 *  history rows evenly in ln T. */
void test_inverse_temperature() {
  const BbnNeutrinoStage stage(ThermalSamples(400, 11, 20.0));
  for (double ln_a = stage.LnA(0) + 0.01; ln_a < stage.LnA(stage.Samples() - 1); ln_a += 0.093) {
    assert(std::fabs(stage.LnAAt(stage.TGamma(ln_a)) - ln_a) < 1.0e-11);
  }
  /* The ends exactly, so a network starting at the first sample's temperature
     starts on it. */
  assert(stage.LnAAt(stage.TGamma(stage.LnA(0))) == stage.LnA(0));
}

/** Past its last sample the stage free-streams: z, rho a^4 and the comoving
 *  spectrum are frozen. That is exact once the pairs are gone, and the network
 *  decides whether they are. Before the first sample there is nothing to say. */
void test_frozen_continuation() {
  const BbnNeutrinoStage stage(ThermalSamples(100, 41, 40.0));
  const int last         = stage.Samples() - 1;
  const double ln_last   = stage.LnA(last);
  const double ln_beyond = ln_last + 2.5;
  const double scale     = std::exp(ln_beyond - ln_last);

  assert(Close(stage.TGamma(ln_beyond), stage.TGamma(ln_last) / scale, 1.0e-14));
  assert(Close(stage.RhoRad(ln_beyond), stage.RhoRad(ln_last) / std::pow(scale, 4), 1.0e-14));
  assert(Close(stage.RhoNu(ln_beyond), stage.RhoNu(ln_last) / std::pow(scale, 4), 1.0e-14));
  assert(std::fabs(stage.LnAAt(stage.TGamma(ln_beyond)) - ln_beyond) < 1.0e-12);

  /* The same comoving momentum, the same occupation. */
  const double y = 2.7;
  assert(Close(stage.Occupation(last, ln_beyond, y / std::exp(ln_beyond)),
               stage.Occupation(last, ln_last, y / std::exp(ln_last)),
               1.0e-14));

  bool threw = false;
  try {
    stage.TGamma(stage.LnA(0) - 0.1);
  }
  catch (const std::exception&) {
    threw = true;
  }
  assert(threw);

  threw = false;
  try {
    stage.LnAAt(1.01 * stage.TGamma(stage.LnA(0)));
  }
  catch (const std::exception&) {
    threw = true;
  }
  assert(threw);
}

/** Outside the momentum grid the ratio is held, so the tail stays exponential at the
 *  sample's temperature w/a. */
void test_spectrum_outside_the_grid() {
  BbnStageSamples s = ThermalSamples(20, 41, 20.0);
  for (double& w : s.w) {
    w = 1.3;
  }
  const BbnNeutrinoStage stage(s);
  const int i       = 10;
  const double ln_a = stage.LnA(i);
  const double a    = std::exp(ln_a);
  const double g20  = stage.Occupation(i, ln_a, 20.0 / a) * (std::exp(20.0 / 1.3) + 1.0);
  for (double y : {25.0, 40.0, 60.0}) {
    assert(Close(stage.Occupation(i, ln_a, y / a) * (std::exp(y / 1.3) + 1.0), g20, 1.0e-12));
  }
  /* Below the first point too, which here is y = 0 itself: nothing to hold. */
  assert(Close(stage.Occupation(i, ln_a, 0.0), Fd(0.0), 1.0e-6));
}

/** The derivatives of the spectrum in the energy, which the finite-nucleon-mass
 *  corrections of the weak rates take (bbn_weak.h).
 *
 *  They must be the derivatives of the occupation that is returned, which a central
 *  difference of it checks at any momentum inside the grid, and those of the thermal
 *  spectrum the samples hold. Stored against its own temperature the ratio is 1 and
 *  both come back to rounding; stored against w = 1 they come from the spline of ln g,
 *  to 3.1e-8 and 7.9e-7 of the spectrum's own scale [M]. */
void test_spectrum_derivatives() {
  /* Fermi-Dirac at temperature T (in MeV) and its derivatives in the energy. */
  const auto fd = [](double energy, double T, double* d1, double* d2) {
    const double f = Fd(energy / T);
    *d1            = -f * (1.0 - f) / T;
    *d2            = f * (1.0 - f) * (1.0 - 2.0 * f) / (T * T);
    return f;
  };

  const BbnNeutrinoStage own(ThermalSamples(16, 5, 20.0, true));
  const BbnNeutrinoStage splined(ThermalSamples(64, 81, 40.0));
  double worst_d1 = 0.0;
  double worst_d2 = 0.0;
  for (int i = 0; i < 16; i += 3) {
    const double ln_a = own.LnA(i);
    const double a    = std::exp(ln_a);
    const double T    = ROf(ln_a) / a;
    for (double y = 0.013; y < 60.0; y += 0.37) {
      double d1      = 0.;
      double d2      = 0.;
      double e1      = 0.;
      double e2      = 0.;
      const double f = own.Occupation(i, ln_a, y / a, &d1, &d2);
      const double e = fd(y / a, T, &e1, &e2);
      assert(Close(f, e, 1.0e-13));
      assert(Close(f, own.Occupation(i, ln_a, y / a), 0.0));
      assert(std::fabs(d1 - e1) < 1.0e-12 * e / T);
      assert(std::fabs(d2 - e2) < 1.0e-12 * e / (T * T));
    }
  }
  for (int i = 0; i < splined.Samples(); i += 7) {
    const double ln_a = splined.LnA(i);
    const double a    = std::exp(ln_a);
    const double T    = ROf(ln_a) / a;
    for (double y = 0.013; y < 35.0; y += 0.37) {
      double d1      = 0.;
      double d2      = 0.;
      double e1      = 0.;
      double e2      = 0.;
      const double f = splined.Occupation(i, ln_a, y / a, &d1, &d2);
      const double e = fd(y / a, T, &e1, &e2);
      worst_d1       = std::max(worst_d1, std::fabs(d1 - e1) * T / e);
      worst_d2       = std::max(worst_d2, std::fabs(d2 - e2) * T * T / e);

      /* The derivatives of the returned occupation, by central differences. */
      const double h  = 1.0e-4 * T;
      double up1      = 0.;
      double dn1      = 0.;
      double unused   = 0.;
      const double up = splined.Occupation(i, ln_a, y / a + h, &up1, &unused);
      const double dn = splined.Occupation(i, ln_a, y / a - h, &dn1, &unused);
      assert(std::fabs((up - dn) / (2.0 * h) - d1) < 1.0e-6 * f / T);
      assert(std::fabs((up1 - dn1) / (2.0 * h) - d2) < 1.0e-6 * f / (T * T));
    }
  }
  std::printf("spectrum derivatives: worst T |df'| / f = %.2e, T^2 |df''| / f = %.2e\n",
              worst_d1,
              worst_d2);
  assert(worst_d1 < 2.0e-7);
  assert(worst_d2 < 5.0e-6);

  /* Outside the grid ln g is held, and the derivatives are those of g times the
     Fermi-Dirac spectrum at w. */
  const int i       = 20;
  const double ln_a = splined.LnA(i);
  const double a    = std::exp(ln_a);
  double d1         = 0.;
  double d2         = 0.;
  const double f    = splined.Occupation(i, ln_a, 50.0 / a, &d1, &d2);
  assert(Close(d1, -f * a, 1.0e-12));
  assert(Close(d2, f * a * a, 1.0e-12));
}

/** Samples the network cannot use must be refused at construction, where the
 *  producer is still on the stack, not discovered as a NaN in Y_p. */
void test_refuses_unusable_samples() {
  const auto refused = [](const std::function<void(BbnStageSamples&)>& spoil) {
    BbnStageSamples s = ThermalSamples(20, 11, 20.0);
    spoil(s);
    try {
      BbnNeutrinoStage stage(s);
    }
    catch (const std::exception&) {
      return true;
    }
    return false;
  };

  assert(!refused([](BbnStageSamples&) {}));
  const std::vector<std::function<void(BbnStageSamples&)>> spoilers = {
      [](BbnStageSamples& s) { s.ln_a.resize(1); },
      [](BbnStageSamples& s) { s.ln_a[5] = s.ln_a[4]; },
      [](BbnStageSamples& s) { s.z.pop_back(); },
      [](BbnStageSamples& s) { s.rho_rad.pop_back(); },
      [](BbnStageSamples& s) { s.rho_nu.pop_back(); },
      [](BbnStageSamples& s) { s.w.pop_back(); },
      [](BbnStageSamples& s) { s.w[3] = 0.0; },
      [](BbnStageSamples& s) { s.w[3] = std::nan(""); },
      [](BbnStageSamples& s) { s.f_nue.pop_back(); },
      [](BbnStageSamples& s) { s.y[3] = s.y[2]; },
      [](BbnStageSamples& s) {
        s.y.resize(3);
        s.f_nue.resize(3 * s.ln_a.size());
      },
      [](BbnStageSamples& s) { s.rho_rad[7] = 0.0; },
      [](BbnStageSamples& s) { s.f_nue[17] = -1.0e-3; },
      [](BbnStageSamples& s) { s.f_nue[17] = 1.001; },
      [](BbnStageSamples& s) { s.f_nue[17] = std::nan(""); },
      [](BbnStageSamples& s) { s.ln_a[5] = std::nan(""); },
      [](BbnStageSamples& s) { s.z[6] = std::nan(""); },
      [](BbnStageSamples& s) { s.rho_nu[6] = std::numeric_limits<double>::infinity(); },
      /* The network's clock is T_gamma falling: a stage where it rises is refused. */
      [](BbnStageSamples& s) { s.z[8] = 2.0 * s.z[7] * std::exp(s.ln_a[8] - s.ln_a[7]); },
  };
  for (const auto& spoil : spoilers) {
    assert(refused(spoil));
  }
}

}  // namespace

int main() {
  test_thermal_spectrum_is_reproduced();
  test_spectrum_against_its_own_temperature();
  test_cold_spectrum_against_its_w();
  test_spectrum_with_zeros();
  test_history_between_samples();
  test_inverse_temperature();
  test_frozen_continuation();
  test_spectrum_outside_the_grid();
  test_spectrum_derivatives();
  test_refuses_unusable_samples();
  std::printf("bbn stage tests passed\n");
  return 0;
}
