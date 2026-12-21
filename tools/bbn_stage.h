#pragma once

/** @file bbn_stage.h The neutrino stage that the BBN network runs on.
 *
 *  Design: docs/superpowers/specs/2026-12-17-bbn-neutrino-stage-design.md
 *
 *  BBN sees the neutrinos twice: through their energy density, which sets the
 *  expansion rate, and through the electron-neutrino occupation, which enters the
 *  n <-> p rates directly. A stage carries both, together with the photon
 *  temperature, as samples in ln a from whatever code computed them: the
 *  momentum-averaged decoupling of bbn_solver.h, FortEPiaNO, or later a code with the
 *  full density matrices. The network does not care which, and that is the point.
 *
 *  UNITS. a is in MeV^-1, so y = a p is the comoving momentum, z = a T_gamma and a^4 rho
 *  are dimensionless. Its normalisation is the producer's. FortEPiaNO and
 *  tools/decay_harness.h choose it so that a neutrino that decoupled early and was never
 *  heated has T = 1/a. After a low reheating it is not so: FortEPiaNO starts the photons
 *  at z = 0.03, and the neutrinos end near T = 1.18/a for T_RH = 3 MeV.
 *
 *  WHY THE STAGE CARRIES ITS OWN ENERGY DENSITY. Its T_gamma(a) and its rho come from
 *  one plasma model. Recomputing H from BbnPlasma on top of an external T_gamma would
 *  mix two models (FortEPiaNO's QED treatment and muons are not ours), and energy
 *  would not be conserved between them. */

#include <cmath>
#include <vector>

/** What a producer hands over: samples at strictly increasing ln a. */
struct BbnStageSamples {
  std::vector<double> ln_a;    /**< a in MeV^-1, so that a free-streaming T is 1/a */
  std::vector<double> z;       /**< a T_gamma */
  std::vector<double> rho_rad; /**< a^4 rho of everything that sets H except the baryons */
  std::vector<double> rho_nu;  /**< a^4 rho of the three flavours, neutrinos and antineutrinos */
  /** a T of the Fermi-Dirac spectrum that f_nue is stored against, one per sample: any
   *  positive value works, and the closer to the spectrum's own temperature the better
   *  the interpolation in momentum (see BbnNeutrinoStage). */
  std::vector<double> w;
  std::vector<double> y; /**< comoving momenta a p, strictly increasing, shared by all samples */
  std::vector<double> f_nue; /**< f_nue(y_j) at sample i, at index i * y.size() + j */
};

/** The thermal history at one ln a. */
struct BbnStageState {
  double z       = 0.; /**< a T_gamma */
  double T_gamma = 0.; /**< MeV */
  double rho_rad = 0.; /**< MeV^4, everything that sets H except the baryons */
  double rho_nu  = 0.; /**< MeV^4, the three flavours */
};

/** The samples, checked and splined.
 *
 *  z and the comoving densities are cubic splines in ln a: they vary slowly, unlike
 *  T_gamma and rho themselves. The spectrum is never interpolated in time: the
 *  network asks for it at a sample. In momentum it is the ratio g(y) = f(y)(e^{y/w} + 1)
 *  to a Fermi-Dirac spectrum at the sample's comoving temperature w, splined as ln g, with
 *  f floored at 1e-30 of the sample's largest. g is 1 for a thermal spectrum at w and slowly
 *  varying for a distorted one (FortEPiaNO interpolates its diagonal entries over a
 *  Fermi-Dirac spectrum for the same reason). Outside the grid ln g is held at its end
 *  value, so the tail stays exponential at the temperature w/a.
 *
 *  WHY ln g, FLOORED RELATIVELY. Early after a low reheating the spectrum is far colder than
 *  w at large y, or zero there: at T_RH = 1 MeV and 12.7 MeV, w = 0.04, and g runs over
 *  hundreds of decades across the grid. A spline of g then rings and returned f = -3e110
 *  between nodes, and the network failed [M]. ln g keeps f positive. Floored at 1e-300
 *  absolutely, an f that is exactly 0 makes a kink of hundreds of e-folds and the spline
 *  of ln g rings worse; floored at 1e-30 of the largest the kink is mild. Leaving every
 *  other node out of fortepiano-opt's output (benchmarks/low_reheating/scripts/
 *  interp_test2.py), the error in y^2 f above T = 8.6 MeV is at most 0.16 of its largest
 *  this way, against 7 to 1e7 for the spline of g; below 1.5 MeV it is 6e-6 with 100 nodes
 *  (spline of g 6e-6, a monotone Steffen cubic of ln g 2e-4). A thermal spectrum at w is
 *  exact (ln g = 0).
 *
 *  WHY w IS THE SAMPLE'S AND NOT 1. At the start of the network after a low reheating
 *  (T_RH = 3 MeV, T_gamma = 5-9 MeV) the neutrinos are still being produced at about a
 *  quarter of the comoving temperature 1/a. Against e^y + 1 the ratio then falls by
 *  orders of magnitude across the grid, and a spline of it through every other node of
 *  FortEPiaNO's 30 misses the others by 4.5% of the largest y^2 f; against FortEPiaNO's
 *  own w it misses them by 1e-3 [M, benchmarks/low_reheating/scripts/interp_test.py].
 *  An interpolation of ln(1/f - 1), which fortepiano-opt uses inside its collision
 *  terms, fails there outright: f is exactly 0 at the last nodes.
 *
 *  Past the last sample the stage free-streams: z, a^4 rho and the comoving spectrum
 *  are frozen. That is exact once the pairs are gone, and whether they are is the
 *  caller's to check (the network does). Before the first sample there is nothing to
 *  say, and asking is an error. */
class BbnNeutrinoStage {
 public:
  explicit BbnNeutrinoStage(BbnStageSamples samples);

  int Samples() const {
    return static_cast<int>(s_.ln_a.size());
  }
  double LnA(int i) const {
    return s_.ln_a[i];
  }
  const BbnStageSamples& samples() const {
    return s_;
  }

  /** The whole thermal history at ln_a, from one search: what the network asks
   *  for at every right-hand side. */
  BbnStageState At(double ln_a) const;

  double Z(double ln_a) const;      /**< a T_gamma */
  double TGamma(double ln_a) const; /**< MeV */
  double RhoRad(double ln_a) const; /**< MeV^4, everything that sets H except the baryons */
  double RhoNu(double ln_a) const;  /**< MeV^4, the three flavours */

  /** The ln a at which the photons have T_gamma (MeV). T_gamma falls strictly, so
   *  this is unique; at the first sample's temperature it is that sample exactly. */
  double LnAAt(double T_gamma_mev) const;

  /** f_nue of sample `sample`'s comoving spectrum, at the neutrino energy E (MeV) when
   *  the scale factor is ln_a, i.e. at y = a E. ln_a is the sample's own, or later for
   *  the frozen continuation of the last sample. */
  double Occupation(int sample, double ln_a, double energy_mev) const;

  /** The same, with the first two derivatives of f_nue in the energy (1/MeV and
   *  1/MeV^2) from the spline of ln g. The finite-nucleon-mass corrections of the weak
   *  rates need them (bbn_weak.h). Outside the momentum grid, where ln g is held, they
   *  are those of the Fermi-Dirac spectrum at w. */
  double Occupation(int sample, double ln_a, double energy_mev, double* d1, double* d2) const;

  /** The temperature (MeV) of the exponential tail of sample `sample`'s spectrum at
   *  ln_a: w/a. The weak rates integrate the neutrino energy to 60 times it. */
  double TailTemperature(int sample, double ln_a) const {
    return s_.w[sample] * std::exp(-ln_a);
  }

 private:
  /** z, a^4 rho_rad and a^4 rho_nu at ln_a, frozen past the last sample. */
  void Comoving(double ln_a, double* z, double* rho_rad, double* rho_nu) const;

  BbnStageSamples s_;
  int n_y_ = 0;
  std::vector<double> history_;    /**< [3 i + c]: z, a^4 rho_rad, a^4 rho_nu */
  std::vector<double> history_dd_; /**< their spline second derivatives in ln a */
  std::vector<double> log_ratio_;  /**< ln g(y_j), g = f (e^{y_j/w_i} + 1), sample i, [i n_y + j] */
  std::vector<double> log_ratio_dd_; /**< its spline second derivatives in y */
};
