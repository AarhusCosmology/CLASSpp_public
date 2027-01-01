#pragma once

/** @file bbn_weak.h Two-temperature n <-> p weak rates, normalized to the neutron lifetime.
 *
 *  Design: docs/superpowers/specs/2026-09-06-bbn-nuclear-network-design.md section 5,
 *  and docs/superpowers/specs/2026-12-21-bbn-weak-rate-corrections-design.md for the
 *  radiative and finite-nucleon-mass corrections.
 *
 *  These rates, not the nuclear network, are what set Y_p: essentially every
 *  neutron that survives to the deuterium bottleneck ends up in He4, so Y_p is
 *  fixed by the n/p ratio at weak freeze-out. The reaction rates in bbn_rates.h
 *  matter far more for D/H than for Y_p.
 *
 *  Three channels run in each direction, and they are NOT at a common
 *  temperature: the electrons and positrons follow T_gamma while the neutrinos,
 *  decoupled, follow T_nu. Conflating the two is a classic and well-hidden bug,
 *  so both are explicit arguments everywhere in this interface.
 *
 *  What is included: Born phase space, Pauli blocking in every final state, the
 *  Coulomb (Fermi function) correction on the channels where the electron and the
 *  proton are on the same side of the reaction, the zero-temperature radiative
 *  correction, the finite-nucleon-mass corrections (recoil, weak magnetism and the
 *  thermal motion of the nucleons), and normalization to the measured neutron
 *  lifetime, which absorbs G_F, V_ud and the constant factors of the radiative
 *  correction. The last two follow Pitrou, Coc, Uzan and Vangioni, Phys. Rep. 754
 *  (2018) 1 (arXiv:1801.08023), sections III.E and III.G, and both can be switched off
 *  (BbnWeakCorrections).
 *
 *  What is NOT included: the finite-temperature radiative corrections (their
 *  section III.F; -1e-5 in Y_p), the relativistic form of the Fermi function (+3e-5),
 *  and any neutrino chemical potential.
 */

#include <functional>
#include <ranges>
#include <vector>

class BbnWeakTable;

/** The electron-neutrino occupation at one energy, with its first two derivatives
 *  in the energy. The finite-nucleon-mass corrections need the derivatives: the
 *  recoil of the nucleon shifts the neutrino's energy, and its thermal motion
 *  smears it. */
struct BbnNeutrinoOccupation {
  double f  = 0.; /**< occupation */
  double d1 = 0.; /**< df/dE, 1/MeV */
  double d2 = 0.; /**< d^2f/dE^2, 1/MeV^2 */
};

/** The electron-neutrino occupation as a function of the neutrino energy in MeV,
 *  for neutrinos and antineutrinos alike (no chemical potential). */
using NeutrinoOccupation = std::function<BbnNeutrinoOccupation(double energy_mev)>;

/** The corrections to the Born rates beyond the Coulomb factor. Both are on in the
 *  network; the switches are there to measure what each is worth and for the exact
 *  identities of the Born rates, which the tests check. */
struct BbnWeakCorrections {
  /** The zero-temperature radiative correction: Sirlin's function of the electron
   *  and neutrino energies. The factors that resum its leading logarithms
   *  (Czarnecki, Marciano and Sirlin 2004) are constants, which the normalization to
   *  tau_n removes. It multiplies a reaction and its reverse alike, so detailed
   *  balance at a common temperature survives it exactly. */
  bool radiative = true;
  /** The corrections of first order in (E, T)/m_N: recoil, weak magnetism and the
   *  thermal motion of the nucleons. With them the equilibrium ratio is
   *  (m_n/m_p)^{3/2} exp(-Q/T) to that order, not exp(-Q/T). */
  bool finite_mass = true;
};

class BbnWeakRates {
 public:
  /** @param tau_n_seconds        free neutron lifetime; the single normalization input
   *  @param electron_mass_ratio  m_e during BBN over the laboratory value
   *  @param nodes                Gauss-Legendre nodes per channel integral
   *  @param corrections          which corrections beyond Born and Coulomb to include
   *
   *  The integrals are in units of m_e, so at m_e = r m_e,lab the rate is
   *  K r^5 I(Q/m_e, m_N/m_e, m_e/T, m_e/T_nu): the phase space scales as m_e^5, while
   *  the normalisation K = 1/(tau_n I_decay(Q/m_e,lab, m_N/m_e,lab)) stays at the
   *  laboratory mass, because tau_n is measured today. Q = m_n - m_p and the nucleon
   *  masses do not change. I_decay carries the same corrections as the rates.
   *
   *  These integrals converge algebraically rather than spectrally, because
   *  beta = sqrt(eps^2 - 1) puts a square-root branch point exactly at the
   *  eps = 1 endpoint of four of the six channels. Measured worst-case relative
   *  error against a 2048-node reference, over T9 in [0.1, 300]: 1.5e-5 at 64
   *  nodes, 1.6e-6 at 128, 5.3e-8 at the default 256, 1.4e-8 at 512. The default
   *  propagates to well under 1e-6 in Y_p, far below anything else in the
   *  budget, and the integrals are cheap enough that buying the extra margin
   *  over 128 costs nothing measurable. */
  explicit BbnWeakRates(double tau_n_seconds,
                        double electron_mass_ratio     = 1.0,
                        int nodes                      = 256,
                        BbnWeakCorrections corrections = {});

  /** Total n -> p and p -> n rates in s^-1, summed over all three channels.
   *
   *  @param T_gamma_mev  photon (= electron/positron) temperature
   *  @param T_nu_mev     neutrino temperature */
  void Rates(double T_gamma_mev, double T_nu_mev, double* lambda_np, double* lambda_pn) const;

  /** The same rates for any electron-neutrino spectrum, given as its occupation.
   *  This is how a momentum-resolved neutrino stage enters
   *  (docs/superpowers/specs/2026-12-17-bbn-neutrino-stage-design.md). The
   *  integrals and the quadrature are those of the temperature path. The spectrum
   *  is in every term, the finite-nucleon-mass ones included: after a low reheating
   *  it is far from thermal, and those terms evaluated on a thermal spectrum with
   *  the same energy density overestimate the shift of Y_p by 10% [M, the spec].
   *
   *  @param tail_mev  the temperature of the spectrum's exponential tail. The two
   *                   channels integrated over the neutrino energy run to 60 times
   *                   it, as they run to 60 T_nu for a thermal spectrum; passing T_nu
   *                   with a Fermi-Dirac occupation reproduces that path exactly. */
  void Rates(double T_gamma_mev,
             const NeutrinoOccupation& f_nue,
             double tail_mev,
             double* lambda_np,
             double* lambda_pn) const;

 private:
  double tau_n_;
  double m_e_;                     /**< electron mass during BBN, MeV */
  BbnWeakCorrections corrections_; /**< beyond Born and Coulomb */
  double q_ = 0.;                  /**< Q / m_e at that mass */
  double norm_;           /**< K r^5, s^-1: 1 / (tau_n * vacuum phase-space integral), rescaled */
  std::vector<double> x_; /**< Gauss-Legendre abscissae on [0,1] */
  std::vector<double> w_; /**< Gauss-Legendre weights on [0,1] */

  /** The six channel integrals, with the neutrino occupation f_nu(w) of the energy w
   *  in units of THIS electron mass (a BbnNeutrinoOccupation in those units), out to
   *  `nu_span` (also in m_e) for the two channels integrated over the neutrino
   *  energy. */
  template <typename Occupation>
  void Channels(double T_gamma_mev,
                const Occupation& f_nu,
                double nu_span,
                double* lambda_np,
                double* lambda_pn) const;

  /** Integrate f over [a,b] with the stored rule. */
  template <typename F>
  double Integrate(double a, double b, const F& f) const {
    double sum = 0.0;
    for (const auto& [x, w] : std::views::zip(x_, w_)) {
      sum += w * f(a + (b - a) * x);
    }
    return sum * (b - a);
  }
};

/** The same rates, splined along a known thermal history.
 *
 *  These integrals are ~87% of a right-hand-side evaluation (measured), and the
 *  network solve calls them tens of thousands of times at points of a history it
 *  has already been handed. Precomputing them is the single largest saving available.
 *
 *  The history is the point. The rates depend on the photon temperature AND on the
 *  neutrino spectrum, so they are not a function of T_gamma alone in general. Along
 *  the network's history they are a function of its clock: the network runs on a
 *  neutrino stage (bbn_stage.h) that fixes both, and the table is built at the stage's
 *  own samples (docs/superpowers/specs/2026-12-17-bbn-neutrino-stage-design.md).
 *
 *  The grid only has to increase strictly. A stage computed by another code is
 *  sampled as that code likes, and resampling it would mean interpolating the
 *  spectrum in time.
 *
 *  ln(lambda) is what gets splined, not lambda: lambda_pn falls through seventy
 *  decades over the integration, and no polynomial interpolates that. Values
 *  below kLogFloor are clamped, which puts a kink in the spline in the region
 *  where lambda_pn is ~1e-300 and multiplies an abundance of order unity -- i.e.
 *  where it has been irrelevant for forty decades already.
 */
class BbnWeakTable {
 public:
  /** @param x          strictly increasing grid of the solver's clock
   *  @param lambda_np  n -> p at each node, s^-1
   *  @param lambda_pn  p -> n at each node, s^-1 */
  BbnWeakTable(const std::vector<double>& x,
               const std::vector<double>& lambda_np,
               const std::vector<double>& lambda_pn);

  /** The rates of thermal neutrinos at T_nu along a trajectory, for the tests.
   *
   *  @param exact    rates to sample
   *  @param x        strictly increasing grid
   *  @param T_gamma  photon temperature at each node, MeV
   *  @param T_nu     neutrino temperature at each node, MeV */
  BbnWeakTable(const BbnWeakRates& exact,
               const std::vector<double>& x,
               const std::vector<double>& T_gamma,
               const std::vector<double>& T_nu);

  /** Interpolated rates, s^-1. Outside the tabulated range the endpoints are
   *  held: the evolver can ask marginally past the end on its final step, and
   *  every rate is flat there anyway. */
  void Rates(double x, double* lambda_np, double* lambda_pn) const;

 private:
  /** ln of the smallest representable rate worth carrying. exp() of this is
   *  ~1e-300, so it is zero for every purpose in the network. */
  static constexpr double kLogFloor = -690.0;

  std::vector<double> x_;
  std::vector<double> ln_rates_;  /**< interleaved [ln_np, ln_pn] per node */
  std::vector<double> ln_second_; /**< spline second derivatives, same layout */
};
