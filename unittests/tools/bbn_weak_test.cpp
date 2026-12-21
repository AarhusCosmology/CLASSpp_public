/** The n <-> p weak rates.
 *
 *  Two properties pin these down almost completely, and both are exact rather
 *  than approximate, which makes them strong tests:
 *
 *    - as T -> 0 every occupation vanishes, only the decay channel survives, and
 *      the rate must equal 1/tau_n by construction;
 *    - at a COMMON temperature the three channel pairs each carry a factor
 *      exp(-Delta m / T) between them, so the total ratio is exactly that,
 *      independent of the phase-space integrals, the Coulomb factor, or the
 *      quadrature.
 *
 *  The second is what catches a swapped blocking factor or a channel integrated
 *  over the wrong range: those change the integrals but would have to conspire
 *  across all three pairs to preserve the ratio. It is exact for the Born rates with
 *  the Coulomb factor and with the radiative correction; the finite-nucleon-mass
 *  corrections turn the ratio into (m_n/m_p)^{3/2} exp(-Delta m / T) to first order
 *  in 1/m_N.
 *
 *  Neither property says anything about the size of a correction, so the rates are
 *  also compared with an independent implementation (test_reference_rates).
 */

#include "bbn_weak.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include "bbn_nuclides.h"
#include "bbn_rates.h"

namespace {

bool Close(double a, double b, double rtol) {
  return std::fabs(a - b) <= rtol * std::fabs(b);
}

constexpr double kTauN = 878.4;

/** Born rates with the Coulomb factor only, and each correction on its own. */
constexpr BbnWeakCorrections kBorn{false, false};
constexpr BbnWeakCorrections kRadiativeOnly{true, false};
constexpr BbnWeakCorrections kFiniteMassOnly{false, true};

/** A Fermi-Dirac occupation at T_nu with its derivatives in the energy. */
BbnNeutrinoOccupation FermiDirac(double energy_mev, double T_nu) {
  BbnNeutrinoOccupation o;
  o.f              = 1.0 / (std::exp(energy_mev / T_nu) + 1.0);
  const double f1f = o.f * (1.0 - o.f);
  o.d1             = -f1f / T_nu;
  o.d2             = f1f * (1.0 - 2.0 * o.f) / (T_nu * T_nu);
  return o;
}

/** A distorted spectrum, (1 + 0.05 (x - 3)) times Fermi-Dirac in x = E/T_nu: it adds
 *  neutrinos above the mean energy and removes them below, as heating by the pairs
 *  does, with a kink-free shape. */
BbnNeutrinoOccupation Distorted(double energy_mev, double T_nu) {
  const BbnNeutrinoOccupation fd = FermiDirac(energy_mev, T_nu);
  const double g                 = 1.0 + 0.05 * (energy_mev / T_nu - 3.0);
  const double g1                = 0.05 / T_nu;
  BbnNeutrinoOccupation o;
  o.f  = g * fd.f;
  o.d1 = g1 * fd.f + g * fd.d1;
  o.d2 = 2.0 * g1 * fd.d1 + g * fd.d2;
  return o;
}

void test_free_decay_normalization() {
  /* Cold enough that every occupation has underflowed away. */
  for (const BbnWeakCorrections& c : {kBorn, kRadiativeOnly}) {
    const BbnWeakRates weak(kTauN, 1.0, 256, c);
    double np = 0.0;
    double pn = 0.0;
    weak.Rates(MeVFromT9(1.0e-4), MeVFromT9(1.0e-4), &np, &pn);
    assert(Close(np, 1.0 / kTauN, 1.0e-10));
    assert(pn < 1.0e-30 * np);
  }

  /* With the finite-nucleon-mass corrections the neutrons move, and a moving neutron
     lives longer: the rate is 1/tau_n times <1/gamma> = 1 - 3T/(2 m_n). The nine terms
     of the expansion have to add up to that. They do to 1.4% of it, and to 4.0% with
     the radiative correction [M]: the Coulomb and radiative factors are evaluated at
     the electron's energy in the plasma frame, which is an error of order alpha T/m_N.
     The limit itself is reached linearly in T. */
  for (const BbnWeakCorrections& c : {kFiniteMassOnly, BbnWeakCorrections{}}) {
    const BbnWeakRates weak(kTauN, 1.0, 256, c);
    double np = 0.0;
    double pn = 0.0;
    weak.Rates(MeVFromT9(1.0e-7), MeVFromT9(1.0e-7), &np, &pn);
    assert(Close(np, 1.0 / kTauN, 1.0e-10));
    for (double T9 : {1.0e-2, 1.0e-4}) {
      const double T = MeVFromT9(T9);
      weak.Rates(T, T, &np, &pn);
      const double dilation = 1.5 * T / NuclearMassMeV(kNuclides[kNucN]);
      assert(Close(1.0 - np * kTauN, dilation, 0.05));
      assert(pn < 1.0e-30 * np);
    }
  }
}

/* Detailed balance at a common temperature. Exact, and independent of every
   detail of the phase-space integrals, for the Born rates with or without the
   radiative correction: that one multiplies a reaction and its reverse alike. */
void test_detailed_balance_at_common_temperature() {
  for (const BbnWeakCorrections& c : {kBorn, kRadiativeOnly}) {
    const BbnWeakRates weak(kTauN, 1.0, 256, c);
    for (double T9 : {100.0, 30.0, 10.0, 3.0, 1.0, 0.3, 0.1}) {
      const double T = MeVFromT9(T9);
      double np      = 0.0;
      double pn      = 0.0;
      weak.Rates(T, T, &np, &pn);
      assert(Close(pn / np, std::exp(-kDeltaMnpMeV / T), 1.0e-12));
    }
  }
}

/* With the finite-nucleon-mass corrections the equilibrium ratio is that of two
   non-relativistic gases, (m_n/m_p)^{3/2} exp(-Delta m / T), to first order in 1/m_N.
   The corrections are of order (E, T)/m_N themselves, a per cent at T9 = 100, so what
   is left is of second order: this checks that the first order is complete, which a
   wrong sign or a missing term in the expansion would break at the 1e-3 level. */
void test_detailed_balance_with_finite_nucleon_mass() {
  const double mass_factor =
      std::pow(NuclearMassMeV(kNuclides[kNucN]) / NuclearMassMeV(kNuclides[kNucP]), 1.5);
  for (const BbnWeakCorrections& c : {kFiniteMassOnly, BbnWeakCorrections{}}) {
    const BbnWeakRates weak(kTauN, 1.0, 256, c);
    for (double T9 : {100.0, 30.0, 10.0, 3.0, 1.0, 0.3, 0.1}) {
      const double T = MeVFromT9(T9);
      double np      = 0.0;
      double pn      = 0.0;
      weak.Rates(T, T, &np, &pn);
      const double ratio = pn / np / (mass_factor * std::exp(-kDeltaMnpMeV / T));
      std::printf("  finite mass: T9 = %6.1f  detailed balance off by %.3e\n", T9, ratio - 1.0);
      const double x = T / NuclearMassMeV(kNuclides[kNucP]);
      assert(std::fabs(ratio - 1.0) < 50.0 * x * x + 2.0e-5);
    }
  }
}

/* The two temperatures must be genuinely separate. After e+- annihilation the
   neutrinos are colder than the photons, and conflating them is a silent bug
   that leaves every single-temperature test above still passing. */
void test_two_temperatures_are_distinct() {
  const BbnWeakRates weak(kTauN);
  const double T    = MeVFromT9(3.0);
  const double T_nu = T / 1.40102; /* post-annihilation ratio */

  double same_np  = 0.0;
  double same_pn  = 0.0;
  double split_np = 0.0;
  double split_pn = 0.0;
  weak.Rates(T, T, &same_np, &same_pn);
  weak.Rates(T, T_nu, &split_np, &split_pn);

  assert(!Close(split_np, same_np, 1.0e-3));
  /* Colder neutrinos mean fewer of them to capture, so both directions slow. */
  assert(split_np < same_np);
  assert(split_pn < same_pn);
  /* And with two temperatures the exact exp(-dm/T) relation no longer holds. */
  assert(!Close(split_pn / split_np, std::exp(-kDeltaMnpMeV / T), 1.0e-3));
}

/* Far above the mass difference the two directions equalise. Asserted as a
   monotone approach rather than a fixed tolerance: at T9 = 300 the ratio is
   still exp(-1.293/25.9) = 0.951, so a "within 1%" bound there would be simply
   wrong rather than demanding. */
void test_high_temperature_limit() {
  /* Born: the expansion in T/m_N of the finite-mass corrections does not reach T9 = 3000. */
  const BbnWeakRates weak(kTauN, 1.0, 256, kBorn);
  double previous = 0.0;
  for (double T9 : {30.0, 100.0, 300.0, 1000.0, 3000.0}) {
    const double T = MeVFromT9(T9);
    double np      = 0.0;
    double pn      = 0.0;
    weak.Rates(T, T, &np, &pn);
    const double ratio = pn / np;
    assert(ratio > previous); /* monotonically rising towards 1 */
    assert(ratio < 1.0);      /* and never crossing it: p -> n stays the uphill way */
    previous = ratio;
  }
  assert(previous > 0.995);
}

/* Freeze-out happens where the rates cross H ~ 1 s^-1, around T9 ~ 10. This is a
   coarse check that the overall scale is right, not just the ratios: a rate
   wrong by a large factor would move freeze-out and hence Y_p, while leaving
   every ratio test above intact. */
void test_rate_scale_at_freeze_out() {
  const BbnWeakRates weak(kTauN);
  double np = 0.0;
  double pn = 0.0;
  weak.Rates(MeVFromT9(10.0), MeVFromT9(10.0), &np, &pn);
  assert(np > 0.1 && np < 10.0);
}

/* Convergence is algebraic here, not spectral -- see the note on the constructor.
   The bound is the measured 256-node figure, and the 64-node control below shows
   it is a real constraint rather than one any node count would meet. */
void test_quadrature_is_converged() {
  const BbnWeakRates coarse(kTauN, 1.0, 256);
  const BbnWeakRates fine(kTauN, 1.0, 2048);
  for (double T9 : {300.0, 100.0, 30.0, 10.0, 3.0, 1.0, 0.3, 0.1}) {
    const double T = MeVFromT9(T9);
    double cn      = 0.0;
    double cp      = 0.0;
    double fn      = 0.0;
    double fp      = 0.0;
    coarse.Rates(T, T, &cn, &cp);
    fine.Rates(T, T, &fn, &fp);
    /* 9e-10 at worst [M], at T9 = 3. */
    assert(Close(cn, fn, 5.0e-9));
    assert(Close(cp, fp, 5.0e-9));
  }

  const BbnWeakRates too_coarse(kTauN, 1.0, 64);
  const double T = MeVFromT9(3.0);
  double a       = 0.0;
  double b       = 0.0;
  double c       = 0.0;
  double d       = 0.0;
  too_coarse.Rates(T, T, &a, &b);
  fine.Rates(T, T, &c, &d);
  /* 9e-8 [M]. */
  assert(!Close(a, c, 2.0e-8));
}

/** The splined table, checked directly against the integrals it replaces along a
 *  representative trajectory (T_nu falling from T_gamma to the post-annihilation
 *  ratio). Checked at points BETWEEN the nodes, which is the only place a spline
 *  can be wrong. */
void test_weak_table_reproduces_the_integrals() {
  const BbnWeakRates exact(kTauN);
  const double T9_initial = 100.0;
  const double tau_end    = std::log(T9_initial / 0.01);
  const int nodes         = 512;

  std::vector<double> tau(nodes);
  std::vector<double> T_gamma(nodes);
  std::vector<double> T_nu(nodes);
  for (int i = 0; i < nodes; ++i) {
    tau[i]     = tau_end * i / (nodes - 1.0);
    T_gamma[i] = MeVFromT9(T9_initial * std::exp(-tau[i]));
    /* A stand-in for the real trajectory: T_nu/T_gamma slides from 1 to
       (4/11)^(1/3) across the annihilation, which is the behaviour the table has
       to follow. Its exact shape does not matter to this test. */
    const double x = 1.0 / (1.0 + std::exp((tau[i] - 4.5) * 2.0));
    T_nu[i]        = T_gamma[i] * (x + (1.0 - x) / 1.40102);
  }
  const BbnWeakTable table(exact, tau, T_gamma, T_nu);

  double worst_np = 0.0;
  for (int i = 0; i + 1 < nodes; ++i) {
    const double mid   = 0.5 * (tau[i] + tau[i + 1]);
    const double T     = MeVFromT9(T9_initial * std::exp(-mid));
    const double frac  = 1.0 / (1.0 + std::exp((mid - 4.5) * 2.0));
    const double T_nu_ = T * (frac + (1.0 - frac) / 1.40102);

    double enp = 0.0;
    double epn = 0.0;
    double tnp = 0.0;
    double tpn = 0.0;
    exact.Rates(T, T_nu_, &enp, &epn);
    table.Rates(mid, &tnp, &tpn);
    worst_np = std::max(worst_np, std::fabs(tnp / enp - 1.0));
  }
  assert(worst_np < 1.0e-6);

  /* Outside the tabulated range the endpoints are held rather than extrapolated;
     the evolver can ask marginally past tau_end on its final step. */
  double a = 0.0;
  double b = 0.0;
  double c = 0.0;
  double d = 0.0;
  table.Rates(tau_end, &a, &b);
  table.Rates(tau_end + 1.0, &c, &d);
  assert(Close(a, c, 1.0e-12) && Close(b, d, 1.0e-12));
}

/** The table on a non-uniform grid, which is what a stage sampled by another code
 *  gives (FortEPiaNO samples in ln x, the decoupling in ln T_gamma). The grid here
 *  stretches by a factor 20 from one end to the other; the check is again between the
 *  nodes, against the integrals. */
void test_weak_table_on_a_non_uniform_grid() {
  const BbnWeakRates exact(kTauN);
  const double T9_initial = 100.0;
  const double tau_end    = std::log(T9_initial / 0.01);
  const int nodes         = 512;

  const auto T_nu_of = [](double tau, double T) {
    const double x = 1.0 / (1.0 + std::exp((tau - 4.5) * 2.0));
    return T * (x + (1.0 - x) / 1.40102);
  };
  std::vector<double> tau(nodes);
  std::vector<double> np(nodes);
  std::vector<double> pn(nodes);
  for (int i = 0; i < nodes; ++i) {
    const double u = i / (nodes - 1.0);
    tau[i]         = tau_end * (0.05 * u + 0.95 * u * u * u);
    const double T = MeVFromT9(T9_initial * std::exp(-tau[i]));
    exact.Rates(T, T_nu_of(tau[i], T), &np[i], &pn[i]);
  }
  tau.back() = tau_end;
  const BbnWeakTable table(tau, np, pn);

  double worst = 0.0;
  for (int i = 0; i + 1 < nodes; ++i) {
    const double mid = 0.5 * (tau[i] + tau[i + 1]);
    const double T   = MeVFromT9(T9_initial * std::exp(-mid));
    double enp       = 0.0;
    double epn       = 0.0;
    double tnp       = 0.0;
    double tpn       = 0.0;
    exact.Rates(T, T_nu_of(mid, T), &enp, &epn);
    table.Rates(mid, &tnp, &tpn);
    worst = std::max(worst, std::fabs(tnp / enp - 1.0));
  }
  assert(worst < 1.0e-6);
}

/** A varying electron mass (the H0 World Cup's varying-m_e model).
 *
 *  Detailed balance must survive it exactly, since Q = m_n - m_p is untouched. The
 *  free decay is normalised to tau_n at the LABORATORY mass, so it reproduces 1/tau_n
 *  only there: a lighter electron leaves more phase space and the neutron decays
 *  faster, a heavier one slower. */
void test_varying_electron_mass() {
  /* Cold enough for the neutrons to be at rest as well (test_free_decay_normalization). */
  const double cold = MeVFromT9(1.0e-7);
  double lab_np     = 0.0;
  double lab_pn     = 0.0;
  BbnWeakRates(kTauN, 1.0).Rates(cold, cold, &lab_np, &lab_pn);
  assert(Close(lab_np, 1.0 / kTauN, 1.0e-10));

  double light_np = 0.0;
  double heavy_np = 0.0;
  double unused   = 0.0;
  BbnWeakRates(kTauN, 0.8).Rates(cold, cold, &light_np, &unused);
  BbnWeakRates(kTauN, 1.2).Rates(cold, cold, &heavy_np, &unused);
  assert(light_np > 1.05 * lab_np);
  assert(heavy_np < 0.95 * lab_np);

  for (double ratio : {0.8, 1.2}) {
    const BbnWeakRates weak(kTauN, ratio, 256, kRadiativeOnly);
    for (double T9 : {30.0, 3.0, 0.3}) {
      const double T = MeVFromT9(T9);
      double np      = 0.0;
      double pn      = 0.0;
      weak.Rates(T, T, &np, &pn);
      assert(Close(pn / np, std::exp(-kDeltaMnpMeV / T), 1.0e-12));
    }
  }

  /* At m_e >= Q the neutron is stable, and there is nothing to normalise. */
  for (double bad_ratio : {0.0, -1.0, kDeltaMnpMeV / kElectronMassMeV, 3.0}) {
    bool threw = false;
    try {
      BbnWeakRates bad(kTauN, bad_ratio);
    }
    catch (const std::exception&) {
      threw = true;
    }
    assert(threw);
  }
}

/** Nonsense construction arguments must abort, not produce plausible numbers.
 *
 *  A non-positive lifetime divides into the normalization and would hand back
 *  rates of the WRONG SIGN -- which propagates into an n/p ratio and a Y_p that
 *  look like results. A negative node count reaches std::vector as an enormous
 *  size_t. Neither is caught by any other test here, because every other test
 *  constructs the object correctly. */
void test_construction_guards() {
  for (double bad_tau : {0.0, -1.0, -878.4}) {
    bool threw = false;
    try {
      BbnWeakRates bad(bad_tau);
    }
    catch (const std::exception&) {
      threw = true;
    }
    assert(threw);
  }

  for (int bad_nodes : {-16, 0, 1, 7}) {
    bool threw = false;
    try {
      BbnWeakRates bad(kTauN, 1.0, bad_nodes);
    }
    catch (const std::exception&) {
      threw = true;
    }
    assert(threw);
  }

  /* The smallest accepted node count must still construct. */
  BbnWeakRates minimal(kTauN, 1.0, 8);
  double np = 0.0;
  double pn = 0.0;
  minimal.Rates(MeVFromT9(1.0), MeVFromT9(1.0), &np, &pn);
  assert(np > 0.0 && pn > 0.0);
}

/** The rates for a neutrino spectrum given as an occupation in energy, which is how
 *  a momentum-resolved neutrino stage hands it over
 *  (docs/superpowers/specs/2026-12-17-bbn-neutrino-stage-design.md).
 *
 *  A Fermi-Dirac occupation passed that way must give the temperature path's rates
 *  to rounding: the same quadrature, the same energies. What this catches is a unit
 *  slip at the seam -- the integrals run in units of m_e, the occupation takes MeV --
 *  or an occupation read at the electron's energy instead of the neutrino's. */
void test_occupation_matches_temperature_path() {
  for (double ratio : {1.0, 0.9}) {
    const BbnWeakRates weak(kTauN, ratio);
    for (double T9 : {100.0, 10.0, 3.0, 1.0, 0.3}) {
      const double T = MeVFromT9(T9);
      for (double T_nu : {T, T / 1.40102}) {
        double np = 0.0;
        double pn = 0.0;
        weak.Rates(T, T_nu, &np, &pn);

        double onp = 0.0;
        double opn = 0.0;
        weak.Rates(
            T,
            [T_nu](double energy_mev) { return FermiDirac(energy_mev, T_nu); },
            T_nu,
            &onp,
            &opn);
        /* 1e-11, not rounding: the derivatives are formed from exp(E/T_nu) here and
           from exp(-E/T_nu) inside, and the finite-mass terms cancel among themselves. */
        assert(Close(onp, np, 1.0e-11));
        assert(Close(opn, pn, 1.0e-11));
      }
    }
  }
}

/** A distorted spectrum must be integrated as accurately as a thermal one: the
 *  256-node rule has to resolve it in every channel it enters. */
void test_distorted_spectrum_is_converged() {
  const BbnWeakRates coarse(kTauN, 1.0, 256);
  const BbnWeakRates fine(kTauN, 1.0, 2048);
  for (double T9 : {100.0, 10.0, 3.0, 1.0, 0.3}) {
    const double T    = MeVFromT9(T9);
    const double T_nu = T / 1.2;
    const auto f      = [T_nu](double energy_mev) { return Distorted(energy_mev, T_nu); };
    double cn         = 0.0;
    double cp         = 0.0;
    double fn         = 0.0;
    double fp         = 0.0;
    coarse.Rates(T, f, T_nu, &cn, &cp);
    fine.Rates(T, f, T_nu, &fn, &fp);
    assert(Close(cn, fn, 1.0e-7));
    assert(Close(cp, fp, 1.0e-7));

    /* And the distortion must reach the rates: it is not a no-op at the seam. p -> n
       is the direction to watch. It needs a neutrino or a hot electron at every
       temperature and moves by 2-50% here [M], while n -> p turns into the free decay
       below T9 ~ 1, where the occupation hardly matters (6e-6 at T9 = 0.3). */
    double tn = 0.0;
    double tp = 0.0;
    coarse.Rates(T, T_nu, &tn, &tp);
    assert(!Close(cp, tp, 1.0e-2));
  }
}

/** The rates against an independent implementation, for each correction on its own and
 *  for both together, and for a distorted spectrum.
 *
 *  The reference is scripts/bbn_weak_reference.py, which writes the rows below: the
 *  rates as PRIMAT and PRyMordial write them, one integral over the electron momentum
 *  for each direction with signed energies, in numpy with scipy's dilogarithm. With
 *  PRyMordial's constants the same integrands reproduce PRyMordial's own rates
 *  (docs/superpowers/specs/2026-12-21-bbn-weak-rate-corrections-design.md). Rates in
 *  units of 1/tau_n at T_nu = T_gamma / 1.2. The agreement is 7e-10 or better [M].
 *
 *  This is the test that knows the positron channels carry no Coulomb factor: with the
 *  repulsive factor they had until 21 December 2026 the Born rows fail by 1e-2. */
void test_reference_rates() {
  struct Reference {
    BbnWeakCorrections corrections;
    double T9      = 0.0;
    bool distorted = false;
    double np      = 0.0;
    double pn      = 0.0;
  };
  const Reference rows[] = {
      {kBorn, 30.0, false, 8.0983236650e+04, 4.8287048848e+04},
      {kBorn, 10.0, false, 5.0952819780e+02, 1.0654390551e+02},
      {kBorn, 3.0, false, 3.7278396139e+00, 2.2291259273e-02},
      {kBorn, 1.0, false, 1.0160104520e+00, 1.1915803949e-07},
      {kRadiativeOnly, 30.0, false, 8.0092029976e+04, 4.7659084796e+04},
      {kRadiativeOnly, 10.0, false, 5.0704121590e+02, 1.0559218292e+02},
      {kRadiativeOnly, 3.0, false, 3.7228932299e+00, 2.2133600324e-02},
      {kRadiativeOnly, 1.0, false, 1.0158218933e+00, 1.1889873502e-07},
      {kFiniteMassOnly, 30.0, false, 7.6880740603e+04, 4.8638907705e+04},
      {kFiniteMassOnly, 10.0, false, 5.0135890533e+02, 1.0714176619e+02},
      {kFiniteMassOnly, 3.0, false, 3.7158151423e+00, 2.2402892185e-02},
      {kFiniteMassOnly, 1.0, false, 1.0159092640e+00, 1.1948280894e-07},
      {{}, 30.0, false, 7.6033157283e+04, 4.8001520227e+04},
      {{}, 30.0, true, 7.8333454736e+04, 4.9437056921e+04},
      {{}, 10.0, false, 4.9888636570e+02, 1.0617832539e+02},
      {{}, 10.0, true, 5.1079766138e+02, 1.1032310149e+02},
      {{}, 3.0, false, 3.7107351665e+00, 2.2243954486e-02},
      {{}, 3.0, true, 3.7713699190e+00, 2.2805079846e-02},
      {{}, 1.0, false, 1.0157158216e+00, 1.1922190809e-07},
      {{}, 1.0, true, 1.0164660650e+00, 1.3436867893e-07},
  };
  double worst = 0.0;
  for (const Reference& row : rows) {
    const BbnWeakRates weak(kTauN, 1.0, 256, row.corrections);
    const double T    = MeVFromT9(row.T9);
    const double T_nu = T / 1.2;
    double np         = 0.0;
    double pn         = 0.0;
    if (row.distorted) {
      weak.Rates(
          T,
          [T_nu](double energy_mev) { return Distorted(energy_mev, T_nu); },
          T_nu,
          &np,
          &pn);
    }
    else {
      weak.Rates(T, T_nu, &np, &pn);
    }
    const double off_np = np * kTauN / row.np - 1.0;
    const double off_pn = pn * kTauN / row.pn - 1.0;
    std::printf("  reference: rad %d fm %d T9 = %4.1f %s  n->p off by %+.2e  p->n by %+.2e\n",
                static_cast<int>(row.corrections.radiative),
                static_cast<int>(row.corrections.finite_mass),
                row.T9,
                row.distorted ? "distorted" : "thermal  ",
                off_np,
                off_pn);
    worst = std::max({worst, std::fabs(off_np), std::fabs(off_pn)});
  }
  assert(worst < 1.0e-8);
}

}  // namespace

int main() {
  test_free_decay_normalization();
  test_detailed_balance_at_common_temperature();
  test_detailed_balance_with_finite_nucleon_mass();
  test_two_temperatures_are_distinct();
  test_high_temperature_limit();
  test_rate_scale_at_freeze_out();
  test_quadrature_is_converged();
  test_weak_table_reproduces_the_integrals();
  test_weak_table_on_a_non_uniform_grid();
  test_construction_guards();
  test_varying_electron_mass();
  test_occupation_matches_temperature_path();
  test_distorted_spectrum_is_converged();
  test_reference_rates();
  std::printf("bbn weak-rate tests passed\n");
  return 0;
}
