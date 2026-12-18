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
 *  across all three pairs to preserve the ratio.
 */

#include "bbn_weak.h"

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

void test_free_decay_normalization() {
  const BbnWeakRates weak(kTauN);
  double np = 0.0;
  double pn = 0.0;
  /* Cold enough that every occupation has underflowed away. */
  weak.Rates(MeVFromT9(1.0e-4), MeVFromT9(1.0e-4), &np, &pn);
  assert(Close(np, 1.0 / kTauN, 1.0e-10));
  assert(pn < 1.0e-30 * np);

  /* The normalization must track tau_n linearly. */
  const BbnWeakRates slow(2.0 * kTauN);
  double np2 = 0.0;
  double pn2 = 0.0;
  slow.Rates(MeVFromT9(1.0e-4), MeVFromT9(1.0e-4), &np2, &pn2);
  assert(Close(np2, 0.5 * np, 1.0e-10));
}

/* Detailed balance at a common temperature. Exact, and independent of every
   detail of the phase-space integrals. */
void test_detailed_balance_at_common_temperature() {
  const BbnWeakRates weak(kTauN);
  for (double T9 : {100.0, 30.0, 10.0, 3.0, 1.0, 0.3, 0.1}) {
    const double T = MeVFromT9(T9);
    double np      = 0.0;
    double pn      = 0.0;
    weak.Rates(T, T, &np, &pn);
    assert(Close(pn / np, std::exp(-kDeltaMnpMeV / T), 1.0e-12));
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
  const BbnWeakRates weak(kTauN);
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
    assert(Close(cn, fn, 1.0e-7));
    assert(Close(cp, fp, 1.0e-7));
  }

  const BbnWeakRates too_coarse(kTauN, 1.0, 64);
  const double T = MeVFromT9(3.0);
  double a       = 0.0;
  double b       = 0.0;
  double c       = 0.0;
  double d       = 0.0;
  too_coarse.Rates(T, T, &a, &b);
  fine.Rates(T, T, &c, &d);
  assert(!Close(a, c, 1.0e-7));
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
  const double cold = MeVFromT9(1.0e-4);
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
    const BbnWeakRates weak(kTauN, ratio);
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
            [T_nu](double energy_mev) { return 1.0 / (std::exp(energy_mev / T_nu) + 1.0); },
            T_nu,
            &onp,
            &opn);
        assert(Close(onp, np, 1.0e-12));
        assert(Close(opn, pn, 1.0e-12));
      }
    }
  }
}

/** A distorted spectrum must be integrated as accurately as a thermal one. The
 *  distortion adds neutrinos above the mean energy and removes them below, as heating
 *  by the pairs does, with a kink-free shape that the 256-node rule has to resolve
 *  in every channel it enters. */
void test_distorted_spectrum_is_converged() {
  const BbnWeakRates coarse(kTauN, 1.0, 256);
  const BbnWeakRates fine(kTauN, 1.0, 2048);
  for (double T9 : {100.0, 10.0, 3.0, 1.0, 0.3}) {
    const double T    = MeVFromT9(T9);
    const double T_nu = T / 1.2;
    const auto f      = [T_nu](double energy_mev) {
      const double x = energy_mev / T_nu;
      return (1.0 + 0.05 * (x - 3.0)) / (std::exp(x) + 1.0);
    };
    double cn = 0.0;
    double cp = 0.0;
    double fn = 0.0;
    double fp = 0.0;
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

}  // namespace

int main() {
  test_free_decay_normalization();
  test_detailed_balance_at_common_temperature();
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
  std::printf("bbn weak-rate tests passed\n");
  return 0;
}
