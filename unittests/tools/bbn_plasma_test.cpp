/** Plasma sector of the BBN solver: photon + electron-positron thermodynamics.
 *
 *  These checks need no nuclear physics at all, which is the point of testing
 *  them separately: if the expansion rate or the entropy transfer is wrong, it
 *  shows up here rather than as a mysterious offset in Y_p.
 */

#include "bbn_plasma.h"

#include <cassert>
#include <cmath>
#include <cstdio>

#include "bbn_rates.h"
#include "constants.h"

namespace {

bool Close(double a, double b, double rtol) {
  return std::fabs(a - b) <= rtol * std::fabs(b);
}

BbnPlasma Plasma(int nodes, bool qed = false, double electron_mass_mev = kElectronMassMeV) {
  BbnPlasmaOptions options;
  options.nodes             = nodes;
  options.qed               = qed;
  options.electron_mass_mev = electron_mass_mev;
  return BbnPlasma(options);
}

/** The QED part alone: the corrected state minus the free one. */
BbnEmState QedPart(double T, double electron_mass_mev = kElectronMassMeV) {
  const BbnEmState with    = Plasma(128, true, electron_mass_mev).ElectromagneticState(T);
  const BbnEmState without = Plasma(128, false, electron_mass_mev).ElectromagneticState(T);
  return {with.rho - without.rho, with.pressure - without.pressure, with.drho_dT - without.drho_dT};
}

/* Well above the electron mass, e+- are ultra-relativistic and contribute
   7/8 * 4 = 3.5 of g_*, against 2 for photons: rho_em/rho_gamma -> 11/4. */
void test_relativistic_limit() {
  const BbnPlasma plasma;
  const double T      = MeVFromT9(1.0e4); /* ~860 MeV, far above m_e */
  const BbnEmState em = plasma.ElectromagneticState(T);
  assert(Close(em.rho / BbnPlasma::RhoPhoton(T), 11.0 / 4.0, 1.0e-6));
  /* Ultra-relativistic gas: p = rho/3. */
  assert(Close(em.pressure, em.rho / 3.0, 1.0e-6));
  /* rho ~ T^4 implies drho/dT = 4 rho / T. */
  assert(Close(em.drho_dT, 4.0 * em.rho / T, 1.0e-6));
}

/* Far below the electron mass the pairs have annihilated and only photons remain. */
void test_annihilated_limit() {
  const BbnPlasma plasma;
  const double T      = MeVFromT9(0.005);
  const BbnEmState em = plasma.ElectromagneticState(T);
  assert(Close(em.rho, BbnPlasma::RhoPhoton(T), 1.0e-12));
  assert(Close(em.pressure, em.rho / 3.0, 1.0e-12));
  assert(Close(em.drho_dT, 4.0 * em.rho / T, 1.0e-12));
}

/* drho/dT is used by the temperature equation and is easy to get wrong by a
   factor without it showing anywhere else, so check it against a finite
   difference of rho right where the pairs are annihilating. */
void test_heat_capacity_matches_finite_difference() {
  const BbnPlasma plasma;
  for (double T9 : {30.0, 10.0, 6.0, 3.0, 1.0}) {
    const double T       = MeVFromT9(T9);
    const double h       = 1.0e-5 * T;
    const double up      = plasma.ElectromagneticState(T + h).rho;
    const double down    = plasma.ElectromagneticState(T - h).rho;
    const double numeric = (up - down) / (2.0 * h);
    assert(Close(plasma.ElectromagneticState(T).drho_dT, numeric, 1.0e-7));
  }
}

/* The quadrature must be converged, not merely plausible. Measured against a
   1024-node reference over T9 in [0.1, 1000], the worst relative error is
   5.2e-9 at 64 nodes, 7.8e-12 at the default 128, and 1.4e-13 at 256 -- the
   default therefore sits four orders below the evolver tolerance the solver
   runs at. The bound asserted below is that measured 128-node figure with a
   little room, not a round number picked in advance. */
void test_quadrature_is_converged() {
  const BbnPlasma coarse = Plasma(128);
  const BbnPlasma fine   = Plasma(512);
  for (double T9 : {1000.0, 100.0, 30.0, 10.0, 5.0, 2.0, 1.0, 0.3, 0.1}) {
    const double T     = MeVFromT9(T9);
    const BbnEmState c = coarse.ElectromagneticState(T);
    const BbnEmState f = fine.ElectromagneticState(T);
    assert(Close(c.rho, f.rho, 1.0e-10));
    assert(Close(c.pressure, f.pressure, 1.0e-10));
    assert(Close(c.drho_dT, f.drho_dT, 1.0e-10));
  }
  /* ...and 64 nodes would NOT pass that bound, so it is a real constraint
     rather than one any node count would satisfy. */
  const BbnPlasma too_coarse = Plasma(64);
  const double T             = MeVFromT9(30.0);
  assert(!Close(too_coarse.ElectromagneticState(T).rho, fine.ElectromagneticState(T).rho, 1.0e-10));
}

/* One absolute check that the MeV^4 -> cgs conversion inside HubbleFromRho is
   right, against H = sqrt(8 pi G rho / 3) evaluated independently in cgs. */
void test_hubble_conversion() {
  const double T           = MeVFromT9(10.0);
  const double rho         = BbnPlasma::RhoPhoton(T);
  const double mev4_to_cgs = 2.3200e5; /* g cm^-3 per MeV^4, to 5 digits */
  const double expected    = std::sqrt(8.0 * _PI_ * 6.67430e-8 * rho * mev4_to_cgs / 3.0);
  assert(Close(BbnPlasma::HubbleFromRho(rho), expected, 1.0e-4));
}

/* Neutrino energy density scales as N_eff and as T^4, and one species carries
   7/8 of a photon-like species. */
void test_neutrino_scaling() {
  const double T = MeVFromT9(5.0);
  assert(Close(BbnPlasma::RhoNeutrino(T, 1.0), 7.0 / 8.0 * BbnPlasma::RhoPhoton(T), 1.0e-12));
  assert(Close(BbnPlasma::RhoNeutrino(T, 3.0), 3.0 * BbnPlasma::RhoNeutrino(T, 1.0), 1.0e-12));
  assert(
      Close(BbnPlasma::RhoNeutrino(2.0 * T, 1.0), 16.0 * BbnPlasma::RhoNeutrino(T, 1.0), 1.0e-12));
}

/* The QED pressure while the pairs are relativistic, 2511.04747 eq. (D.9) at
   m_e/T -> 0: K -> 1/12 and J -> 1/6, so
       P_QED = T^4 [ -(5/288) e^2 + (1/6)^{3/2} e^3 / (3 sqrt(2) pi) ],
   the classic -5 e^2 T^4/288 with the plasmon term on top. */
void test_qed_relativistic_limit() {
  const double T        = MeVFromT9(1.0e4);
  const double e2       = 4.0 * _PI_ * kAlphaEM;
  const double e3       = e2 * std::sqrt(e2);
  const double expected = (-5.0 / 288.0 * e2 +
                           std::pow(1.0 / 6.0, 1.5) * e3 / (3.0 * std::sqrt(2.0) * _PI_)) *
                          T * T * T * T;
  const BbnEmState qed  = QedPart(T);
  assert(Close(qed.pressure, expected, 1.0e-5));
  /* Scale-free there, so rho = 3P and d rho/dT = 4 rho/T for the correction too. */
  assert(Close(qed.rho, 3.0 * expected, 1.0e-5));
  assert(Close(qed.drho_dT, 12.0 * expected / T, 1.0e-5));
  /* It lowers the pressure, by ~0.3% of the free plasma. */
  const double free_p = Plasma(128).ElectromagneticState(T).pressure;
  assert(qed.pressure < 0. && -qed.pressure / free_p > 2.0e-3 && -qed.pressure / free_p < 4.0e-3);
}

/* rho and d rho/dT come from closed-form derivatives of P (eqs. D.10-D.15), not
   from differencing it. Thermodynamics fixes both, rho = T dP/dT - P at zero
   chemical potential and the heat capacity by definition, so checking them
   against finite differences of the correction checks the closed forms, through
   the whole annihilation and for a varied electron mass.

   MEASURED 2026-11-28 at the laboratory mass: both agree to 1e-8 - 1e-7 from
   T9 = 1e4 to 1 (m_e/T = 0.001 to 6), and 3e-7 at T9 = 0.5. Further down the
   correction is under 1e-6 of the photons, and the difference of two totals that
   QedPart takes loses it to rounding: at T9 = 0.2 it is 1e-13 of them and the
   finite difference is noise. */
void test_qed_thermodynamic_consistency() {
  for (double m_e : {kElectronMassMeV, 0.8 * kElectronMassMeV, 1.2 * kElectronMassMeV}) {
    for (double T9 : {100.0, 10.0, 5.0, 2.0, 1.0}) {
      const double T     = MeVFromT9(T9);
      const double h     = 1.0e-4 * T;
      const BbnEmState q = QedPart(T, m_e);
      const BbnEmState u = QedPart(T + h, m_e);
      const BbnEmState d = QedPart(T - h, m_e);
      const double dP_dT = (u.pressure - d.pressure) / (2.0 * h);
      assert(Close(q.rho, T * dP_dT - q.pressure, 1.0e-6));
      assert(Close(q.drho_dT, (u.rho - d.rho) / (2.0 * h), 1.0e-6));
    }
  }
}

/* The correction is a function of m_e/T only, times T^4: e is dimensionless.
   Scaling m_e by r at temperature r T must therefore scale every density by r^4,
   which checks that the electron mass reaches every integrand. */
void test_electron_mass_scaling() {
  const double r = 1.2;
  for (double T9 : {20.0, 3.0, 0.5}) {
    const double T       = MeVFromT9(T9);
    const BbnEmState lab = Plasma(128, true).ElectromagneticState(T);
    const BbnEmState hot = Plasma(128, true, r * kElectronMassMeV).ElectromagneticState(r * T);
    assert(Close(hot.rho, r * r * r * r * lab.rho, 1.0e-12));
    assert(Close(hot.pressure, r * r * r * r * lab.pressure, 1.0e-12));
    assert(Close(hot.drho_dT, r * r * r * lab.drho_dT, 1.0e-12));
  }
}

/* The correction's integrals share the free pairs' grid, so they must be
   converged on it too. */
void test_qed_quadrature_is_converged() {
  for (double T9 : {100.0, 10.0, 2.0, 0.5, 0.1}) {
    const double T     = MeVFromT9(T9);
    const BbnEmState c = Plasma(128, true).ElectromagneticState(T);
    const BbnEmState f = Plasma(512, true).ElectromagneticState(T);
    assert(Close(c.rho, f.rho, 1.0e-10));
    assert(Close(c.pressure, f.pressure, 1.0e-10));
    assert(Close(c.drho_dT, f.drho_dT, 1.0e-10));
  }
}

}  // namespace

int main() {
  test_relativistic_limit();
  test_annihilated_limit();
  test_heat_capacity_matches_finite_difference();
  test_quadrature_is_converged();
  test_hubble_conversion();
  test_neutrino_scaling();
  test_qed_relativistic_limit();
  test_qed_thermodynamic_consistency();
  test_electron_mass_scaling();
  test_qed_quadrature_is_converged();
  std::printf("bbn plasma tests passed\n");
  return 0;
}
