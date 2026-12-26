// Unit test for the Type 3 (arXiv:1604.04222) momentum transfer, through the two functions that
// AddCouplingDerivs calls:
//
//   1. Both vanish at beta = 0.
//   2. The CDM source conserves the total momentum of CDM and field,
//        Q' + 4 aH Q = k^2 delta p,   Q = (rho + p) theta,
//      checked against a finite difference of Q along the background. That fixes every term: the
//      source had a^2 missing in its denominator, and a factor phi' too many in one term.
//   3. Both are gauge covariant: a time shift alpha moves theta by k^2 alpha, delta_phi by
//      alpha phi' and phi_dot by alpha (phi'' - aH phi'), and must leave the CDM source alone.
#include <cassert>
#include <cmath>
#include <cstdio>

#include "type3_species.h"

namespace {

constexpr double kBeta = -0.5;
constexpr double kK2   = 3.;

/* A state of the background and the perturbations, in the units of the species. */
struct State {
  double a, rho_cdm, phi_prime, dV, ddV;
  double phi, phi_dot, theta;
};

double PhiPrimePrime(const State& s, double aH) {
  return -2. * aH * s.phi_prime - s.a * s.a * s.dV / (1. - 2. * kBeta);
}

double Source(const State& s, double aH) {
  return Type3CouplingDeltaThetaCdm(kBeta,
                                    kK2,
                                    aH,
                                    s.rho_cdm,
                                    s.a * s.a,
                                    s.dV,
                                    s.phi,
                                    s.phi_dot,
                                    s.phi_prime,
                                    s.theta);
}

double Momentum(const State& s) {
  const double a2 = s.a * s.a;
  return s.rho_cdm * s.theta +
         (kK2 * s.phi_prime * s.phi - 2. * kBeta * s.phi_prime * s.phi_prime * s.theta) / (3. * a2);
}

/* The state dtau later, synchronous gauge with h' = 0; the second derivative of delta_phi does not
   enter the momentum. */
State Step(const State& s, double aH, double dtau) {
  State n      = s;
  n.a         += dtau * aH * s.a;
  n.rho_cdm   -= dtau * 3. * aH * s.rho_cdm;
  n.phi_prime += dtau * PhiPrimePrime(s, aH);
  n.dV        += dtau * s.ddV * s.phi_prime;
  n.phi       += dtau * s.phi_dot;
  n.theta     += dtau * (-aH * s.theta + Source(s, aH));
  return n;
}

}  // namespace

int main() {
  const double aH = 0.5;
  const State s{0.5, 1., 0.4, 0.2, 0.7, 0.3, 0.1, 2.};

  assert(Type3CouplingDeltaPhiPrime(0., 0.4, 2.) == 0.);
  assert(Type3CouplingDeltaThetaCdm(0., 3., 0.5, 1., 0.25, 0.2, 0.3, 0.1, 0.4, 2.) == 0.);
  // 2 (beta/(1 - 2 beta)) phi' theta = 2 (-0.25) 0.4 2
  assert(std::fabs(Type3CouplingDeltaPhiPrime(kBeta, 0.4, 2.) + 0.4) < 1e-13);

  const double h       = 1e-5;
  const double Q_prime = (Momentum(Step(s, aH, h)) - Momentum(Step(s, aH, -h))) / (2. * h);
  const double delta_p =
      ((1. - 2. * kBeta) * s.phi_prime * s.phi_dot / (s.a * s.a) - s.dV * s.phi) / 3.;
  const double residual = Q_prime + 4. * aH * Momentum(s) - kK2 * delta_p;
  std::printf("total momentum: residual %.1e of %.1e\n", residual, kK2 * delta_p);
  assert(std::fabs(residual) < 1e-8);

  const double alpha   = 0.37;
  State shifted        = s;
  shifted.theta       += kK2 * alpha;
  shifted.phi         += alpha * s.phi_prime;
  shifted.phi_dot     += alpha * (PhiPrimePrime(s, aH) - aH * s.phi_prime);
  const double change  = Source(shifted, aH) - Source(s, aH);
  std::printf("time shift: the CDM source %.6f changes by %.1e\n", Source(s, aH), change);
  assert(std::fabs(change) < 1e-12);
  return 0;
}
