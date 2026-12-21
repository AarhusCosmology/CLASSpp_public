#!/usr/bin/env python3
"""Reference n <-> p rates for unittests/tools/bbn_weak_test.cpp (test_reference_rates).

An evaluation of the weak rates of tools/bbn_weak.cpp that shares nothing with it but
the formulas: Born rates with the non-relativistic Fermi function on the channels
where the electron and the proton are on the same side, the zero-temperature radiative
correction (Sirlin's function) and the finite-nucleon-mass corrections, for any
electron-neutrino spectrum. It follows the way PRIMAT and PRyMordial write the rates
(Pitrou, Coc, Uzan and Vangioni, Phys. Rep. 754 (2018) 1, sections III.E and III.G;
Burns, Tait and Valli, Eur. Phys. J. C 84 (2024) 86): one integral over the electron
momentum for each direction, with a signed electron energy and a signed neutrino
energy, where a negative energy stands for the particle on the other side of the
reaction and its occupation f(E) becomes the blocking factor 1 - f(-E). The C++ has
six integrals over energies instead, and its own dilogarithm.

With PRyMordial's constants and its own function for the radiative correction, the
same integrands reproduce the rates of PRyMordial 725d8a8 for a thermal spectrum
(docs/superpowers/specs/2026-12-21-bbn-weak-rate-corrections-design.md). The constant
factors of the resummed radiative correction are left out: the normalisation to the
neutron lifetime removes them.

Usage:
    python3 scripts/bbn_weak_reference.py

It prints the rows of the table in test_reference_rates: rates in units of 1/tau_n at
T_nu = T_gamma / 1.2, for a thermal spectrum and for the distorted one of the test.
Needs numpy and scipy.
"""

import numpy as np
from scipy.special import spence

# The constants of tools/bbn_nuclides.h and tools/bbn_rates.h.
M_E = 0.51099895069
M_N = 939.56542052
M_P = 938.78307348 - M_E
ALPHA = 7.2973525643e-3
MEV_PER_T9 = 8.617333262e-2
G_A = 1.2756
DELTA_KAPPA = 1.79284734463 + 1.91304273
Q = (M_N - M_P) / M_E  # in units of the electron mass, as all energies below


def fermi_dirac(z_nu):
    """f, f', f'' of a Fermi-Dirac spectrum at z_nu = m_e / T_nu."""

    def occupation(e):
        ex = np.exp(np.minimum(z_nu * e, 300.0))
        f = 1.0 / (ex + 1.0)
        return f, -z_nu * ex * f * f, z_nu**2 * ex * (ex - 1.0) * f**3

    return occupation


def distorted(z_nu):
    """(1 + 0.05 (u - 3)) times Fermi-Dirac, u = E / T_nu: the test's distorted spectrum."""
    thermal = fermi_dirac(z_nu)

    def occupation(e):
        f, f1, f2 = thermal(e)
        g = 1.0 + 0.05 * (z_nu * e - 3.0)
        return g * f, 0.05 * z_nu * f + g * f1, 0.1 * z_nu * f1 + g * f2

    return occupation


def vacuum(e):
    """No neutrinos, for the normalisation to the free decay."""
    zero = np.zeros_like(e)
    return zero, zero, zero


def signed(occupation, e):
    """f, f', f'' at either sign of the energy: f(e) = 1 - f(-e) for e < 0."""
    f, f1, f2 = occupation(np.abs(e))
    negative = e < 0
    return np.where(negative, 1.0 - f, f), f1, np.where(negative, -f2, f2)


def moment(occupation, e, n, k):
    """d^k/de^k [e^n f(e)]."""
    f, f1, f2 = signed(occupation, e)
    if k == 0:
        return e**n * f
    if k == 1:
        return n * e ** (n - 1) * f + e**n * f1
    return n * (n - 1) * e ** (n - 2) * f + 2 * n * e ** (n - 1) * f1 + e**n * f2


def electron_factor(energy, x):
    """Blocking factor of an electron of positive `energy`, occupation of the positron
    that a negative one stands for, at x = m_e / T_gamma."""
    return 1.0 / (np.exp(np.minimum(-x * energy, 300.0)) + 1.0)


def finite_mass(occupation, energy, p, x, sign):
    """Pitrou et al. 2018, section III.G and appendix B.3, as PRIMAT and PRyMordial code
    it; `sign` is +1 for n -> p and -1 for p -> n."""
    mass = (M_P if sign > 0 else M_N) / M_E
    norm = 1.0 + 3.0 * G_A**2
    f_1 = ((1.0 + sign * G_A) ** 2 + 2.0 * DELTA_KAPPA * sign * G_A) / norm
    f_2 = ((1.0 - sign * G_A) ** 2 - 2.0 * DELTA_KAPPA * sign * G_A) / norm
    f_3 = (G_A**2 - 1.0) / norm
    total = f_1 + f_2 + f_3
    e = energy - sign * Q

    def G(n, k):
        return moment(occupation, e, n, k)

    return electron_factor(energy, x) * (
        f_1 * G(2, 0) * p**2 / (mass * energy)
        - f_2 * G(3, 0) / mass
        + total / (2.0 * x * mass) * (G(4, 2) + G(2, 2) * p**2)
        + total / (2.0 * mass) * (G(4, 1) + G(2, 1) * p**2)
        - (f_1 + f_2) / (x * mass) * (G(3, 1) - G(2, 1) * p**2 / energy)
        - 3.0 * f_3 / (x * mass) * G(2, 0)
        + f_3 / (3.0 * mass) * G(3, 1) * p**2 / energy
        + f_3 / (3.0 * x * mass) * G(3, 2) * p**2 / energy
        - total * 1.5 / x * (1.0 - (M_N / M_P) ** sign) * G(2, 1)
    )


def radiative(b, w, eps):
    """1 + alpha/(2 pi) [Sirlin's function - 3 ln(m_p / 2Q)] for an electron of velocity
    b and energy eps and a neutrino of energy w. scipy's spence(z) is Li2(1 - z)."""
    R = np.arctanh(b) / b
    sirlin = (
        3.0 * np.log(2.0 * Q)
        - 0.75
        + 4.0 * (R - 1.0) * (w / (3.0 * eps) - 1.5 + np.log(2.0 * w))
        + R * (2.0 * (1.0 + b * b) + w * w / (6.0 * eps * eps) - 4.0 * b * R)
        - 4.0 / b * spence(1.0 - 2.0 * b / (1.0 + b))
    )
    return 1.0 + ALPHA / (2.0 * np.pi) * sirlin


def rates(T_mev, occupation, tail_mev, with_radiative, with_finite_mass):
    """Dimensionless n -> p and p -> n rates at the photon temperature T_mev."""
    x = M_E / T_mev
    tail = max(T_mev, tail_mev) / M_E
    # Gauss-Legendre in the electron momentum, in three pieces split at the kink E_e = Q.
    p_kink = np.sqrt(Q**2 - 1.0)
    p_max = max(8.0, 45.0 * tail) + 2.0 * Q
    width = min(3.0 * max(tail, 0.04), 0.5 * (p_max - p_kink))
    nodes, weights = [], []
    for lo, hi, n in ((0.0, p_kink, 96), (p_kink, p_kink + width, 96), (p_kink + width, p_max, 384)):
        u, wt = np.polynomial.legendre.leggauss(n)
        nodes.append(0.5 * (hi - lo) * u + 0.5 * (hi + lo))
        weights.append(0.5 * (hi - lo) * wt)
    p = np.concatenate(nodes)
    weight = np.concatenate(weights)
    eps = np.sqrt(p * p + 1.0)
    b = p / eps

    out = []
    for sign in (1, -1):  # n -> p, p -> n
        total = 0.0
        for lepton in (1, -1):  # the sign of the electron energy
            energy = lepton * eps
            e_nu = energy - sign * Q
            factor = np.ones_like(p)
            if with_radiative:
                factor = factor * radiative(b, np.abs(e_nu), eps)
            if sign * lepton > 0:  # an electron, on the proton's side
                xi = 2.0 * np.pi * ALPHA / b
                factor = factor * xi / (1.0 - np.exp(-xi))
            chi = signed(occupation, e_nu)[0] * electron_factor(energy, x) * e_nu**2
            if with_finite_mass:
                chi = chi + finite_mass(occupation, energy, p, x, sign)
            total += np.sum(weight * p * p * chi * factor)
        out.append(total)
    return out


def main():
    for name, with_radiative, with_finite_mass in (
        ("kBorn", False, False),
        ("kRadiativeOnly", True, False),
        ("kFiniteMassOnly", False, True),
        ("{}", True, True),
    ):
        # The free decay with the same corrections, cold enough for the neutrons to be
        # at rest (their time dilation is 3T/2m_n).
        decay = rates(1.0e-9, vacuum, 1.0e-9, with_radiative, with_finite_mass)[0]
        for T9 in (30.0, 10.0, 3.0, 1.0):
            T = T9 * MEV_PER_T9
            T_nu = T / 1.2
            spectra = [("false", fermi_dirac(M_E / T_nu))]
            if name == "{}":
                spectra.append(("true", distorted(M_E / T_nu)))
            for label, occupation in spectra:
                np_rate, pn_rate = rates(T, occupation, T_nu, with_radiative, with_finite_mass)
                print(
                    "      {%s, %.1f, %s, %.10e, %.10e},"
                    % (name, T9, label, np_rate / decay, pn_rate / decay)
                )


if __name__ == "__main__":
    main()
