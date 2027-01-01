#!/usr/bin/env python
"""Writes distortions/frequency_hierarchy.dat: the matrices of the frequency hierarchy of
Chluba, Kite & Ravenni (arXiv:2210.09327, paper I) in the basis G, Y_0, ..., Y_N, M.

    python scripts/make_frequency_hierarchy.py distortions/frequency_hierarchy.dat

The basis functions are polynomials in x and n = 1/(e^x - 1) with rational coefficients, so the
operators act on them exactly. Only the integrals are numerical, with 60 digits: the matrix of the
scalar products has condition number 1e16 for N = 15. Needs mpmath.
"""
import sys
from fractions import Fraction

import mpmath as mp

mp.mp.dps = 60
N = 15  # odd: even orders are unstable (paper I)


def combine(*terms):
    """The sum of coefficient * polynomial; a polynomial is {(power of x, power of n): number}."""
    total = {}
    for factor, polynomial in terms:
        for powers, c in polynomial.items():
            total[powers] = total.get(powers, 0) + factor * c
    return {powers: c for powers, c in total.items() if c != 0}


def boost(p):
    """O = -x d/dx, with dn/dx = -n (1 + n)."""
    return combine(*[(c, {(i, j): -i}) for (i, j), c in p.items()],
                   *[(c, {(i + 1, j): j, (i + 1, j + 1): j}) for (i, j), c in p.items()])


def kompaneets(p):
    """K = O (O - 3) + (3 - O) w, with w = x (1 + 2 n) (arXiv:2602.14963, section 4)."""
    o = boost(p)
    w = combine(*[(c, {(i + 1, j): 1, (i + 1, j + 1): 2}) for (i, j), c in p.items()])
    return combine((1, boost(o)), (-3, o), (3, w), (-1, boost(w)))


# double-exponential quadrature on (0, infinity)
STEP = mp.mpf(1) / 16
U = [k * STEP for k in range(-54, 90)]
X = [mp.exp(u - mp.exp(-u)) for u in U]
WEIGHT = [STEP * x * (1 + mp.exp(-u)) for u, x in zip(U, X)]
OCCUPATION = [1 / mp.expm1(x) for x in X]


def values(p):
    terms = [(i, j, mp.mpf(c.numerator) / c.denominator) for (i, j), c in p.items()]
    return [mp.fsum(c * x**i * n**j for i, j, c in terms) for x, n in zip(X, OCCUPATION)]


def integral(f, power):
    return mp.fsum(w * x**power * v for w, x, v in zip(WEIGHT, X, f))


def matrices(N):
    """beta, the energies of the basis functions, M_K and M_B."""
    planck = {(0, 1): Fraction(1)}
    G = boost(planck)
    Y = [combine((1, boost(G)), (-3, G))]
    for _ in range(N):
        Y.append(combine((Fraction(1, 4), boost(Y[-1]))))
    G_over_x = {(i - 1, j): c for (i, j), c in G.items()}

    # M = G (1/beta - 1/x) carries no photons
    inverse_beta = integral(values(G_over_x), 2) / integral(values(G), 2)

    def of_M(operator):
        return [inverse_beta * a - b
                for a, b in zip(values(operator(G)), values(operator(G_over_x)))]

    basis = [values(y) for y in Y] + [of_M(lambda p: p)]
    blackbody = integral(values(planck), 3)
    energy = [integral(f, 3) / blackbody for f in basis]
    size = N + 2

    # projections on Y_0 .. Y_N, and the energy for the last coefficient (paper I,
    # "Generalization of the ODE system")
    product = [w * x**6 for w, x in zip(WEIGHT, X)]
    overlap = mp.matrix(size, size)
    for i in range(N + 1):
        for j in range(size):
            overlap[i, j] = mp.fsum(w * a * b for w, a, b in zip(product, basis[i], basis[j]))
    for j in range(size):
        overlap[N + 1, j] = energy[j]

    def coefficients(f):
        right = [mp.fsum(w * a * b for w, a, b in zip(product, basis[i], f)) for i in range(N + 1)]
        return list(mp.lu_solve(overlap, mp.matrix(right + [integral(f, 3) / blackbody])))

    # the Compton equilibrium temperature of each basis function
    w_y = [x * (1 + 2 * n) - 4 for x, n in zip(X, OCCUPATION)]
    eta = [integral([a * b for a, b in zip(w_y, f)], 3) / (4 * blackbody) for f in basis]

    K = mp.zeros(N + 3)
    B = mp.zeros(N + 3)
    for k in range(N + 1):
        for i, c in enumerate(coefficients(values(kompaneets(Y[k])))):
            K[1 + i, 1 + k] = c + (eta[k] if i == 0 else 0)
    B[0, 0] = 3  # O G = 3 G + Y
    B[1, 0] = 1
    for k in range(N):
        B[2 + k, 1 + k] = 4
    for column, f in ((N + 1, values(boost(Y[N]))), (N + 2, of_M(boost))):
        for i, c in enumerate(coefficients(f)):
            B[1 + i, column] = c

    # scattering conserves energy, and a boost by O multiplies it by 4
    energies = [mp.mpf(4)] + energy
    for column in range(N + 3):
        leak = mp.fsum(energies[i] * K[i, column] for i in range(N + 3))
        gain = mp.fsum(energies[i] * B[i, column] for i in range(N + 3)) - 4 * energies[column]
        assert abs(leak) < 1e-20 and abs(gain) < 1e-20, (column, leak, gain)
    return 1 / inverse_beta, energies, K, B


def main(target):
    # the numbers paper I prints for the basis Y, Y_1, M
    beta, energies, K, _ = matrices(1)
    printed = {(1, 1): 7.8714, (1, 2): 35.958, (2, 1): -8.4907, (2, 2): -26.125,
               (3, 1): 3.4698, (3, 2): -55.089}
    assert all(abs(K[i, j] / c - 1) < 2e-5 for (i, j), c in printed.items()), K
    assert abs(1 / energies[-1] - 1.4007) < 1e-4 and abs(beta - 2.19229) < 1e-5

    beta, energies, K, B = matrices(N)

    def row(numbers):
        return ' '.join(mp.nstr(v, 17, min_fixed=0, max_fixed=0) for v in numbers) + '\n'

    with open(target, 'w') as file:
        file.write(f"""# The frequency hierarchy of Chluba, Kite & Ravenni (arXiv:2210.09327) for the basis
# G, Y_0 .. Y_{N}, M. Made by scripts/make_frequency_hierarchy.py.
# The size of the basis; beta of M = G (1/beta - 1/x); the energy of each basis function relative to
# the blackbody; then, row by row, the Kompaneets matrix M_K and the boost matrix M_B.
{N + 3}
{mp.nstr(beta, 17)}
""")
        file.write(row(energies))
        for matrix in (K, B):
            for i in range(N + 3):
                file.write(row([matrix[i, j] for j in range(N + 3)]))


if __name__ == '__main__':
    main(*sys.argv[1:])
