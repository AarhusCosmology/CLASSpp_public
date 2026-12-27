# Gauss rules of the ncdm distribution itself

**Status (2026-12-27):** built as described, PR #572. Tags: `[M]` measured here, `[C]` the code says so,
`[P]` from a paper, `[?]` open.

## Problem

The automatic momentum grid took the best of four candidates: an adaptive Gauss-Kronrod rule on [0, 1] in
t = 1/(1+q), the same between the ends of a table with a Laguerre tail, Gauss-Laguerre, and the Gauss rule of
the Fermi-Dirac weight. For a Bose-Einstein distribution smeared over a lognormal distribution of temperatures
(eq. 27 of arXiv:2610.40275) the number of nodes went from 6 to 245 as the width went from 0 to 1.5 `[P]`; on
master, from a table, 260 for the background and 155 for the perturbations `[M]`.

- **Laguerre and Fermi-Dirac** converge for f0 = e^-q times a polynomial. A wide distribution is not that.
- **Gauss-Kronrod** resolves f0 with its nodes, 15 for every piece of structure, though nothing after it needs
  f0 resolved: the integrals do.
- **Its error estimate was not scale-free.** `(200 |I_K - I_G|)^1.5` was divided by I, so multiplying f0 by a
  constant changed the grid. `[C]`
- **One test integral** decided, so a zero of its error as a function of N passed for convergence.
- **d ln f0/d ln q was taken at the nodes** by finite differences. The metric drivers of the hierarchy need
  sum w q^2 eps dlnf0/dlnq = -3(rho + p), which is an integration by parts. For a Fermi-Dirac distribution with
  a peak of width 0.05 at q = 8 the sum was wrong by factors of up to 100, however good the rule was for the
  density. `[M]` A table with such a peak stopped with a NaN on master. `[M]`

## Change

**The rule.** A Gauss rule has a weight function, and takes any. With f0 itself in the weight, its structure
goes into the nodes and weights, and the number of nodes depends only on the functions that are integrated,
which are smooth. No closed form is needed: f0 is put on a fine set of points once (Gauss-Legendre panels,
halved until the moments converge; a table's panels start at its rows), and the recurrence of the
orthogonal polynomials follows from the Lanczos iteration on those points. The nodes are the eigenvalues of
the tridiagonal matrix (Golub & Welsch 1969). The weights are always positive.

- **Weight q^2 f0**, the number density. It makes a Bose-Einstein distribution regular, so bosons need no rule
  of their own. In this family the generalised Laguerre rule of the grey-body species is the case
  f0 = q^(alpha-1) e^(-q), and the Fermi-Dirac rule the case of its weight.
- **Polynomials in t = ln(1 + sqrt(q/<q>))**, not in q. Polynomials in q put the nodes of a wide distribution
  far out in its tail and converge slowly in eps(q) for small masses. Thirteen maps were compared on ten
  distributions `[M]`; nodes for the synchronous / Newtonian / background tolerances (a dash: over 40):

  | | FD | BE | eq. 27, sigma = 1.5 | FD + peak |
  |---|---|---|---|---|
  | q^(1/4) | 4/7/9 | 3/8/12 | 15/-/- | 9/19/6 |
  | (q/(q+<q>))^(1/2) | 5/8/11 | 6/9/12 | 30/-/- | 7/14/6 |
  | ln(1+sqrt(q/<q>)) | 3/6/8 | 3/7/9 | 8/24/25 | 8/15/6 |

  (Before the free-streaming test below, which takes FD and BE from 3 to 4 nodes.)

**The points follow the polynomials.** Panels that resolve f0 do not resolve a polynomial of degree 100. For a
rule of n nodes, every panel is therefore tested on the integral of the last polynomial squared, and those not
converged to 1e-12 are halved; panels of the far tail get points once their part counts. The recurrence is then
found anew, until nothing changes. This is the discretisation procedure of Gautschi (1982) with local refinement. It starts
at 8 nodes, so a neutrino pays 0.5 ms for both grids. `[M]` Only a few halvings are done per round: the polynomials of points
that are too coarse are wrong between them, and refining for those took 35000 points where 3000 do. `[M]`

| nodes | 40 | 100 | 200 | 400 |
|---|---|---|---|---|
| Fermi-Dirac, error of the driver sum | 9e-16 | 1e-15 | 3e-15 | 3e-15 |
| edge | 2e-13 | 5e-14 | 1e-13 | 6e-13 |
| line of relative width 1e-3 | 7e-11 | 8e-12 | 2e-11 | 2e-11 |
| time, Fermi-Dirac | 9 ms | 38 ms | 0.13 s | 0.8 s |

With the points fixed, the sum was wrong by 1e13 at 250 nodes, and P(k) by 12% at 220 (found in review). `[M]`

**The derivative.** Integration by parts gives the integral of f0' against each polynomial from f0 alone. The
coefficients define d ln f0/d ln q at the nodes: its projection on the polynomials of degree below N. The driver
sum then holds to the accuracy of the rule for a peak, an edge or a noisy table. For a Fermi-Dirac distribution
it is the derivative to 1e-5 at N = 20 where the particles are; at the outermost nodes, whose weights are
negligible, it is not, so it should not be read as the local slope.

**The stopping rule.** N grows until all test integrals are accurate to `tol_ncdm_*`, for nine masses from 0 to
1000 <q>:

- background: rho, p, and the pseudo-pressure in units of p, as the fluid equations read it;
- perturbations: rho, rho + p, the driver sum, and two responses to a potential, in units of matter that clusters
  fully: 1/(1+(q/q_c)^2) for five q_c, and e^(-(q/<q>)^2/6).

The first response is there because a wide distribution has slow particles that cluster like cold matter:
without it sigma = 1.5 stopped at 7 nodes and P(k) was 2e-3 off (omega = 0.005). The second is there because 3 nodes for Fermi-Dirac
pass everything else, and P(k) of 1 keV warm dark matter was then 3e-2 off where it is suppressed by up to ten; 4 nodes
give 1.4e-3 (master 2.4e-3). `[M]` The free-streaming function sin(x)/x itself does not converge for sigma = 1.5
at 1e-8, because of its oscillations in the tail; the Gaussian has its curvature. `[M]`

**Around it.**

- `quadrature_strategy = 6`: the same rule with `momenta_bins` nodes.
- `ncdm_greybody` follows the automatic grid like the others. It had a fixed 5-node generalised Laguerre rule, with
  distances up to 6e-6 and TT up to 4e-4 off; now 3e-11 and 2e-4. `[M]` With `momenta_bins` alone it uses strategy 6.
- Strategy 5 (Fermi-Dirac weight) comes from the same code, with polynomials in q. The largest relative error of its
  weights, against the Chebyshev algorithm on the exact moments in 400 digits `[M]`:

  | nodes | 10 | 15 | 17 | 20 | 25 | 40 | 80 |
  |---|---|---|---|---|---|---|---|
  | modified moments, Apple silicon | 1e-9 | 5e-5 | 6e-3 | 6 | fails | fails | fails |
  | modified moments, x86 | 2e-12 | 2e-8 | 3e-6 | 1e-3 | fails | fails | fails |
  | now | 1e-14 | 2e-14 | 1e-14 | 2e-14 | 1e-13 | 5e-13 | 5e-11 |

  The old rule used modified Laguerre moments, whose map to the recurrence is ill-conditioned for this weight, and
  `long double`, which on Apple silicon is a double. It was limited to 17 nodes.
- Equal `tol_ncdm` and `tol_ncdm_bg` give one grid that passes both sets of tests, since a decaying species needs one.
- A table that ends in zeros, or does not decrease at its end, ends there. An unknown strategy, a distribution that is
  zero, not finite, negative for over 1% of the particles, or without a finite pressure is an error, and so is a table whose q
  does not increase. A spline that overshoots a step can reach the 1%; the message says to add rows. Below it, negative values
  count as zero.

- The other strategies have given nodes, whatever f0 is: `ManualRule` returns q and dq, and the species puts f0 into the
  weights. They need at least 2 `momenta_bins` for the slope of f0; with 1 they read past the end of the grid. All rules
  of `quadrature.h` return their nodes and weights.

## Results

Nodes at the default tolerances, background / synchronous / Newtonian, with f0 from a table as in the paper `[M]`:

| f0 | master | now |
|---|---|---|
| Fermi-Dirac | 9 / 4 / 8 | 8 / 4 / 6 |
| Bose-Einstein | 13 / 3 / 6 | 9 / 4 / 7 |
| eq. 27, sigma = 0.5 | 31 / 13 / 23 | 12 / 4 / 10 |
| eq. 27, sigma = 1.0 | 120 / 15 / 105 | 17 / 7 / 17 |
| eq. 27, sigma = 1.5 | 260 / 155 / 200 | 18 / 8 / 20 |
| Fermi-Dirac + a peak at q = 8 | NaN | 6 / 8 / 13 |

Largest error of P(k), 1e-4 < k < 5/Mpc, and of the lensed TT, EE and pp to l = 2500, against 40 nodes with
the same fluid approximation, and the run time on two threads (four such runs side by side) `[M]`:

| f0, omega, gauge | master | now |
|---|---|---|
| Fermi-Dirac, 6.4e-4, synchronous | 2e-5, 2e-5, 0.39 s | 1e-5, 5e-6, 0.36 s |
| Fermi-Dirac, 0.011, synchronous | 7e-4, 3e-4, 0.27 s | 5e-4, 2e-4, 0.34 s |
| Bose-Einstein, 6.4e-4, synchronous | 4e-5, 5e-5, 0.27 s | 2e-5, 6e-6, 0.35 s |
| sigma = 1.5, 6.4e-4, synchronous | 5e-5, 3e-5, 1.36 s | 6e-5, 4e-5, 0.45 s |
| sigma = 1.5, 6.4e-4, Newtonian | 1e-5, 5e-6, 2.04 s | 1e-5, 5e-6, 0.58 s |
| sigma = 1.5, 0.005, synchronous | 3e-4, 2e-4, 1.07 s | 8e-4, 3e-4, 0.33 s |
| sigma = 1.5, 0.005, Newtonian | 6e-5, 2e-5, 1.41 s | 8e-5, 4e-5, 0.44 s |

Alone on 8 threads, a 0.06 eV neutrino (medians of 23 alternating runs, AC power) takes 116 ms on both in
synchronous gauge, and 119 ms against 122 in Newtonian gauge. Master's
wide grids are more accurate where they are 20 times larger; `tol_ncdm` decides how far to go.

For the peak, 40 nodes agree with 400 trapezoid bins on master, which resolve it and share nothing with this code, to 6e-5 in
P(k) and 2e-4 in the C_l. ln P(k = 0.1/Mpc) scatters by 8e-7 about a smooth curve as sigma goes from 0.6 to 1 and the number of nodes
steps (master 1.3e-6). Building both grids takes 0.5 ms for a neutrino. All 335 level-2 scenarios agree with master.

## Limits

- An analytic f0 is sampled first on panels of 0.1 in ln q, so a peak narrower than about 5e-4 of its q can be
  missed beside a smooth part: 8 of 400 positions at that width, none at 1e-3. `[M]` A table has no such limit: its rows are the panels.
- The response of a wide distribution has a transition at the free-streaming momentum of every k, so P(k) converges
  as a power of N there, not exponentially.
- `[?]` Warm dark matter as all the matter: at the default tolerance P(k) is 7% off where it is suppressed by a hundred
  to a thousand, as on master. `tol_ncdm = 1e-5` gives 5e-4.
- `[?]` The BBN eigenstates keep their fixed 6-node Fermi-Dirac rule. Strategy 6 with fixed N varies as smoothly
  with T_RH and would follow the spectra; not tested.
- The old automatic grid cannot be restored by a precision file.

## Review

An independent review (2026-12-27) found that equal tolerances no longer gave one grid, that many nodes gave wrong spectra
silently, that a line of width 1e-3 sent the refinement into 2^40 panels, that the two responses had no test, and that
unsorted tables were counted twice. All are fixed, each with a test; leaving out either response, the refinement for the
polynomials, or the running total of the moments makes `test-quadrature` fail. `[M]`

## References

- W. Gautschi, Construction of Gauss-Christoffel quadrature formulas, Math. Comp. 22, 251 (1968): the discretisation.
- W. Gautschi, On generating orthogonal polynomials, SIAM J. Sci. Stat. Comput. 3, 289 (1982): the discretised Stieltjes and
  the modified Chebyshev algorithms, and their stability.
- W. B. Gragg and W. J. Harrod, The numerically stable reconstruction of Jacobi matrices from spectral data, Numer. Math. 44, 317
  (1984): the Lanczos form.
- W. Gautschi, Algorithm 726: ORTHPOL, ACM Trans. Math. Softw. 20, 21 (1994); Orthogonal Polynomials: Computation and
  Approximation, Oxford (2004).
- G. H. Golub and J. H. Welsch, Calculation of Gauss quadrature rules, Math. Comp. 23, 221 (1969).

## Not taken

- **Keeping the candidates and adding this one:** no case was found where an old one is better by more than the
  tolerance, and choosing between rules puts steps into a likelihood.
- **Reweighting the Fermi-Dirac rule by f0/f_FD** for distributions close to it: that is strategy 5, and exact only for
  Fermi-Dirac. The rule of f0 is the same when f0 is Fermi-Dirac and as good when it is not.
- **Weights q^p f0 with p from 0.5 to 3:** p = 2 was the most robust; p = 0 does not exist for bosons.
