# Line-of-sight integrals by projection onto the Bessel table, and other speed-ups

**Status (2026-12-23).** Implemented on branch `perf/camb-gap`. Supersedes the
flat-space kernel of `2026-10-27-transfer-hermite-kernel-design.md`
(`hyperspherical_Hermite_locate/evaluate`), which is removed. Curved space keeps the old path.

Evidence tags: **[M]** measured for this note (Apple M3 Pro, one thread, AC power, warm Bessel
table, LCDM with one massive neutrino, lensed C_l to l = 3000, halofit), **[C]** read from the
code, **[P]** earlier work, not re-measured, **[?]** no evidence.

## Where CAMB was ahead

CAMB 2.0.5 at its defaults (`lens_potential_accuracy = 1`) took 591-607 ms, master 651-655 ms:
ratio 1.08-1.10 **[M]**. CAMB with `lens_potential_accuracy = 4`, which matches the accuracy of
our C_l^phiphi, takes 938 ms, so at matched precision CLASS++ was ahead already **[M]**.

By stage **[M]** (CAMB's own timers **[P]**):

| ms | CAMB | master |
|---|---|---|
| perturbations / sources | 438 | 355 |
| line-of-sight integrals | 133 | 237 |
| lensing | 15 | 31 |
| everything else | 10 | 25 |

The perturbations, where the runtime indices and the virtual calls are, were never the reason.
The line-of-sight integrals were, and lensing for a small part.

## Result

Interleaved runs, median over 8 cosmologies (6 for w0wa) of the fastest of 3-5 runs, in ms **[M]**:

| | CAMB default | CAMB lpa 4 | master | this branch | branch / CAMB default |
|---|---|---|---|---|---|
| LCDM, 1 thread | 594 | 950 | 647 | 448 | 0.755 |
| w0wa, 1 thread | 760 | | 800 | 601 | 0.792 |
| LCDM, 10 threads | 108 | | 123 | 92 | 0.850 |

By stage, one thread: perturbations 352 to 262, line-of-sight integrals 237 to 133, lensing 31 to 24.
With GCC 13 on the same machine (Linux container): 789 to 557 in total. Not timed on x86 **[?]**.

Largest changes against master, both with the late cut of polarisation at l = 400 **[M]**:

| run | largest change |
|---|---|
| flat LCDM and w0wa | TT 1.1e-4 (l = 498), TE 7e-5, EE 5e-5 |
| Omega_k = -0.05, -0.1, +0.05, +0.1 | TT 2.4e-4, 3.1e-4 (l = 347), 1.0e-4, 2.3e-4 |
| isocurvature cdi, nid, niv | TT 1.4e-4, 1.1e-4, 2.1e-4 |
| tensors, flat and Omega_k = -0.05 | TT 4.2e-4 and 3.1e-4, at l = 2 |
| vectors | EE 9e-5, at l = 2 |
| number counts, bins at z = 0.5-2 | 1.1e-5 |
| number counts, a bin at z = 0.1 of width 0.1 | 3.1e-4, at l = 2 |
| thawing gravity | EE 4.6e-4, at l = 2 |
| `Omega_scf = 0.1` | EE 6.5e-4, at l = 2 |
| `dcdm_wdm_dr` (Gamma = 100, epsilon = 0.1, Omega_ini = 0.05) | EE 1.0e-3, at l = 2 |
| P(k) alone | 7e-8 |
| P(k) with C_l output | 9e-6; a change of h by 1e-14 moves it by 1.5e-5 on master |

Two effects explain nearly all of it. In TT at l of a few hundred the late sources of T1 and T2 are no
longer cut (see below). At l = 2 the late end of the integral is different, and by how much depends
on where the last sampled time happens to fall: for `dcdm_wdm_dr` master is 9.3e-4 off a run with
fine time steps and this branch 9e-5, but at time steps 2% larger or smaller the two agree to 6e-5
**[M]**.

## The projection

In flat space a transfer function is

    Delta_l = sum_j s_j [A_j j_l(x_j) + B_j j_l'(x_j) + C_j j_l''(x_j)],   x_j = q (tau0 - tau_j),

with j_l interpolated between the nodes of a table by cubic Hermite polynomials. The position of
x_j between its two nodes, and with it the interpolation weights, does not depend on l. Neither do
s_j, A_j, B_j and C_j. So the sum over the times is done once per wavenumber, onto the nodes, and
each multipole is a dot product of node weights with its rows of the table.

- j_l'' and j_l''' at the nodes follow from j_l and j_l' by the spherical Bessel equation. They are
  linear in l(l+1), so a source with B or C has two sets of weights **[C]**. The table no longer
  stores the second and third derivatives, which halves it.
- It is the same quadrature and the same interpolant, summed in another order. The unit test
  compares it with the direct sum: they differ by 1e-12 of the sum of |terms| **[M]**.
- Around recombination the times are dense and the nodes used are consecutive; at late times and
  large q every time has two nodes of its own. Long stretches and pairs are stored separately.
  Merging the pairs over gaps instead visited more nodes than there are times, and saved nothing
  **[M]**.
- Times before and after `tau_cut` are projected separately, because E neglects the late ones at
  high l.

## The late end of the integral

The old integral ended at the Bessel cut (where j_l falls below `hyper_phi_min_abs`) and corrected
the last interval by a triangle. The triangle had the wrong sign for the formula it was meant to be
**[C]**. The right sign is no better: in a model integral the three choices (+, -, none) differ by
less than the error of the trapezoidal rule, except for j_l/x^2 at l = 4, where none is best
(mean -2e-5, against -5e-4 and +4e-4) **[M]**. So the term is gone, in curved space too.

In flat space the projection also keeps the times below the cut that fall in the first interval of
the table. It matters for j_2/x^2, which is constant there. With `Omega_scf = 0.1` and tensor modes
the last sampled time before today happens to be 5.6 Mpc away; master dropped it at small k, which
moved TT by 4.6e-3 at l = 2, and only at that step size (4e-4 at steps 1% away) **[M]**. These are
the only 6 of the 1513 scenarios of the level-2 test grid that differ from master by more than the
tolerance of the grid (3e-3).

One sample is still missing, as on master: tau = tau0 itself, where x = 0 is below the first node of
the table (1e-5), although j_2/x^2 is 1/15 there. At the default step tensor TT at l = 2 is 4.5e-3 low
for it (up to 8e-3 at steps 2% away) and scalar EE 5e-4 **[M]**. Left for a separate change, because it moves the
tensor spectra by more than the tolerance of the level-2 grid.

## Temperature is one transfer type

The spectra only ever used T0 + T1 + T2 **[C]**. A transfer type now has one or more parts, each a
perturbation source with its radial function, and the parts are integrated together.

Each part keeps its own range of k. Giving all three the widest one (T0's) looked harmless and was
not: the slip of a scalar-tensor theory is in T1 and oscillates at the frequency k, so beyond T1's
0.05/Mpc the default time sampling aliases it. TT was off by 2.4% in thawing gravity and 1.3% in
Brans-Dicke, with LCDM unchanged **[M]**; `test_scalar_tensor_slip_sampling` found it. So each part
is projected once, and the sum is kept per set of parts that count at a multipole. That costs 8 ms
against the shared range, and is 15 ms faster than three separate integrals **[M]**.

The late cut (`transfer_neglect_late_source`) no longer applies to T1 and T2, since the integral
runs over the late times for T0 anyway.

## The late cut of polarisation goes from l = 400 to 1200

Largest errors against a run without the cut, over two LCDM cosmologies, Omega_k = +-0.05, and
tensor and vector modes alone **[M]**:

| | l = 400-800 | l = 801-1500 |
|---|---|---|
| EE, cut at 400 | 1.1e-3 | 2.5e-4 |
| tensor BB, cut at 400 | 1.5e-3 | 1.2e-4 |
| all spectra, cut at 1200 | 6e-11 (lensed 2e-8) | 1e-6 (tensor EE to l = 2000: 4e-6) |

The two cuts take the same time: 451.5 and 451.1 ms, with 1-2 ms of scatter **[M]**. The old value is
in `pre/precision_pre_2026_12_23.pre`. The default of 1200 is Thomas Tram's decision
(2026-12-23). The comparisons with master in this note, except where they say otherwise, were made
with the cut at 400 in both.

## The perturbations

- The explicit Runge-Kutta driver made one pass over the state per earlier stage and copied it at
  every step. It now makes one pass per stage, and an accepted step swaps pointers. The tableau is
  still compile-time. The non-finite test is one call per vector.
- The last two stages of a step are at the same time, and an implicit evolver takes a whole
  Jacobian at one time. `perturb_tables_at_tau()` does not interpolate the background and
  thermodynamics tables twice in a row at the same tau.
- `FreeStreaming` tabulates l s_l/(2l+1) and (l+1) s_{l+1}/(2l+1) once per wavenumber. It replaces
  19 copies of the same loop in 10 files.
- delta_m, theta_m and their cold counterparts are computed for the sources, not at every
  evaluation of the derivatives.

## Lensing

exp(-l(l+1) sigma^2/4) is a recurrence in l across the nodes of a chunk instead of a call of exp()
for each. The factors of the recurrence are kept as their difference from 1. As plain factors the
rounding error of exp(-sigma^2/2) entered l^2/2 times: up to 1.2e-5 in the lensed C_l at
l_max = 10000, now 1e-8 (5e-12 against 8e-8 at 3000) **[M]**.

## Tried and dropped

- Splitting the cubic weights out of the background spline: no gain in three pairs of runs **[M]**.
- Chunks of 8 or 24 lensing nodes instead of 32: slower, and the same **[M]**.
- Blocking the integrals over q to reuse the table in cache: a repeated integral with its data in
  cache still costs 41 ms, so most of the time is arithmetic **[M]**.
- Link-time optimisation: not possible as long as `nonfinite.cpp` relies on being opaque **[C]**.
