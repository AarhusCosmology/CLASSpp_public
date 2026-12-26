# HMcode at a tenth of the cost, without a coarser time grid

**Status (2026-12-26):** built as described. Tags: `[M]` measured here, `[C]` the code says so.

## Problem

With HMcode 2020 and lensed C_l to l = 3000, one thread, the non-linear stage took 550 ms of a run of
1 s; with Halofit it takes 8 ms. `[M]` CAMB was 1.5 times faster than CLASS++ with HMcode, and slower
with Halofit.

The first idea was the number of times: HMcode runs at every time of the perturbation sources, CAMB
at 30 redshifts. But of the 595 source times only 56 are evaluated, because the loop stops at z = 5.4
where k_NL exceeds the trusted k. `[M]` The cost was in each evaluation, 5 ms per time and spectrum:

| part | share `[M]` |
|---|---|
| 1-halo integral: 256 masses at each of ~340 k, each with two Si, two Ci, three trigonometric calls and a logarithm | 1/2 |
| sigma(R): 64 radii of the table, and those of the bisection for r_NL, each interpolating P(k) anew | 2/5 |

## What was done

1. **sigma(R) is a weighted sum** (`tools/sigma_integrals.h`). The spline integral is linear in the
   integrand (2026-10-27-spline-integration-weights-design.md), so P(k) is interpolated on the grid of
   the integral once per time, not once per radius. The radii of the table, 8 Mpc/h and 100 Mpc/h are
   the same at every time: their windows are computed once per run.
2. **r_NL by Brent's method** (`fzero_Brent`) from the table's estimate, to the same tolerance
   `hmcode_tol_sigma`, in place of the bisection.
3. **The NFW window is written with the auxiliary functions f and g of Si and Ci**
   (`nfw_window_integral`). Their oscillating parts combine, which leaves one sine and cosine beyond
   k r_s = 4 and no cancellation. The logarithms are computed once per halo mass.
4. **The 1-halo integral has its own wavenumbers**, `hmcode_p1h_k_per_decade` = 12 per decade. It is
   smooth in ln k; the grid of the perturbations resolves the acoustic oscillations. The logarithm of
   the integral is splined, on a grid that ends two steps past the last k needed, because the end cells
   of the spline are the least accurate.
5. **The heaviest haloes are left out** where together they are below 1e-12 of the integral at k -> 0.
   This replaces the cut at nu = 10, which HMcode 2020 did not use.

Items 1 to 3 change nothing beyond rounding and the tolerance on r_NL, and item 5 nothing visible.
Item 4 is the one approximation.

## Result

Median wall time of a run with lensed C_l to l = 3000 and HMcode 2020, one thread, Apple M3 Pro, on mains
power, six draws of a posterior, interleaved `[M]`:

| | before | after | CAMB 2.0.5 |
|---|---|---|---|
| LCDM | 1029 ms | 488 ms | 661 ms |
| w0wa | 1166 ms | 636 ms | 811 ms |

The non-linear stage alone: 547 to 50 ms (2020), 423 to 43 ms (2016), 1360 to 133 ms (2020 with
baryonic feedback).

## Accuracy

Largest change of P_NL over all z and k up to 20 h/Mpc, against the code before `[M]`:

| `hmcode_p1h_k_per_decade` | 2020 | 2020 with feedback |
|---|---|---|
| 8 | 5.2e-5 | 9.2e-5 |
| **12** | 1.6e-5 | 2.2e-5 |
| 16 | 8.7e-6 | 1.8e-5 |
| 24 | 2.1e-6 | 3.1e-6 |
| 200 | 1.8e-7 | 1.8e-7 |

(The rows up to 24 are against 200 per decade; the last one is 200 per decade against the code before.)

With P(k) to other k_max the change reaches 4e-5 below 20 h/Mpc. At larger k it is up to 1e-3 (7e-4
with feedback at 100 h/Mpc). That is the noise of the sum over 256 masses, in the code before as much as
in this one: the heavy haloes' windows oscillate from mass to mass there. With
`nsteps_for_p1h_integral` = 2048 the two codes agree to 4e-5 up to 100 h/Mpc. `[M]`

## Rejected: a coarser grid in time

Interpolating R_NL between fewer times would now save about 30 ms of 490 (an estimate: twenty
times instead of 56). It would need rules for the abrupt end of the correction at high z, for k_NL(z)
and for the earliest computed time, and it would add an error to P(k,z). The time loop is therefore as
before.
