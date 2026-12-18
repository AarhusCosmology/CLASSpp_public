# One dense LU for CLASS++ (2026-12-18)

**Status 2026-12-18: built on branch `evolver/dense-lu`, off master.** Thomas Tram asked whether radau5's LU
(PR #540) beats ndf15's at every size, so that it can replace it, and preferred no LAPACK unless the gain were
large. Evidence tags: [M] measured, [C] the code says so.

## Why

CLASS++ had two dense LUs: ndf15's Crout routine (`ludcmp`/`lubksb`, real, 1-indexed row pointers), used by
ndf15's dense path and the shooting Newton, and the `DenseLu` template that radau5 brought in #540 for its real
and complex systems. One routine is less to maintain, and `DenseLu` is the faster one.

## Measurements

One core, Apple M3 Pro, random dense matrices with a diagonal shift, both routines in the same build [M]:

| n | 2 | 3 | 5 | 8 | 12 | 20 | 30 | 50 | 80 | 120 | 200 | 319 | 543 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| factorisation, Crout / DenseLu, without -ffast-math | 1.9 | 1.1 | 1.1 | 1.4 | 1.6 | 1.8 | 2.0 | 2.3 | 2.7 | 3.2 | 3.3 | 3.6 | 4.3 |
| the same with -ffast-math | 2.2 | 1.0 | 1.0 | 1.2 | 1.4 | 1.4 | 1.6 | 1.7 | 1.6 | 1.8 | 1.8 | 2.1 | 2.1 |
| solve, lubksb / DenseLu (both builds) | 0.9 | 0.9 | 0.9 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 |

The backward errors are the same, 1e-16. At n = 543 Accelerate's dgetrf takes 0.9 ms against 9.8 ms here: ten
times faster, but in the density-matrix stage, the largest dense system in CLASS++, the factorisations are 5%
of a run [M], so LAPACK would gain about 4%. Not worth a dependency (Thomas's criterion).

## Decisions

1. **`include/dense_lu.h`, header-only, a template over the entry type** (double and std::complex<double>). The
   caller fills the matrix, calls Factorise, then Solve. Rows equilibrated, partial pivoting, right-looking
   elimination with a contiguous inner loop.
2. **ndf15's dense path and the shooting Newton use it; `ludcmp` and `lubksb` are deleted.** The shooting
   Newton's arrays are indexed from 0 now.
3. **An exactly singular matrix stops the run.** Crout replaced a zero pivot by 1e-20 and went on, and the
   shooting Newton did not check its return value. ndf15 already stopped when Crout found a zero row.
4. **Its own pull request off master**, not in the low-reheating stack: it is complete on its own. radau5 (#540)
   moves to this header when the stack next merges master.

## A/B against master (7048bb30), one build directory, -ffast-math, 2026-12-18 [M]

Master is deterministic (two runs agree to all digits). Branch against master:

| case | lensed C_l (TE against sqrt(TT EE)) | other |
|---|---|---|
| LCDM, tCl pCl lCl mPk | 1.5e-6 | P(k) 1e-5, background 1e-12 |
| YHe = network | 1.8e-6 | BBN history 9e-8 |
| one massive neutrino, 100*theta_s (Brent) | 1.7e-6 | P(k) 8e-6 |
| Omega_dcdmdr and 100*theta_s (Newton, two unknowns) | 2e-4 | master moves as much between its default and tightened shooting tolerances (1-2.5e-4) |

All 92 unit tests pass, among them the new `test-dense-lu` (small exact systems, pivoting, rows 1e12 apart,
singular matrices, random real and complex systems to n = 200 with backward errors below 1e-14).
