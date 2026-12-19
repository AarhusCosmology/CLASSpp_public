# Radau IIA of order 5 as a CLASS++ evolver (2026-12-18)

**Status 2026-12-18:** built on branch `evolver/radau5`, stacked on `bbn/neutrino-stage` (PR 538) as the second
step towards BBN after a low reheating. Thomas Tram asked for it the evening before and was asleep while it was
built, so the decisions below are the builder's, each with its reason. Evidence tags: [M] measured here, [C]
the code says so, [P] stated elsewhere and not re-measured.

**Status 2026-12-19:** decisions 4 and 9 changed by branch `evolver/radau5-rms-norm` (Thomas Tram asked for
both): the norm of the error is an option, and the step is kept only up to 1.2 times its length.

## Why

The third step is our own 3x3 density-matrix code for the neutrinos. It is a stiff system of about 540
equations whose right-hand side is an integral over all of them. fortepiano-opt, the faster FortEPiaNO prepared
by Steen Hannestad's group, ran into DLSODA's limits on exactly this system. DLSODA stalled at tolerances of
1e-7, and at 1e-6 with 40 to 60 momentum nodes, and its N_eff was 2e-4 off at 1e-6. So they wrote a Radau IIA
solver, after SciPy's. All of about 90 runs with it completed, and its N_eff moved by 3e-6 between tolerances
of 1e-4 and 1e-6 [P, their report of 17 December 2026]. CLASS++ needs the same method.

We had one. Commit e223b80b on `exprb-stiff-block` (27 August) ported Thomas's `evolver_radau5.c` from LASAGNA
for the decaying-neutrino background. That branch was never merged. Since then the evolver interface has
changed: the options are an EvolverOptions struct (#417) and the callbacks are FunctionRefs (#472).

## Decisions

1. **Port the August C++ code, not LASAGNA again.** It already carries two fixes that were measured on a real
   problem. The Newton increment is scaled by the state, not by W, which is zero on the first step. And the
   Jacobian is not recomputed after an error-test failure, since Newton converged there; the reference code
   recomputed it, and that cost 16630 Jacobians on the decaying-neutrino background [P, e223b80b]. The
   algorithm, the constants, the starting guess, the Jacobian and step reuse and the step-size rule are kept as
   they were.
2. **An analytic Jacobian is an option (EvolverOptions::jacobian, EvolverFeature::Jacobian).** Without it,
   radau5 differences derivs neq times per Jacobian with ndf15's numjac. In FortEPiaNO's low-reheating run that
   was 27,600 of 28,900 right-hand sides [P]. ndf15 and the others refuse the option rather than ignore it,
   like every other evolver-specific option.
3. **Its own dense LU, no LAPACK.** master has no LAPACK. The August port required it, through
   `CLASS_USE_LAPACK` from `exprb-stiff-block`, and refused to run without it. The wheels would then depend on
   a LAPACK; reference LAPACK is Fortran, and avoiding Fortran is the reason for step 3. fortepiano-opt
   measured its factorisations as negligible next to the right-hand side and its Jacobian. Without LAPACK its
   30-node run took 28 s instead of 22 s [P]. The LU here equilibrates the rows, then factorises with partial
   pivoting, row-major. The inner loop is contiguous so that it vectorises. It is written once as a template
   over double and std::complex<double>. If step 3 measures the factorisations as a real cost, LAPACK comes
   back as an option then.
   Since #542 (18 December) the template is `include/dense_lu.h`, which ndf15 and the shooting Newton
   use as well; radau5 fills shift * 1 - J into it and factorises.
4. **ndf15's error weights, max(|y_old|, |y_new|, abstol).** That is what EvolverOptions::abstol means for
   every evolver. The August port used abstol/rtol as the floor, which is Hairer and Wanner's
   atol + rtol |y|.
   **The norm of the weighted errors is an option since 2026-12-19** (EvolverOptions::error_norm,
   EvolverFeature::ErrorNorm): unset, the largest, as ndf15; rms_norm, the root mean square, as Hairer and
   Wanner's RADAU5 and fortepiano-opt. With the inverted ordering, after a reheating to 1 MeV, an MSW resonance
   makes the flavour coherences of a few momenta oscillate. In the max norm those few set the step: 9494
   steps against 233 with the normal ordering, and 609 in the RMS norm, for the same N_eff and Y_p to 1e-7
   [M]. The density matrices use rms_norm. The first step's estimate uses the same norm.
5. **Forward only.** EvolverOptionsCheck requires an output grid that reaches x_ini from below, so no CLASS++
   evolver integrates backwards. The direction logic of the port was dead code and is gone.
6. **Dense output passes the derivative of the collocation polynomial.** The August port passed f at the start
   of the step. A sample that falls on the end of a step gets the new y and f exactly.
7. **A non-finite stage or increment is a Newton failure.** The step shrinks, and if it never recovers the run
   stops at the step-size floor with an error. That is ndf15's behaviour (#495). StepMakesNoProgress guards
   against a step that no longer moves x.
8. **Not selectable through evolver_type.** Nothing in CLASS asks for it by name yet. Adding it to
   SelectEvolver would make it reachable from the perturbations, where it has not been tested.
9. **The step is kept, with its factorisation, while the proposed one is 1 to 1.2 times as long**
   (Hairer and Wanner's QUOT1 and QUOT2; fortepiano-opt keeps it below 1.2). Until 2026-12-19 the band was
   0.99 to 2, and a step cut short, to land on x_end or at the start of a leg, stayed short wherever the error
   allowed less than doubling: 28 steps of 1.9e-7 after the density matrices' leg ending at x = 35, and 526
   steps instead of 420 in Robertson's problem [M]. More factorisations, fewer right-hand sides: 12% fewer
   in the density matrices at T_RH = 1.5 MeV.

## Constants

T^-1 A^-1 T must be gamma in the first block and [[alpha, -beta], [beta, alpha]] in the second, where A is the
Butcher matrix of Radau IIA(5). With the port's row-major T and T^-1 this holds numerically, to rounding, with
gamma = 3.637834, alpha = 2.681083, beta = 3.050430, and T T^-1 = 1 [M, numpy, 2026-12-18]. The complex
system is therefore (alpha + i beta)/h - J, as in the code. SciPy orders the second and third columns of T the
other way round and uses alpha - i beta; the two conventions are equivalent.

## Verification (evolver_radau5_test)

| Check | Result | |
|---|---|---|
| Linear, eigenvalues -1, -1e3, -1e6, -10 +- 50i, to x = 0.3: global error at rtol 1e-4 / 1e-6 / 1e-8 | 1.2e-5 / 8.0e-8 / 1.0e-10, the stiff components damped to < 1e-12 | [M] |
| Dense output at 61 points, rtol 1e-9 | y 1.8e-11, y' 2.3e-8 (relative to 50 e^{-10x}) | [M] |
| Robertson to x = 40 against Hairer and Wanner's reference | 5e-12 at rtol 1e-8, numeric and analytic Jacobian; sum conserved to 1e-12 | [M] |
| Robertson to x = 1e5 against ndf15 at 1e-11 | below 1e-5 | [M] |
| Van der Pol, eps = 1e-6, to x = 2, rtol 1e-8, against ndf15 at 1e-12 | 3e-11 | [M] |
| Analytic Jacobian | fewer right-hand sides than numjac; same answer | [M] |
| An option it does not consume, and the Jacobian given to ndf15 | refused | [M] |
| A right-hand side that turns NaN | the run stops with an error | [M] |

**A reference that was wrong.** The value quoted for Van der Pol at eps = 1e-6 in the literature that the
builder remembered, y(2) = (1.706167732170483, -0.8928097010247975), is 3.5e-7 from where radau5, ndf15,
SciPy's Radau and LSODA all converge, (1.70616744, -0.89281002) [M]. The test uses ndf15 at 1e-12 instead.

**Cost against ndf15** on the same two problems (one thread, Apple M-series) [M]:

| problem, rtol | radau5: error, steps, f, LU | ndf15: error, steps, f, LU |
|---|---|---|
| Robertson to 40, 1e-4 | 3.7e-5, 62, 415, 68 | 8.6e-6, 138, 264, 48 |
| Robertson to 40, 1e-6 | 2.1e-10, 168, 1479, 64 | 4.3e-8, 256, 467, 62 |
| Robertson to 40, 1e-8 | 5.4e-12, 526, 5209, 82 | 3.2e-8, 403, 757, 83 |
| Van der Pol, 1e-4 | 7.0e-5, 328, 4001, 564 | 1.9e-4, 624, 1720, 199 |
| Van der Pol, 1e-6 | 3.7e-7, 1009, 11033, 1296 | 8.7e-6, 1241, 2894, 235 |

At a given rtol, radau5 spends more right-hand sides and is far more accurate. Its embedded estimate is of order
h^4 against the method's h^6 per step, so its controller is cautious, which fortepiano-opt also saw (its Radau
error was "far below the tolerance"). At rtol 1e-12, Van der Pol needs 23802 rejected steps and 9537 Jacobians.
Tolerances that tight are not what radau5 is for.

## Open

* LAPACK as an option, if the factorisations matter in step 3.
* Hairer and Wanner's predictive (Gustafsson) step controller, which RADAU5 uses by default and the port does
  not.
* Selection through evolver_type, once a CLASS module wants it.
