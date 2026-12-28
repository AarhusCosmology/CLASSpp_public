# The numerical Jacobian and the iteration matrix as classes; ndf15 with an analytic Jacobian

**Status (2026-12-28):** built as described, on top of PR #591. Tags: `[M]` measured here, `[C]` the
code says so, `[?]` open.

## Problem

- `struct jacobian` held the matrix, its sparsity, the increments of the differences and the LU factors. Its
  fields were open to every caller, and it counted from 1. `[C]`
- radau5 used it by setting `use_sparse = 0` from outside and copying between counting from 0 and from 1. `[C]`
- ndf15 took no analytic Jacobian, though the neutrino density matrices have one and radau5 uses it. `[C]`

PR #591 has already taken out the grouping of columns.

## Change

Three classes in `include/numerical_jacobian.h` and `tools/numerical_jacobian.cpp`, all counting from 0:

- **`JacobianMatrix`**: the matrix, sparse until it has too many entries and dense from then on. It is filled
  column by column or, dense, at once.
- **`NumericalJacobian`**: the differences, with the increments they learn. It fills a `JacobianMatrix`. An
  analytic Jacobian fills the same matrix, so that nothing after it needs to know which it was.
- **`IterationMatrix`**: factorises 1 - h gamma J and solves, dense (`DenseLu`) or sparse (`sparse.h`).

radau5 uses the first two and keeps its two `DenseLu`, one real and one complex. The algorithm does not change.

**ndf15 honours two more options** that radau5 has: `EvolverOptions::jacobian`, then dense, and `error_norm`, for
the local error and Newton's iterations alike. The latter is part of the use case: the density matrices are
integrated in the RMS norm. `NeutrinoMatricesInput::ndf15` selects ndf15 there. It has no input parameter.

## Not done

- Sparsity in radau5: it would need a complex sparse LU, and its one user supplies a dense analytic Jacobian.
- A base class for the two solvers' matrices: they factorise different ones.
- A sparse analytic Jacobian: no caller has one.

## The use case: ndf15 for the neutrino density matrices

A throwaway version, 4 threads, other work on the machine, so times are good to some tens of per cent. `[M]`

| | N_eff | right-hand sides | LU | time |
|---|---|---|---|---|
| Standard, 30 momenta: radau5 at 1e-7 (reference) | 3.0439047 | 1923 | 268 | 4.3 s |
| radau5 at 1e-5 (the default tolerance) | 3.0439052 | 1357 | 224 | 2.1 s |
| ndf15 at 1e-5 | 3.0390202 | 229 | 45 | 0.5 s |
| ndf15 at 1e-7 | 3.0439620 | 444 | 70 | 1.4 s |
| ndf15 at 1e-8 | 3.0439051 | 652 | 88 | 1.7 s |
| ndf15 at 1e-6 with the differenced Jacobian | 3.0448781 | 6567 | 55 | 4.8 s |
| Standard, 50 momenta (the default): radau5 at 1e-5 | 3.0438936 | 1395 | 238 | 9.0 s |
| ndf15 at 1e-8 | 3.0438951 | 597 | 76 | 3.8 s |
| T_RH = 3 MeV, 30 momenta: radau5 at 1e-7 (reference) | 2.1364105 | 3206 | 298 | 5.9 s |
| radau5 at 1e-5 | 2.1364078 | 1838 | 260 | 3.8 s |
| ndf15 at 1e-7 | 2.1363859 | 962 | 134 | 2.9 s |
| T_RH = 1 MeV, inverted, 30 momenta: radau5 at 1e-5 | 0.2391092 | 4430 | 668 | 6.5 s |
| ndf15 at 1e-5 to 1e-7, orders up to 5 | | | | stopped at 60 s |
| ndf15 at 1e-6, orders 3 and 4 | | | | stopped at 25 s |
| ndf15 at 1e-6, order 2 | 0.2389866 | 1862 | 219 | 2.8 and 5.5 s |

Half of radau5's factorisations are complex, which cost about four times a real one.

- **Without a reheating** ndf15 is worth having: about 2.4 times faster on the default grid, for N_eff to 2e-6. It
  needs a tolerance 1000 times smaller, since its local errors add up to far more than its tolerance.
- **After a reheating** it is not. At 3 MeV it is no better at equal accuracy. At 1 MeV with the inverted ordering
  only orders 1 and 2 finish. That fits the flavour oscillations at the MSW resonance: BDF is stable for undamped
  oscillations up to order 2 only. The eigenvalues were not looked at. `[?]`

So radau5 stays the default. Whether the standard case uses ndf15 is a decision for a later PR, after Y_p, D/H and
the final spectra are compared as well, with `N_eff` in the tests.

## Tests

- The 95 runs of #591 (every model with ndf15, isocurvature with four starts), both versions built without
  `-ffast-math`: the same steps, rejections, evaluations, Jacobians and factorisations in every run. `[M]` With it
  the counts differ by rounding, 0.4% in LambdaCDM. CPU times agree to 2%. `[M]`
- `numerical_jacobian_test`: entries, the change from sparse to dense, rounding noise, and the iteration matrix.
- Robertson's problem with ndf15 and both Jacobians.
- The density matrices without a reheating: ndf15 at 1e-8 and radau5 at 1e-5 agree in N_eff to 1e-5 and in the
  final spectra to 1e-4.
