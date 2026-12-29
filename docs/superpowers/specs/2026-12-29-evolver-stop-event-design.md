# Stop events in the explicit evolvers, and inflation in ln a

**Status, 2026-12-29: implemented.** Labels: [M] measured, [C] read in the code.

## Why

The inflation module was the last user of `tools/dei_rkck.cpp`, an adaptive Cash-Karp integrator
over a given interval. It stayed because the evolvers integrate to a given x, while inflation
integrates until a condition on the state holds: aH, phi or a reaches a value, the expansion stops
accelerating, or the curvature of a mode is frozen. Calling an evolver once per small interval
instead was 2 to 2.5 times slower (2026-09-06 spec, section 8.2).

## The event

`EvolverOptions::stop_at` is a function of (x, y, dy) that is positive until the end. rkdp45 and
tsit5 evaluate it after each accepted step. When it is not positive any more, Brent's method finds
the length of the step at which it is zero, by repeating the step from its start. The state at the
end therefore has the accuracy of the steps and not that of the dense output, which is one order
lower. It costs about ten steps, once per integration.

`EvolverOptions::max_step` limits the step. Two zeros within one step go unnoticed, and a trial step
must not leave the domain of the potential.

ndf15, etd and radau5 refuse both options, like every option that an evolver does not use.

`fzero_Brent` has a second form that takes a bracket, which was its internal second half. It replaces
Ridder's method for the windows of the hyperspherical Bessel functions too. C_l change by at most 4e-9
[M: flat, closed, open, tensors, massive neutrinos].

## Inflation

The time is N = ln a, not conformal or proper time. The background is phi and ln(dphi/dN), with
epsilon = 4 pi (dphi/dN)^2 and H^2 (1 - epsilon/3) = 8 pi V/3:

    d ln(phi_N)/dN = -(3 - epsilon) (1 + V'/(8 pi V phi_N))

- The logarithm makes the tolerance a relative one for phi_N, which is tiny in small-field models.
- The modes are in units of the vacuum amplitude 1/sqrt(2k), so an absolute tolerance is right for
  them: a relative one takes tiny steps wherever a component of an oscillation crosses zero.
- phi_N > 0 is required, as before (dV/dphi < 0 is checked).

Rejected: conformal time, in which a diverges at a finite time that a trial step can pass.

## Parameters

| Parameter | Before | Now |
|---|---|---|
| `primordial_inflation_tol_integration` | 1e-3, almost without effect | 1e-6, controls the steps |
| `primordial_inflation_bg_stepsize` | 0.005, the step of the background | 0.1, the longest step, in e-folds |
| `primordial_inflation_pt_stepsize` | 0.01 | gone |

A mode that is left at k/aH = 1/50 is (1/50)^2 = 4e-4 off in P(k): this was most of the old error. Both
spectra fall towards their constant value as 1 + (k/aH)^2, exactly in de Sitter space, so the result is
divided by this factor. What is left is of the order of the slow-roll parameters times 4e-4.

Rejected: following the modes to k/aH = 1/500. It is as accurate, but needs 2.3 more e-folds of
inflation after k_max. A potential given by its Taylor expansion only has to be right in the observable
window, and 5 of 116 random models that ran before were refused (review of 2026-12-29).

An input that sets `primordial_inflation_tol_integration = 1e-5`, which was tighter than the default, is
now looser: for monodromy with f = 2e-3 the error is 5e-3 instead of 6e-4. Remove the key, or lower it.

## Measured, 2026-12-29 [M]

- Both versions at tight settings agree to 7e-8 where phi_pivot = 0 (inflation_V, inflation_H), and
  to 3e-5 for inflation_V_end, whose old integration stopped approximately at its target. Axion
  monodromy: 4e-7 at f = 0.02 and 2e-6 at f = 0.01.
- At the defaults P(k) is within 2e-5 of the converged one, 5e-5 with ln_aH_ratio = auto. It was
  4e-4. For f = 2e-3 in monodromy it is 1e-4 (was 6e-4).
- CPU time of the primordial module at 500 k per decade: 0.92 -> 0.30 s (inflation_V), 0.68 -> 0.26 s
  (inflation_H), 0.94 -> 0.28 s (inflation_V_end); monodromy f = 0.01 at 200 per decade 0.56 -> 0.17 s.
- For f < 1e-3 the largest scales depend on `primordial_inflation_attractor_precision_initial`
  (default 10%), to 3e-3 to 2e-2 at f = 5e-4. This was so before. With a precision of 1e-6 the
  integration converges to 2e-8.
