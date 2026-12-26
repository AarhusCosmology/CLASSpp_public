# Spline weights for the line-of-sight integrals of the CMB

**Status (2026-12-26):** built as described, PR #567. Tags: `[M]` measured here, `[C]` the code says so, `[?]` open.

## Problem

At its defaults CLASS++ is faster than CAMB but has a larger posterior bias, and reaching CAMB's bias
took 1.2 times CAMB's run time. The time sampling was the largest single contribution found: it moves the
result by 0.060 sigma in LambdaCDM and by 0.078 with ACT and SPT. `[M]`

The number of samples is not the reason. Between tau = 207 and 604 Mpc CLASS++ has 291 of them and CAMB
about 126. `[M]` The rule is. The transfer functions are sums over the times at which the perturbation
module stores the sources, with the trapezoidal weights (tau_{i+1} - tau_{i-1})/2. `[C]` With the index i
as the variable of integration, the exact weight is dtau/di, and the trapezoidal one is

    dtau/di + (1/6) d^3 tau/di^3 + ...

CAMB's step is constant through recombination, so the extra term is zero, and a sum over a smooth peak
converges fast. Our step is `perturb_sampling_stepsize` times the time scale of the sources, so the extra
term is a relative error of order stepsize^2/6 that varies across the visibility function.

## Change

The CMB samplings integrate the natural cubic spline through the samples. The integral of a spline is
linear in the samples, so its weights are found once per time grid, by one tridiagonal solve
(`array_spline_integration_weights`, already used for the k integrals), and each transfer function
remains one dot product.

**The last interval stays trapezoidal.** It ends today, so its length is arbitrary. In a Brans-Dicke
model it was 3 Mpc after steps of 125 Mpc, and a spline through the last sample then had weights of +439
and -374 Mpc in the last two (trapezoidal: 64 and 2). They do not cancel, because the Bessel cut drops
the sample of today, and EE at l = 2 was off by 6.9e-3. With Omega_k = -0.3 it was 7.6e-3. With the
spline ending one sample earlier they are 2.0e-4 and below 6e-5. `[M]` The step decides whether this
happens: at 0.09 and 0.11 instead of 0.1 both models were fine.

The other samplings are unchanged. Those of number counts and galaxy lensing are evenly spaced. That of
the CMB lensing potential is logarithmic, but there the spline changed the error from 2.1e-4 to 2.3e-4:
other errors dominate. `[M]`

## Accuracy

Largest relative error against a time step 8 times smaller, before -> after `[M]`:

| | TT l < 30 | TT l >= 30 | EE l < 30 | EE l >= 30 |
|---|---|---|---|---|
| LambdaCDM | 1.1e-3 -> 5.7e-4 | 7.9e-4 -> 2.3e-4 | 1.2e-3 -> 1.2e-3 | 2.7e-4 -> 9.8e-5 |
| w0wa | 1.1e-3 -> 5.9e-4 | 8.1e-4 -> 2.5e-4 | 1.1e-3 -> 1.1e-3 | 2.7e-4 -> 1.8e-4 |
| Omega_k = 0.05 | 1.1e-3 -> 2.4e-4 | 8.1e-4 -> 2.2e-4 | 1.2e-3 -> 2.2e-4 | 2.7e-4 -> 1.1e-4 |
| Omega_k = -0.05 | 1.2e-3 -> 3.2e-4 | 7.5e-4 -> 2.2e-4 | 1.2e-3 -> 9.6e-4 | 2.7e-4 -> 7.1e-5 |
| Brans-Dicke | 1.1e-3 -> 2.2e-4 | 7.0e-4 -> 6.2e-4 | 6.2e-4 -> 2.0e-4 | 1.9e-4 -> 1.6e-4 |
| thawing gravity | 1.4e-3 -> 7.2e-5 | 5.8e-4 -> 2.3e-4 | 1.0e-3 -> 3.5e-4 | 2.7e-4 -> 2.2e-4 |
| tensors (TT to l = 100) | 8.3e-3 -> 8.2e-3 | 2.7e-4 -> 1.3e-5 | 1.2e-3 -> 1.2e-3 | 1.2e-4 -> 8.0e-5 |

What is left at l < 30 is mostly l = 2, for EE and tensor TT: their radial function is finite today, but
the Bessel cut drops that sample. TE at l = 2 gets worse, 6.1e-4 -> 1.2e-3 of sqrt(TT EE) in LambdaCDM,
because the old errors of TT and EE partly cancelled there. From l = 3 it improves (6.0e-4 -> 7e-6), and
at l >= 30 it goes from 6.2e-4 to 1.7e-4. Also run:
massive neutrinos, a fluid with w = -0.9, Omega_k = +-1e-6 and +-0.3, Newtonian gauge, isocurvature modes,
tau_reio = 0.12, vectors, nonminimal coupling, early modified gravity, a rolling scalar field and decaying
dark matter. In TT and EE none got worse by more than
16% (EE at l = 2 for vectors with Omega_k = -0.05: 9.0e-4 -> 1.04e-3).

**Abrupt steps inside the grid** do give single large weights, up to 220 times the trapezoidal ones and
negative, for a reionisation of width 0.01 or `reio_half_tanh`. They cancel, because the sources are smooth
there: the errors are 10 to 25% larger than before in the worst spectrum and smaller in others. `[M]`

## On the data

Largest bias, in posterior sigma, of any combination of cosmological parameters. S is the scatter of
Delta chi^2 over the draws. `[M]`

| | bias before | after | S before | after |
|---|---|---|---|---|
| Planck PR4, ACT lensing, DESI DR2: LambdaCDM, 160 draws | 0.138 | 0.113 | 0.41 | 0.46 |
| the same, w0wa, 112 draws | 0.145 | 0.121 | 0.41 | 0.45 |
| with ACT-lite and SPT-3G D1 lite: LambdaCDM, 110 draws | 0.177 | 0.122 | 0.51 | 0.30 |
| the same, w0wa, 110 draws | 0.178 | 0.123 | 0.52 | 0.34 |
| act_dr6.pre, the LambdaCDM draws with ACT and SPT | 0.106 | 0.095 | 0.33 | 0.27 |

S rises slightly without ACT and SPT: the old error cancelled part of another one there. In TT the
cosmic-variance distance to the reference went from 0.57 to 0.67 (96 draws, with the finite-difference
weights below).

The run time does not change: 490 ms before and after on one thread, median ratio 0.999 and 1.005 in two
runs. `[M]`

## Rejected

- **Halving the step.** It reduces the same error by 4, not by 15, and costs 60% more time together with
  the two other settings it was needed with.
- **dtau/di from finite differences on the index.** The same accuracy as the spline, to 0.001 in
  cosmic-variance distance, at steps of 0.05, 0.1 and 0.2 `[M]`. It needs a step that varies
  smoothly and rules for the ends.
- **Gauss-Legendre.** Its nodes are fixed by the rule, while this grid must also resolve reionisation and
  the late ISW effect, and it crowds them where the visibility function is negligible.
- **A spline of every integrand.** CLASS did that from April 2010. The trapezoidal rule became the default
  on 2010-12-01 (07dae0ac) and the spline was removed on 2011-01-01 for speed (ab9886ed): it needed one
  solve per (k, l).

## Tests

`unittests/source/transfer_time_weights_test.cpp`: TT and EE at l >= 10 against a five times smaller step,
and EE at l = 2 in a Brans-Dicke model, at a time step that the test chooses so that the last interval is
short. It fails with the trapezoidal rule and with a spline through the last sample. `[M]`

The level-2 comparison with master fails in 240 of 1512 scenarios, all with scalar modes and `lCl` output.
It is C_l^{T phi} at l = 2 alone, in every model but the scalar field, which passes: 3.2e-3 to 3.5e-3
between the versions, with a tolerance of 3e-3. In LambdaCDM, against a step 16 times smaller, master is
off by 3.0e-3 there and this version by 2.7e-4. `[M]`

## Left open

- **act_dr6.pre does not need `perturb_sampling_stepsize = 0.05` any more:** without it the bias is 0.096
  instead of 0.095 `[M]`. The table in its header, ACT-lite and SPT at two points, one of them with
  self-interacting neutrinos and DRMD, has to be measured again before the line goes.
- `perturb_sampling_stepsize = 0.2` would save about 60 ms but leaves 2e-3 in TT below l = 500.
- What is left of the bias is mostly the l sampling and the radiation streaming approximation: with
  `l_linstep = 20` and `radiation_streaming_trigger_tau_over_tau_k = 240` it was 0.072 in LambdaCDM,
  below CAMB's 0.083, on 96 draws and with the finite-difference weights.
