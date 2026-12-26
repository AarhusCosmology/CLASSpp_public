# The Newtonian gauge for the species that refused it (2026-12-26)

**Status 2026-12-26:** built on branch `species/newtonian-gauge` for issue #136: Type 3, DRMD, the ultralight axion,
NEDE, `dcdm_wdm`, `dcdm_wdm_dr` and inverse decays (`dr_representation` psd, exact and reduced). Two refusals stay:
the relaxation-time proxy, on purpose (below), and the scalar-tensor species, which need their own Einstein equations
and have their own issue. Evidence tags: [M] measured here, [C] the code says so, [D] derived here (sympy), [P] the
literature says so. Harness: `benchmarks/newtonian_gauge/`. Unless said otherwise, a gauge difference is
max |Newtonian/synchronous - 1|, P(k) from k = 1e-4/Mpc.

## A scalar field needs no shear

The stress-energy loop calls every species once. In Newtonian gauge the scalar field rebuilt psi from the total shear,
so it had to come after every species with shear. `active_species` was sorted for that, and a scalar field inside a
composite would have broken it.

psi cancels [D]. The energy density of a scalar field depends on its derivative along proper time,
delta_phi' - phi' psi. The state since #348 is q = delta_phi' - phi' (psi + 3 phi_N), so this is q + 3 phi' phi_N:

    delta_rho = [(1 - 2 beta) phi' (q + 3 phi' phi_N)/a^2 + V' delta_phi]/3,   delta_p with -V'.

The code added phi' psi to get delta_phi' and subtracted it again a few lines later. No species reads the running
totals now; the sorting, its `dynamic_cast` and the per-species update of the shear are gone. Output moves by up to
4e-5, the integration tolerance, and the run time does not change [M].

Rejected: sorting composites by "contains a scalar field" (fails for a composite whose scalar field has a sibling with
shear), and a separate shear call per species (an extra virtual call per species, measured as too expensive before).

## Type 3, and three errors in its synchronous equations

The momentum exchange is fixed by conservation of the total momentum of CDM and field, Q' + 4aH Q = k^2 delta_p, with
Q = [k^2 phi' delta_phi - 2 beta phi'^2 theta_c]/(3a^2) + rho_c theta_c [D]:

    theta_c' = -aH theta_c + k^2 psi + 2 beta {W (k^2 delta_phi - 2 phi' theta_c) - k^2 phi' phi_dot
                - 3aH phi'^2 theta_c}/(3a^2 rho_c - 2 beta phi'^2),    W = a^2 V'/(1 - 2 beta),

with phi_dot = delta_phi' - phi' psi. It is gauge covariant as it stands [D], so both gauges use one function. The
synchronous code differed in three places [C]:

| | was | P(k) moves, beta = -0.5 / -100 [M] |
|---|---|---|
| denominator | 3 rho_c a^2 - 2 beta phi'^2/a^2 (an a^2 missing against the numerators) | 8% / 11% |
| phi_dot term | an extra factor phi' | 1.9% / 3.0% |
| V'' in the Klein-Gordon equation | not divided by 1 - 2 beta, as V' is in the background | 0.2% / 0.4% |

In total P(k) moves by 3.7% and 6.7%, and C_l^TT by up to 2.7% (l < 20, beta = -0.5). The first two were in the code the port
followed (branch `CoupledQuintessence`, 2016) [C]. Eq. (dP_type3_pert) of arXiv:1604.04222 has neither error, but it
leaves out the terms in theta_c, which conservation requires; P(k) moves by 0.25% at most without them, and the
gauges then disagree by order one at k = 1e-4/Mpc [M]. At beta = -0.5 each of the four errors, put back alone, raises
the gauge difference of P(k) at k < 0.01/Mpc by a factor 30 or more [M]. Agreement now: 1e-4 in C_l and 5e-4 in P(k) for beta from -1e4 to 0.1 [M].

## Ultralight axion and NEDE

Before its switch the axion evolves q like the scalar field. The matching to the effective fluid (2201.10238) is
written in a synchronous gauge, any of them. A Newtonian run uses the one that is comoving with the total momentum at
the switch, alpha = theta_tot/k^2, and shifts the result back.

- **The background table.** The columns phi and phi' become 0 at the switch, and the table's spline spread that over
  the interval before it (0.01 in ln a). In synchronous gauge the source h' phi' is small and hid it. In Newtonian
  gauge phi' psi is not small, and P(k) was wrong by a factor 5. The perturbations read the field and the fluid's w
  and c_a^2 from the private solution now. This helps the synchronous gauge too: for 1e-25 eV, P(k) changes by 2e-4
  between switches at m/H = 10 and 30, against 4e-3 before [M].
- **The step of H.** At the switch rho steps to rho_ef, and H by 1e-3 of itself. Every Newtonian density contrast holds
  the shift (d ln rho/d ln a) aH alpha, which must step with it, and so does phi. The axion adds the step of phi to
  `PerturbSwitchContext::phi_step`. The module applies it to every species without naming one: a step of phi is an
  impulse of phi', which they all feel through `metric_continuity`, so their response is the difference of two
  evaluations of their own equations. P(k) at k < 0.01/Mpc went from 3% to 1e-3 [M]. The first attempt at this
  diagnosis failed, because the table error above was 100 times larger.

- **How well the switch matches.** The axion's density, pressure and H at the switch come from its own solution, and
  h' = 2 (k^2 - 3K) alpha in the comoving slice follows from the Einstein equations [D] instead of from differences of
  large terms. For 1e-27 eV and Omega = 0.02, P(k) at k < 0.01/Mpc agrees to 2e-4 [M]. For Omega = 0.1 the gauges differ
  by up to 3e-2 in TT at l < 20 and 5e-2 in P(k) at k < 0.01/Mpc (1e-27 and 1e-29 eV, switches at m/H = 10 to 100) [M].
  A later switch does not always help: the background table then resolves the oscillation worse, and
  `back_integration_stepsize = 1e-3` brings P(k) to 3e-3 or better in all but the latest switch at 1e-29 eV (2e-2) [M].
  The synchronous TT itself moves by up to 4e-2 between switches at m/H = 10 and 30 [M].

NEDE's junction conditions are covariant: a shift alpha adds alpha to the delay. What was left came from the start.
alpha used (aH)^2 delta_rho/(rho_r + rho_m) for a^2 delta_rho, which leaves out dark energy, 10% of H^2 for NEDE's
vacuum energy when the last modes start. TT at l < 20 went from 1.1e-3 to 2.7e-4 [M].

## Decays and energy exchange

- **The comoving matter density** is delta_rho - rho' theta/k^2. It assumed rho' = -3aH(rho + p). In Newtonian gauge
  that made P(k) at 1e-4/Mpc wrong by a factor 3 for `dcdm_dr` with Gamma = 100 km/s/Mpc, on master. The interacting
  dark energy had the same problem, documented as 70%. `StressEnergyContribution::rho_prime_excess`, proposed in
  `2026-11-28-interacting-dark-matter-dark-energy-design.md`, holds rho' + 3aH(rho + p). Now 7e-5 and 5e-6 [M].
- **`dcdm_wdm`, `dcdm_wdm_dr`.** The decays run on proper time, J (delta + psi), and a moving parent injects a dipole,
  -theta/(3k) [(q/eps) J + (eps/q) dJ/dln q] [D]. It needs dJ/dln q, tabulated in Newtonian gauge only. dJ/dln q had
  the pdf of the grid's outer edges where J has open cells, so sum dq q^2 eps g, which is -3(rho + p), was off by 25%
  near the start and 15% today [M]. That was 23% in P(k) at 1e-4/Mpc, and 2e-4 in synchronous gauge. What is left
  shrinks with `momenta_bins`: at v = 0.3 and k >= 5e-4/Mpc, 2e-4 at the default 96.
- **Inverse decays.** The linearised collision operator is covariant. What was missing is the lapse, psi df/dtau per
  bin, and the shift of the initial conditions, alpha (df/dtau + aH df/dln q). The background publishes df/dtau per
  bin, in Newtonian gauge only, where its own right-hand side reads it back, so the kernel runs no extra time.
  phi agrees to 3e-6 at Gamma = 1e3 (3e-4 to 1e-2/Mpc), against 9e-4 without the lapse term, and to 1e-5 - 2e-4 at
  Gamma = 1e5 with 123 daughter bins (0.001 to 0.1/Mpc; 2e-4 - 4e-3 with 62) [M].

**Decay radiation** did not know what it receives: its parent added the energy in its own BackgroundDerivs. It has a
background slot for it now, which its composite fills, and rho', p' and the shift of the initial conditions read it. The
derivative of the total pressure was off by up to a factor 2.3 for decays on master and agrees with the finite
difference of p_tot to 3e-4 [M]. It enters the N-body gauge and the PPF fluid. The N-body-gauge density contrasts of
species that exchange energy use rho_prime_excess too; they differed between the gauges by factors 5 to 40 [M]. The
total density in that gauge divided its shift by a density with Lambda in it and delta_rho by one without. The kernel's
rates of inverse decays are tabulated when the output needs them (`NeedsExchangeRates`): in synchronous gauge without
k_output_values or the N-body gauge, p_tot' still leaves the collisions out.

**The proxy stays synchronous.** Its relaxation pulls every species to one density contrast. A time shift adds
alpha rho'/rho to a contrast, which differs between species that exchange energy, so the closure is a different model
in every gauge. It could only be run in Newtonian gauge by carrying alpha along and transforming the synchronous
equations, which tests nothing.

## Guards

Two combinations are refused. NEDE with isocurvature modes in Newtonian gauge: C_l^TT was off by 40% at l < 20 for cdi at
the default tolerance, and by far more for niv [M]. The axion or NEDE with interacting dark energy, in either gauge:
that sector closes the budget and is built last, so the field's background was solved without its dark matter, 1% to
8% in the spectra on master [M].

`SupportsNewtonianGauge()` is gone: no species returned false any more. `unittests/species/gauge_invariance_test.cpp`
compares phi, P(k) and the N-body-gauge density contrasts between the gauges for fourteen models, and p_tot' with the
difference of p_tot, in 9 s. With the fixes undone one at a time (the energy exchange, the step of phi, the starting
alpha, the dipole) it fails for the models each of them concerns.
