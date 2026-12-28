# Sign-switching Lambda with PPF perturbations; the PPF closure as a component (2026-12-16)

**Status 2026-12-27:** the integrator could step over the switch at the default tolerance (P(k) up to 2.4% off at eta = 20 and
10% at eta = 200, #586). The integration now stops every 1/eta within 6/eta of it, which leaves 1e-5 and 3e-4 [M]; the tighter
tolerance of the brute-force settings below is no longer what makes P(k) right.

**Status 2026-12-16:** built on branch `species/sign-switching-lambda-ppf`. It replaces the perturbation part of
`2026-11-28-sign-switching-lambda-design.md`: "Lambda_s has no perturbations", the late-ISW kick called the boundary
term of a true step, and the synchronous-only restriction. The background of that spec is unchanged. Evidence tags:
[M] measured here, [C] the code says so, [P] the literature says so, [?] not checked. Harness:
`benchmarks/sign_switching_lambda/` (each script with its `.out`). Unless said otherwise, measurements use eta = 200,
background step 5e-4, tol_perturb_integration 1e-5, fixed 100 theta_s = 1.04110 and one 0.06 eV neutrino.

## What was wrong

The continuity pressure, p = -rho - (1/3) d rho/d ln a, conserved the background. The perturbations were not
conserved: Lambda_s was unperturbed in the synchronous gauge, while around the switch rho + p != 0. Its perturbed
continuity equation, delta rho' = -3aH(delta rho + delta p) - (rho + p)(theta + h'/2), then fails by -(rho + p) h'/2
[C]. The Einstein equations that CLASS uses disagree with each other there, with two consequences.

- **A late-ISW kick that the potentials do not have.** phi and psi change by -0.5% across +-5/eta at z_t = 1.2, as
  much as their smooth drift on either side, and the same with p = -rho [M] (`potentials_across.out`). The kick came
  only from the (a'/a)' alpha term of the T0 source's phi' = eta' - (a'/a)' alpha - (a'/a) alpha', with alpha' from
  the traceless equation, which misses the matching jump of alpha. Against p = -rho, the kick raised TT at l = 2 by
  114% at z_t = 1.2 and 29% at z_t = 1.7 [M] (`boundary_term.out`).
- **Matter growth.** h' comes from the 00 constraint, ~ 1/aH, so it jumped at the switch, and with it
  delta_cdm' = -h'/2. From z_t + 2 to today, delta_cdm(k = 0.1/Mpc) fell short of the background's growth factor D
  by 9.1% at z_t = 1.2, 4.5% at z_t = 1.7, 2.2% at z_t = 2.5 and 1.6% at z_t = 3, against LambdaCDM's own 0.19%
  [M] (`growth_scan_old.out`). sigma8 was 9.0%, 4.3%, 2.0% and 1.3% low.

A code that changes rho_Lambda only (p = -rho, as a sign function in class_public's Lambda does) has the same
perturbation equations: its P(k) equals the old species' to 7e-8 [M] (`boundary_term.out`). It shares the growth
deficit but has no kick. The papers say that the perturbation equations are those of LambdaCDM with the new H(z)
(2307.10899) [P]. The World Cup's code is not public, so whether it differs is [?].

## Why PPF

In General Relativity no Lambda_s without perturbations is consistent where rho + p != 0, so it needs a closure.

- **A fluid** needs a sound speed. Its equations divide by rho (w = p/rho is infinite where rho crosses zero at z_t)
  and by 1 + w (zero away from the switch) [C].
- **PPF** (Hu & Sawicki 0708.1190; Fang, Hu & Lewis 0808.3125) needs neither. It reads rho + p, p and p' only, never
  divides by rho, and is already the closure for a fluid with w crossing -1. On scales larger than ~ aH/c_Gamma the
  component comoves with the rest of the universe, which fixes the super-horizon behaviour without a free choice;
  inside, it is smooth.
- **Rejected: Lambda_s in the gravitational action** (VCDM, a type-II minimally modified gravity, 2402.07716). It
  realises "no perturbations of Lambda_s" consistently, at the price of a preferred time slicing and a modified 0i
  equation. It is no more physical than a fluid here, and it would need the gravity seam.
- **Rejected: keeping Lambda_s unperturbed** with a boundary term written explicitly. The kick it would add has no
  counterpart in the potentials (above).

## What was built

**`PpfComponent`** (`species/ppf_component.{h,cpp}`), an interface next to `BaseSpecies`. It is found by
`FindPpfComponent` as `ModifiedGravity` is found, and there can be at most one (severe), since PPF is defined relative
to the rest of the universe. `Close()` is the former `PpfFluid::ComputePpf`, written on the component's (rho, p, p')
instead of w. `PpfFluid` and `SignSwitchingLambdaSpecies` implement `ComputePpf` by reading their Gamma and background
and calling it. The workspace fields `*_fld` became `*_ppf`, and the module resolves "the PPF component" instead of
the fluid. The PPF fluid moves by at most 5e-7 in P(k) and 1e-8 in the C_l, in both gauges [M]
(`ppf_fluid_regression.out`).

**The sign-switching Lambda** registers Gamma and is a PPF component, with the transition scale (c_Gamma k/aH)^2 cs2
at cs2 = 1, as the fluid's default. The new key `c_gamma_over_c_lambda` (default 0.4; in table form
`Lambda.c_gamma_over_c`) sets c_Gamma. The Newtonian gauge is allowed again.
- **The explicit evolver.** The species keeps rkdp45, which it gets by default. The reason is structural: the closure
  caps Gamma's stiffness at aH (1 + X_max), and rho + p <= 0 for Lambda_s, so Gamma's coupling through alpha adds a
  growing mode, never a stiff one. The benchmark is below.
- **Its range checks reject a point instead of aborting** (`class_test`, STYLE.md 8): `z_switch_lambda`,
  `eta_switch_lambda` and `c_gamma_over_c_lambda`. The first two were severe before.
- **Exclusions.** Only one species may use PPF, so a fluid next to Lambda_s needs `use_ppf = no`. Before, that pair
  ran. A species that modifies gravity cannot be combined with Lambda_s either. Both messages name the species
  involved.
- **The total velocity.** Lambda_s now enters t_tot (vTk output) like any species with perturbations. Near the switch
  its rho + p is negative, and where the total rho + p crosses zero, t_tot diverges: for z_t below ~1.8 at the default
  eta, below ~4 at eta = 200 [M]. explanatory.ini says so.

**The stiff regime is quasi-static instead of zero.** Gamma' = aH [S/(1 + X) - (1 + X) Gamma], with X = (c_Gamma
k/aH)^2 cs2, is too stiff for an explicit method at large X. The old closure set Gamma = Gamma' = 0 above
X_max = c_gamma_k_H_square_max (1e3). At a sharp switch aH jumps, by 14% at z_t = 1.7, so modes near X_max left the
cut in the middle of the switch, with y = 0 and a large S. That broke two things:
- **ndf15 failed** with a step-size underflow at x ~ 9.9e3 Mpc: at z_t = 1.5 with eta = 200 and tol 1e-5, with
  massless neutrinos at the default tolerance, and with X_max = 10 at eta = 100 [M]. Gamma' jumped from 0 to
  aH S/(1 + X) while Gamma was 0.
- **P(k) moved by 1.1e-3** at k ~ 0.02/Mpc between X_max = 1e3 and 1e4 (z_t = 1.5, rkdp45) [M]. A first C2 taper of
  the cut fixed ndf15, but halving the background step at eta = 20 still moved P(k) by 1.2e-3. Out of equilibrium,
  Gamma' ~ aH S/(1 + X) is 1e-3 of the PPF momentum, where at equilibrium it nearly vanishes.

Now the closure takes Gamma_qs = S/(1 + X)^2 for X > X_max, and in the synchronous gauge it is solved together with S,
since S = S_0 - B Gamma through alpha. The evolved variable y follows it there (y' = Gamma_qs', from the S' that the
closure already computes), so it leaves the stiff regime in equilibrium. Between X_max/2 and X_max the closure's
Gamma moves from y to Gamma_qs with a C2 step w(X), and everything is continuous. The closure uses Gamma_c = w y +
(1 - w) Gamma_qs with its true derivative. PPF defines delta rho and theta from the Einstein equations for any
Gamma(tau), so those, the Einstein equations and the spectra stay consistent. delta p is the exception: it
differentiates the theta formula after Gamma's own equation was put in, which holds for X < X_max/2 only. Between
X_max/2 and X_max the component's Euler equation is therefore off by O(1/X) of its small momentum. delta p reaches
only h'' under tight coupling and the output columns [C]. For X < X_max/2 nothing changes.

**Bundled fix: the PPF fluid's rho + p was counted twice** in `rho_plus_p_tot`. The fluid's tally already held it,
`ComputePpf` subtracted it once for "the rest", and the module then added it again. Only the total-velocity source
`t_tot` read the sum afterwards. For w = -0.9 that source was 6.5% below that of the same fluid without PPF
(cs2 = 1, which PPF follows), against 5.6e-5 now [M] (`theta_tot_check.out`). A dead first assignment of the same
source, overwritten two lines later, was removed with it [C].

## Measurements

**The two gauges agree**, to LambdaCDM's own floor: TT 7.2e-5 and EE 1.0e-4 in the unit test (unlensed, z_t = 1.5),
and lensed TT 7.7e-5 at every z_t from 1.2 to 10, <= 1.9e-5 at l <= 30 [M] (`ppf_spectra.out`).

**On super-horizon scales the potentials jump as the separate universe says.** Phi = -zeta (1 - X_su) with
X_su = (H/a) int_0^a da'/H gives dPhi/Phi = -0.2374, -0.0882 and -0.0232 across +-5/eta at z_t = 1.2, 1.7 and 3
(`separate_universe.out`). phi at k = 4.5e-5/Mpc jumps by -0.237, -0.0881 and -0.0232 [M] (`ppf_potentials.out`).
Inside the horizon the jump falls off: -0.029 at k/aH = 4.8, about 0 at k/aH = 49 (z_t = 1.7).

**Matter follows the growth factor.** delta_cdm against D is off by -1.6e-3 to -2.5e-3 for z_t = 1.2 to 3, as
LambdaCDM's own -1.85e-3 (and -4.1e-3 at z_t = 6, from z = 8 where radiation still matters) [M]
(`growth_scan_ppf.out`). sigma8 = 0.970, 0.866, 0.832 and 0.824 at z_t = 1.2, 1.7, 2.5 and 3, against the old
species' 0.883, 0.829, 0.815 and 0.813.

**Spectra** (unlensed TT, ratio - 1 at l = 2 and 10; `ppf_spectra.out`), against p = -rho and against the old species:

| z_t | PPF / (p = -rho) | PPF / old | chi2 of PPF against p = -rho (lensed TT, cosmic variance) |
|---|---|---|---|
| 1.2 | -0.231, -0.102 | -0.641, -0.569 | 3.8 |
| 1.7 | -0.112, -0.043 | -0.313, -0.234 | 1.7 |
| 2.5 | -0.055, -0.016 | -0.098, -0.073 | 0.7 |
| 3 | -0.038, -0.010 | -0.047, -0.041 | 0.5 |
| 6 | -0.007, -0.002 | +0.004, -0.002 | 0.04 |

EE, phi-phi and P(k) now move too: by 5%, 6% and 9% (max) against p = -rho at z_t = 1.7. The conserved TT lies below
p = -rho. The reason: without the jump, the potentials of p = -rho (and of the old species) decay more after the
switch, from 1.015 at z = 1.6 to 0.766 today against PPF's 0.930 to 0.752 (super-horizon, relative to z = 4) [M]
(`late_potentials.out`). The missing jump came back as late decay, nearer to us, and that projects more strongly
onto l = 2.

**c_Gamma matters at the lowest multipoles only.** From c_Gamma = 0.2 to 0.8, TT at l = 2 moves by +3.8% and -1.3%
relative to 0.4, at l = 10 by -1.5e-3 and +3.8e-4, and EE by < 3e-3 [M] (`ppf_cgamma.out`, z_t = 1.7). Cosmic
variance at l = 2 is 63%.

**Convergence.**
- **In eta:** doubling eta from 25 to 400 (brute-force settings) moves TT at l < 30 by 2.8e-4, 1.4e-4, 1.4e-4 and
  5e-5, against 1.3e-2 to 7.5e-4 for the old species [M] (`tt_sharp_ppf.out`).
- **Background table at the default eta = 20:** halving the step moves no C_l, P(k) or distance by more than 1.5e-5
  for z_t = 1 to 8 [M] (`eta_scan_ppf.out`, `ppf_numerics.out`).
- **The brute-force recipe** (z_t = 1.5): a finer source step, tol 1e-6, a finer background table or ndf15 moves the
  switched spectra no more than LambdaCDM's, to 1e-5 [M] (`recipe_ppf.out`). The old species missed this in P(k) by
  1e-4.
- **Massless neutrinos:** the old species' 1.5e-3 dependence of phi-phi and P(k) on the source step is gone (4.2e-5
  and 2.7e-5, LambdaCDM 1.7e-4 and 4e-7) [M] (`massless_source_step_ppf.out`).
- **X_max:** P(k) moves by <= 3.6e-6 and TT by <= 1e-7 between X_max = 1e3 and 1e5 (rkdp45). Under ndf15 it moves by
  <= 5.4e-5, which is ndf15's own noise. The w0wa fluid moves by 4e-8 [M] (`ppf_numerics.out`).

**Evolver.** At the default tolerance rkdp45 is as close to ndf15 at tol 1e-6 as ndf15 at the default tolerance is:
TT 3.9e-5, 2.1e-6 and 1.4e-6 of its peak at z_t = 1.2, 1.7 and 3, P(k) <= 3e-5, against ndf15's 7e-5, 2e-5, 7e-6 and
5e-5. It is also 30% faster, so the species keeps `SupportsExplicitPerturbationEvolver` [M] (`ppf_evolver.out`).

**Cost.** A default run takes 0.186 s against LambdaCDM's 0.156 s (+19%; the old species cost +4%), and the
brute-force recipe 0.233 s (+49%; was +30%) [M] (`recipe_ppf.out`, on mains power, 8 threads). The w0wa PPF fluid
costs +15% over LambdaCDM. X_max = 100 would save 6% at errors <= 3e-6, but X_max is shared with the fluid and was
not changed.

## Interface findings

- Composition worked: a species becomes a PPF component with the interface and four small overrides (the Gamma
  index, its derivative, copying it across approximation switches, output). The closure needs nothing from the
  species but (rho, p, p') and Gamma.
- A homogeneous species with rho + p != 0 and no perturbations breaks the conservation of the perturbations. Nothing
  checks this generically [?]. A check on Rho, P and the perturbation layout would find it.
- The PPF stiffness cut assumed that X changes slowly. A sharp feature in aH broke that assumption, and continuity
  of the closure is what ndf15 needs.

## Verification

- `unittests/species/sign_switching_lambda_test.cpp`: the background checks, unchanged; the source-sampling
  convergence at eta = 200 (TT 9.2e-4 against LambdaCDM's 9.4e-4); the Newtonian gauge against the synchronous one
  (instead of the refusal); and the refusal of a second PPF component.
- `python/test_class.py`:
  - matter follows D through the switch, to LambdaCDM's residual within 1e-5;
  - the super-horizon jump equals the separate universe's (9e-4 of the jump at h = 0.6766);
  - ndf15 completes at the sharp recipe and agrees with rkdp45 to 1.2e-5 in TT, and P(k) moves by 3e-6 between
    X_max = 1e3 and 1e4 (1.1e-3 with the cut);
  - `c_gamma_over_c_lambda` and its table form agree, and bad values of the three keys reject the point;
  - the PPF fluid's t_tot against the cs2 = 1 fluid (the bundled fix).
- ctest: 91/91 pass. Python suite: 224 passed, 3 failed. The same 3 reference comparisons fail on master locally.
