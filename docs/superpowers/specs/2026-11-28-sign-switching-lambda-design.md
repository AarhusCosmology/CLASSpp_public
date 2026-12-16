# Sign-switching cosmological constant (Lambda_s CDM) (2026-11-28)

**Status 2026-12-16:** the perturbations described here were not conserved and are replaced by those of the PPF
closure; see `2026-12-16-sign-switching-lambda-ppf-design.md`. Wrong in this file: "Lambda_s has no perturbations",
the late-ISW kick as "the boundary term a true step would need" (the potentials did not jump; the kick was the Einstein
equations disagreeing), the synchronous-only restriction, and the C_l convergence numbers in eta. The matter growth
was also 4.5% short of the background's D at z_t = 1.7, which nothing here checked. The background (density, pressure,
closure, HMcode, H0 at fixed theta_s) stands.

**Status 2026-11-28:** built on branch `species/sign-switching-lambda`. This is the first of seven PRs that add the
models of the H0 World Cup (arXiv:2607.13283) missing from CLASS++. The other six are WZDR, a four-parameter
recombination history, interacting dark matter and dark energy, thawing gravity, the NEDE trigger as fuzzy dark
matter, and m_e-dependent BBN. This file records the design as built. It differs from the first draft (same day) in
three places, each marked **Changed** below. Evidence tags: [M] measured here, [C] the code says so, [P] the
literature says so. Harness: `benchmarks/sign_switching_lambda/` (each script with its `.out`).

## The model

The cosmological constant changes sign at a redshift z_t. It is an AdS vacuum -Lambda before z_t and the dS vacuum
+Lambda after it:

    Lambda(z) = Lambda sgn(z_t - z)

This is the definition of every paper on the model (Akarsu et al. 2108.09239, 2211.05742, 2307.10899; 2602.12347)
[P]. The World Cup prints Lambda sgn(z - z_t) (sec. 2, "Sign-Switching cosmological constant"), which has the wrong
sign: it would make Lambda negative today. The World Cup varies z_t in [1, 10]. Lambda_s has no perturbations, and
the perturbation equations keep the form of LambdaCDM with the modified H(z) [P]. It obeys the continuity equation,
"due to the twice-contracted Bianchi identity" (2211.05742 sec. II) [P].

## Why it is a goal

The H0 World Cup models are wanted as physics in CLASS++, so that all of them can later be compared by Bayesian
evidence with CLiENT. The same seven PRs test how far the species interface stretches. Each spec records what the
interface needed.

## What was built

`SignSwitchingLambdaSpecies`, in its own files `species/sign_switching_lambda.{h,cpp}`, inherits from
`LambdaSpecies`. It keeps a toy model out of the class that every LambdaCDM run uses. The density is

    rho_Lambda(a) = rho_Lambda,0 S(a) / S(1),   S(a) = tanh[eta (ln a - ln a_t)],   a_t = 1/(1 + z_t).

The normalisation by S(1) makes rho_Lambda,0 today's density, so `Omega_Lambda` keeps its meaning and Lambda closes the
budget exactly as before. `LambdaSpecies::CreateAll` is the one place in the standard Lambda that knows about the
subclass. When `z_switch_lambda` is given, it builds the subclass under the same name "Lambda", so closure (Pass 2
with `omega0_closure_override`), the "Lambda" lookups of the modules and the single-instance table (`Lambda.z_switch`,
`Lambda.eta_switch`) work unchanged.

**Changed: the pressure is the one of the continuity equation.** The draft had p = -rho, as for a constant Lambda.
That breaks the Bianchi identity:

    p = -rho - (1/3) d rho/d ln a.

With p = -rho, the background's H' (from rho + p) was not dH/dtau around the switch. HMcode 2020, which takes a''/a
from rho + 3p, then grew 4.1% away from the background's growth factor D at z < z_t (z_t = 1.5, eta = 10) [M] (`hmcode_growth.py`,
`hmcode_growth2.py`). The background's D solves its equation with CLASS's own H(a) to 8e-7, and HMcode's table solves
its own to 1e-4 [M]. With the continuity pressure, HMcode's switched/LambdaCDM growth matches the background's to 2.4e-6
at z < z_t and to 8.7e-5 back to z = 1000 [M]. Distances use H alone and were right either way.

The subclass therefore owns a pressure slot, (.)p_lambda in the background table, and overrides `P` and `PPrime`. The
base class returns p' = 0, so a missing override would silently put a wrong p' into `p_tot_prime`.

The pressure spike has height ~eta and width 1/eta. It enters a''/a, hence psi', and gives the late-ISW source a kick
that stays finite as eta -> infinity. That is the boundary term a true step would need explicitly, and the reason not
to build one (below). Lambda has no perturbations. With rho + p != 0, "unperturbed" holds in one gauge only, so the
species refuses the Newtonian gauge. The synchronous gauge is the papers' (they used CLASS) [C].

**Changed: the default sharpness is eta = 20, not "the largest the table resolves" alone.** The table does resolve it:
with the source sampling below, halving `back_integration_stepsize` moves no ratio to LambdaCDM by more than 1e-4 in
lensed TT, EE, phi-phi, P(k, z = 0), H or D_M, for z_t = 1, 1.5, 3 and 8 [M] (`eta_scan.out`). eta = 40 moves them by
up to 8e-4. eta = 10 has more margin (2e-5). eta = 20 is twice as close to the sign function at no cost, so it is the
default [M].

**Source sampling refines itself around the switch.** `SourceSamplingRate` reports a'/a / max(|ln a - ln a_t|, 1/eta).
At the default `perturb_sampling_stepsize` each source step covers a tenth of the distance left to the switch, and
inside it 1/(10 eta) in ln a. The obvious rate, eta a'/a sech^2, does not work: the sampling reads the rate where it
stands, so the step before a sharp switch is the late-ISW one, 0.1 in ln a, and steps over it. At eta = 200 that added
one sample in 603 [M]. Without the refinement, halving the source step at eta = 200 (with the brute-force settings
below) moved TT by 88% [M]. With it, TT and EE move by 1.1e-3 and 9.2e-4, against LambdaCDM's own 9.5e-4 and 9.8e-4
[M] (unit test). A default run (eta = 20) costs 0.159 s against LambdaCDM's 0.153 s (+4%) [M] (`recipe.out`).

**HMcode 2020 follows the switch.** HMcode integrates its own growth in a cosmology without radiation, where Omega_v was
a constant [C]. It now reads rho_Lambda(a) and p_Lambda(a) over rho_Lambda(1) through the "Lambda" species'
`Rho`/`P` on the background vector at each a. That needs no type pick and no new virtual. For a constant Lambda the
ratios are 1 and -1 exactly (|X - 1| <= 2e-16): P_nl is bit-identical, at no measurable cost (0.0610 s against
0.0611 s per run) [M] (`hmcode_timing.out`). Halofit takes Omega_de(z) and Omega_de (1 + w_de) from the background sums
[C]. Within the switch its w_de, p/rho of a density that crosses zero, is ill-defined, and a negative dark-energy
density is outside its calibration. explanatory.ini says so, and nothing more is done for this model.

## Alternatives rejected

- **The switch as an option inside `LambdaSpecies`.** It is the least code, but it puts a toy model into the class every
  LambdaCDM run uses.
- **A sibling `lambda_s` species with its own closure.** It would duplicate Lambda's closure path and need a new
  `ClosureSpecies` value.
- **A fluid equation of state.** A density that crosses zero has w -> infinity at z_t, and the fluid would add
  perturbations (and PPF) that the model does not have.
- **An exact step,** with the background integration and its splines split at a_t and the perturbation integrator
  stopped at tau_t. Considered after the measurements below. It needs a break-point interface in two modules, and the
  line-of-sight integrals would need the boundary term of the pressure delta function explicitly. The model does not
  merit it, and the sharp limit is reachable by brute force (below), which CLiENT can afford.
- **A sharp tanh with a locally refined background table.** It is still approximate, and the perturbation side needs
  the same care as the exact step.

## The smooth model against the sign function

**Changed: the draft assumed that the shape of the transition hardly matters.** That holds at high z_t only. H0 at
fixed 100 theta_s = 1.04110, with a background step of 7e-4 [M] (`h0_eta.out`):

| z_t | eta = 10 | 20 | 40 | 80 | 160 | 320 | sharp (extrapolated) |
|---|---|---|---|---|---|---|---|
| 1.2 | 81.424 | 81.648 | 82.064 | 82.383 | 82.578 | 82.686 | ~82.8 |
| 1.7 | 72.299 | 72.186 | 72.183 | 72.196 | 72.206 | 72.212 | ~72.22 |
| 3 | 68.457 | 68.421 | 68.414 | 68.413 | 68.413 | 68.413 | 68.413 |

Just above z_t, H^2 is close to zero at low z_t, and smoothing fills that dip. At z_t = 1 the theta_s shooting has
no solution: the H0 it needs makes H^2 < 0 just above z_t, and the run fails with rho_crit <= 0 [M]. That is a property
of the model. D_M converges like 1/eta [M] (`sharp_limit.out`), and TT like eta^-1.5. TT's successive differences at
z_t = 1.7, with eta doubled from 25 to 400, are 1.3e-2, 6.1e-3, 2.2e-3 and 7.5e-4, at l ~ 20-30 [M]
(`tt_sharp.out`).

The brute-force settings for a near-sharp switch, to be used for parameter estimation, are eta = 200,
`back_integration_stepsize` = 5e-4 (0.1/eta) and `tol_perturb_integration` = 1e-5. Under each further tightening (half
the source step, tol 1e-6, half the background step, ndf15), the switched spectra move no more than LambdaCDM's, to
~1e-4 [M] (`recipe.out`). The cost is 0.198 s against LambdaCDM's 0.153 s per lensed C_l + P(k) run (+30%) [M]. With
massless neutrinos, phi-phi and P(k) keep a 1.5e-3 dependence on the source step [M] (`hook_ab*.out`). The World
Cup baseline has massive neutrinos, where this does not occur. explanatory.ini gives these settings and numbers.

## Interface findings

- A subclass of an existing species that overrides `RegisterBackgroundIndices`, `ComputeBackground`, `P`, `PPrime` and
  `SourceSamplingRate` was enough. No module learned about the model.
- A species whose pressure varies must override `PPrime`, because the default of 0 fails silently.
- A species whose density varies must take the pressure from the continuity equation, or the background is internally
  inconsistent (H' against dH/dtau). Nothing checks this generically. The unit test checks it for this species.
- `SourceSamplingRate` is read where the sampling stands, so a narrow feature needs a rate that rises toward it, not
  the rate of the feature itself. This is worth adding to the hook's documentation.
- One place assumed a constant Lambda: HMcode 2020's private cosmology in the nonlinear module.

## Verification

- `unittests/species/sign_switching_lambda_test.cpp`: the density law to 2e-15, closure (H(0) = H0 exactly), the sign
  on both sides, p_tot_prime against a finite difference (8e-5), continuity (3.9e-5), the refused Newtonian gauge, and
  the eta = 200 source-sampling convergence. That last check fails without the refinement: TT moves 0.88 against
  LambdaCDM's 9.5e-4 [M].
- `python/test_class.py`: H(z) and D_M(z) against an independent Friedmann integration to 1e-6 and 2e-6, and H0 at
  fixed theta_s against D_M(z_*) held at its LambdaCDM value, to 2e-5. The measured agreement is 7e-9 to 1.3e-6 for H,
  at LambdaCDM's own D_M floor of 5e-7, and 5e-6 for H0 at z_t = 1.5 (z_* moves by 1e-4 between the two runs), 6e-8 at
  z_t = 3 [M] (`distances.out`).
- Without `z_switch_lambda`, nothing in a LambdaCDM run changed: the standard `LambdaSpecies` is untouched apart from
  its factory, and HMcode's P_nl is bit-identical [M].

Side finding, unrelated to this PR: in LambdaCDM itself, EE moves by 4e-4 near l = 510 when `back_integration_stepsize`
goes from 3.5e-3 to 1.75e-3, against 2e-6 between 7e-3 and 3.5e-3 [M] (`ee_floor.py`).
