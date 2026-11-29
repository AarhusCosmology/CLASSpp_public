# Thawing gravity (H0 World Cup) (2026-11-29)

**Status 2026-11-29:** design approved by Thomas (validation route B below); built on branch
`species/thawing-gravity`. This is the fifth of the seven H0 World Cup PRs (arXiv:2607.13283): after the
sign-switching cosmological constant (#517), the four-parameter recombination history (#518), m_e-dependent BBN
(#519) and interacting dark matter and dark energy (#520). Two things were added during verification and are not
in the approved design: the shooting residual reads the current closure value (found with `100*theta_s`), and
`ScalarTensorSpecies` gained a slip sampling rate that Brans-Dicke needed as much as thawing gravity. Both are
marked **Added** below. Evidence tags: [M] measured here, [C] the code says so, [P] the literature says so,
[D] derived here. Harness: `benchmarks/thawing_gravity/` (each script with its `.out`).

## The model

A scalar sigma non-minimally coupled to gravity in the Jordan frame, with an exponential potential and no
cosmological constant (World Cup sec. "Thawing gravity"; Ye 2411.11743 eq. 1; Ye, Martinelli, Hu and
Silvestri 2407.15832 eq. 4):

    S = ∫ d^4x √-g [ (M_pl² + ξ σ²) R/2 − (∂σ)²/2 − V0 exp(−λ_TG σ/M_pl) ] + S_m .

Matter couples minimally to g. **Sign of ξ:** the World Cup writes M_pl² + ξσ², Ye writes M_pl²(1 − ξ_Ye φ²), so
ξ = −ξ_Ye, which the World Cup states ("we use the opposite definition of ξ") [P]. Ye's two regimes in this
convention: the GR attractor at ξ < −3/16, where φ oscillates around 0 during matter domination as
exp[(−3 ± i√(48|ξ| − 9))/4 · N], and the scaling solution at −3/16 < ξ < 0, φ ∝ a^−γ with
γ = (3 − √(9 + 48ξ))/4 (Ye 2411.11743 eq. 3) [P]. I re-derived eq. 3 from the action (φ̈ + 3Hφ̇ − ξRφ = 0 at
small φ, R = 3H² in matter domination) [D].

**Parameters.** The World Cup samples ξσ_i²/M_pl² ∈ [−10^−0.5, −10^−3], σ_i/M_pl ∈ [−20, −0.03] and
λ_TG ∈ [0, 5], and shoots V0 for H0 [P]. ξσ_i² is minus Ye's Ω0 = G_N/G_ini − 1. Its posterior mean,
ξσ_i² = −0.040 and σ_i = −0.195 (CMB+BAO+SN), puts ξ ≈ −1 in the GR-attractor regime [P]. The negative σ_i is
Ye's choice too: his fig. 1 starts both regimes at φ_ini < 0 with Ω0 = 0.03 [P].

The World Cup's code is ClassIG (not public), "the same code as for EMG, replacing the potential by the
exponential form" [P]. Ye's is H-EFTCAMB (public, github.com/EFTCAMB/EFTCAMB).

## Why it is a goal

As for #517-#520: the World Cup models are wanted as physics in CLASS++, so that all of them can later be compared by
Bayesian evidence with CLiENT, and each PR records how far the species interface stretches. The input keys follow the
paper's sampled parameters.

## What the interface needed

Almost nothing: `ScalarTensorSpecies` (#446, spec 2026-09-24-scalar-tensor-gravity-design.md) already solves the
Jordan-frame Friedmann, Klein-Gordon and synchronous-gauge Einstein equations for f(φ) = N + ξφ² and any V(φ)
through V, dV and ddV, and was validated against hi_class's Brans-Dicke [P, #446]. Thawing gravity needed:

1. the exponential potential (V, dV, ddV became virtual);
2. V0 closing the budget, since the model has no Λ (a closure species, as #520's);
3. source sampling for the coupling-driven oscillation of the GR-attractor regime, and for the slip while the
   coupling is on today.

`ScalarTensorSpecies` gained a protected constructor (species name, output suffix), `RefuseUnsupportedSetups`
(its structural guards, shared), `MassSquared` and `SlipSamplingRate` [C].

## Approaches

1. **A subclass in its own files** (chosen). `ThawingGravitySpecies : ScalarTensorSpecies`, in
   `species/thawing_gravity_species.{h,cpp}`, type name `thawing_gravity`. It overrides the potential, the shooting
   and the sampling rate; the background closure and every perturbation equation are inherited unchanged. This is
   `feedback-toy-models-in-subclass-files`: a variant of a standard species gets its own file and subclass.
2. **A potential switch inside `ScalarTensorSpecies`.** Rejected: EMG's class and keys would carry a second
   potential, its shooting and its closure rule.
3. **`ScalarFieldPotential` (the std::function bundle of the minimally coupled scalar field).** Rejected: it carries
   the scf parameter vector and tuning index, and ST evaluates V per k in its stress-energy and δφ'' equation.

**Closure.** Λ closes the budget for EMG, and ST shoots its potential's constant so its effective density vanishes
today. That rule cannot serve here: Λ plus V0 e^{−λσ} is a different model (the action has no Λ). So thawing gravity
closes the budget itself, as the interacting dark energy does (#520).

## Design as built

### Input

- `lambda_tg`: λ_TG. Setting it builds the species and makes it the closure species.
- `xi_phi_ini2_tg`: ξσ_i², the World Cup's sampled parameter; or `xi_tg`: ξ itself (Ye's PRL starts at φ = 0, where
  ξσ_i² cannot give ξ). One of them, default ξ = 0.
- `phi_ini_tg`: σ_i in reduced Planck masses (default 0). `xi_phi_ini2_tg` needs it nonzero.
- `phi_prime_ini_tg`: σ' at the start (default 0: frozen by Hubble friction in radiation domination, Ye's choice).
- `Omega_V0_tg`: V0 in units of 3H0², the shooting unknown, as `Omega_Lambda_st` is ST's; also a derived parameter.
  Ye's PRL quotes the same number [P].
- N = 1 (M_pl² + ξσ²): the model has no bare-coefficient parameter.

The inherited structural limits are refused severely, as for ST: synchronous gauge, scalar modes, adiabatic initial
conditions, a flat universe. ST and TG together are refused by `FindModifiedGravity` [C, M]. Refused as numeric
errors (a sampler rejects the point): ξσ_i² ≠ 0 at σ_i = 0; 1 + ξσ_i² ≤ 0; a closure value ≤ 0; Omega_V0_tg ≤ 0.

### Closure and shooting

`ClosureSpecies::ThawingGravity` is chosen whenever `lambda_tg` is given; Λ and the fluid then exist only if their
Omega is given, and Omega_scf < 0 or the interacting dark energy beside it are refused. Pass 2 of
`ConstructSpecies` hands the species S = 1 − Ω_k − (all others), which is its `GetOmega0`. The shooting target is the
effective density today, ρ_eff(0)/H0² = S, which is H(z = 0) = H0 exactly (ρ_eff is the GR-equivalent fluid of ST's
`CloseFriedmann`). The unknown is `Omega_V0_tg`, O(1) as the shooting needs; its guess is the frozen field's,
S e^{λσ_i}. H(0)/H0 − 1 comes out at ≤ 1e-8 over the prior's corners [M].

**Added: the residual reads this build's closure value**, not the target recorded when the shooting started. S
depends on h through every ω_X/h², so with `100*theta_s` shot alongside, the recorded value went stale after the first
step and H(0) came out 0.6% off H0 [M]. ST's own target is 0, which does not move.

**Where no V0 closes the budget.** At σ_i = −20 with λ = 5 the potential is steep enough that the field rolls onto its
tracker: ρ_eff today stays at 0.04-0.24 (ξσ_i² = −0.001 and −0.316) for every V0 over five decades, never the 0.69
needed [M]. Newton then steps to V0 < 0; the factory refuses it with a message that says so, and the point fails.

### Source sampling

- **The oscillation.** In the trace form of ST's Klein-Gordon equation, φ̈ + 3Hφ̇ = −S(φ)/C(φ), the field's mass is
  m² = ∂(S/C)/∂φ = (S_φ − C_φ S/C)/C, the derivative ST's δφ'' equation takes [D]. In matter domination at small φ
  this is −3ξH², which with the Hubble damping gives Ye's roots [D]. The species reports a√m²/π (#446's convention).
  Without it, TT at l ≈ 42 is 30-55% off for |ξ| ≥ 56 against a 4x finer sampling, with it ≤ 1.2e-3
  (`rate_check.py`) [M].
- **Added: the slip.** Inside the horizon δφ oscillates at the frequency k, and it reaches the metric through the slip
  ψ − φ = −δf/f as long as f_φ = 2ξφ ≠ 0. In thawing gravity φ ≠ 0 today, and the late ISW aliased at the default
  sampling: TT 6.8e-3 (World Cup mean) and 7.6e-3 (ξ = −1 from φ = 0) off at l = 40-50 against an 8x finer sampling,
  where ΛCDM is 1.1e-3 [M]. Brans-Dicke (ω = 50) had the same, 9.6e-3 at l = 62; #446 met it as "6e-3 at l < 200" and
  pinned its hi_class test at a finer sampling [M, P]. `ScalarTensorSpecies::SlipSamplingRate` reports
  20 aH|f_φ|/√f: TG 1.4e-3, Brans-Dicke 9.8e-4, no measurable cost (0.43 s either way) [M]. The constant: 0, 2, 5,
  10, 20, 40, 80 gave 6.8e-3, 6.8e-3, 6.2e-3, 1.9e-3, 1.4e-3, 1.2e-3, 1.1e-3 at the World Cup mean (`slip_rate.py`).
  EMG's field rolls to 0, so its spectra do not change.

### Outputs

The background and perturbation columns are ST's with the suffix `_tg`: `(.)rho_tg`, `(.)p_tg`, `phi_tg`, `phi'_tg`,
`f_tg`, `delta_phi_tg`, `delta_phi_prime_tg`; (.)p_tg/(.)rho_tg is Ye's w_DE. Derived: `Omega_V0_tg`,
`ThawingGravity.G_eff_today`, `ThawingGravity.gamma_PPN_minus_1`.

## Verification (route B: internal checks and Ye's printed numbers)

1. **Unit test** (`unittests/species/thawing_gravity_test.cpp`): V, dV, ddV against finite differences (1e-8); xi from
   ξσ_i²; Pass 1 builds nothing; the closure value, the shooting target, the guess and the given-V0 path; the refusals.
2. **ΛCDM limit** (ξ = λ = 0, `minimal_coupling.py`): Omega_V0_tg is ΛCDM's Ω_Λ (0.684728 both), H(z) to 1e-16, the
   lensed C_l to 6.7e-5 at default precision and 1.1e-6 at tol_perturb_integration 1e-7 (against ΛCDM on ndf15, the
   evolver the species gets) [M].
3. **Minimally coupled limit** (ξ = 0, λ = 1.41 and 0.8; `minimal_coupling.py`): against CLASS's own scalar field with
   V = (1 + A)e^{−λχ}, χ = φ − ln(V0)/λ from our V0, its closure tuning A: H(z) to 1e-8..1e-13 (so A = 0 and the shot
   V0 is the scalar field's), TT and EE to ≤ 1e-4 at l ≥ 3; l = 2 EE 5.4e-4, which a 10x finer source sampling takes to
   1.2e-4 and TT to 1e-7: the scalar field samples its late sources more coarsely [M]. Tuning A directly would
   cancel: 1 + A ~ 3H0² ~ 2e-7 in 1/Mpc².
4. **Ye's matter-era solution** (`md_solution.py`; fit over z = 15..60, λ = 0): envelope a^−0.747/−0.751/−0.749 at
   ξ = −1/−10/−100 (Ye 0.75); frequency 0.5-0.7% below √(48|ξ| − 9)/4, which the 1-2% radiation in the window
   explains; scaling exponents within 0.4% (ξ = −0.1) and 0.2% (−0.01) [M].
5. **Bianchi identities** (`bianchi.py`, instrumentation in `bianchi_instrumentation.patch`): along the World Cup
   mean, h' against ∫h'' and α against ∫α' per integrator step, full hierarchies, tol 1e-10, k = 1e-4..0.5: at
   ΛCDM's floor bin by bin (≤ 2.7e-6). A planted ddV = λ²V/2 gives 1.6e-4 at k = 1e-4 and 8.6e-5 at 1e-3, 60-120x
   the floor; at k ≥ 0.01 the mass term a²λ²V ~ a²H0² is below k² and it cannot show [M].
6. **Ye's PRL best fit** (2407.15832 supplement table II: 100ω_b = 2.222, 100ω_c = 11.759, H0 = 66.89,
   n_s = 0.9672, ln10^10 A_s = 3.058, τ = 0.0569, ξ_Ye = 0.61, λ = 1.41, φ_ini = 0; `ye_prl.py`): V0/3H0² = 0.744
   against Ye's 0.723 (+0.008 −0.021); CPL fit of w_DE over 0 < z < 1: w0 = −0.901 (Ye −0.89), w_a = −0.206 (Ye −0.27);
   w_DE = −1 at z = 0.99 (Ye: "0.5 < z < 1") [M]. **Not reproduced at the printed ξ**; see the reading below.
7. **Ye's fig. 1** (2411.11743; `ye_fig1.py`, curves read from the PDF's vector paths into
   `ye_fig1_digitised.json`): ξ_Ye = 0.5 and 0.005 at Ω0 = 0.03, φ_ini < 0; the figure gives neither λ nor the
   cosmology. With λ = 1.4 the attractor's today, φ0 = 0.281 and G_eff/G_N − 1 = 4.12%, is Ye's 0.28 and 4.1%; the
   scaling curve's today matches at λ = 1.0. In between they part: Ye's attractor leaves φ_ini at about twice the
   scale factor this code does (G − 1 = 0.32% against 0.99% at z = 3500), and his scaling curve decays as
   a^−0.0180 between z = 700 and 66, where his own eq. 3 gives a^−0.0101 in pure matter domination and this code
   a^−0.0089 (radiation is 20% at z = 700) [M].

**Reading of 6 and 7: Ye's code runs twice the printed coupling** [C, M]. H-EFTCAMB's thawing gravity is its
Horndeski model 7, G4 = M_pl²(1/2 + c3(φ)), and Ye's own example (`example/cobaya/HorndeskiExample.yaml` in
github.com/EFTCAMB/EFTCAMB, read at d43ac04f) sets c3 = c30 φ² (freefunc3_model 3, exponent 2) with
`Horndeskic30 = -10**logxi` and `Horndeski_phi_ini = -sqrt(10**logOmega0/10**logxi)`. Then f = 2G4 = 1 − 2ξφ², twice
the coupling of the action his papers print, M_pl²(1 − ξφ²), while φ_ini follows the printed Ω0 = ξφ_ini² [C]. Rerun
here with ξ doubled at his φ_ini (`ye_fig1_doubled.py`), fig. 1 is reproduced: both curves to ≤ 1e-3 in φ from
z = 1e5 to 10 before λ matters (the scaling decay a^−0.0180, Ye's a^−0.0180), and to ≤ 0.006 down to z = 0 with one
λ per curve fitted to φ today (2.09 attractor, 0.51 scaling; the figure gives none) [M]. Fig. 1's G_eff axis
(3.1% early) uses the printed ξ, not the code's 6%. The PRL point with ξ doubled gives w0 = −0.887 and w_a = −0.273,
Ye's −0.89 and −0.27, and V0/3H0² = 0.711 against his 0.723: the last 1.7% is not explained [M]. So this code
reproduces Ye's code once the factor is applied, which validates it against an external code without running it;
and Ye's quoted ξ and Ω0 are half the action's. The World Cup ran ClassIG, whose convention is not visible.
H-EFTCAMB itself was not run.

## Precision outside the converged region

- **The prior's large-amplitude corner.** At ξσ_i² ≤ −0.2 with σ_i = −0.03 (|ξ| ≥ 220, f oscillating by 20-30% at
  25-32 radians per e-fold) the default background table (7e-3 in ln a, 28-35 rows per period) does not resolve φ for
  the perturbations: the table itself is integrated to 3e-7, but its cubic interpolation misses φ by 2e-3 of the
  amplitude, which the ξ-weighted Einstein equations amplify. P(k) is 36% (−0.2) to 1e3 times (−0.316, negative at
  k = 0.01) off; converged, σ8 is 1.7 and 4.8 there, so the data exclude these points either way. Elsewhere in the
  prior (ξσ_i² = −0.1 at σ_i = −0.03, −0.316 at σ_i ≥ −0.06, and ξ up to −351 at ξσ_i² = −0.04) the default is within
  1.4e-3 of a 16x finer table (`background_resolution.py`) [M]. Documented in explanatory.ini, not switched
  automatically (`feedback-no-handholding-for-expert-setups`).
- **EMG, not changed here.** EMG (xi_st = 0.3, phi_ini_st = 0.49) at the default source sampling is 3.0e-2 off in TT
  at l = 18 against a converged sampling (7e-3, 1.6e-3, 3.1e-4 at steps 0.05, 0.025, 0.0125: second order) [M]. Its
  quartic-oscillation rate (#446) predates this work; the slip rate does not change it.

## Not built

Newtonian gauge, tensor modes (they need the friction f'/f) and BBN with the early G/f beyond what ST already does
(it scales the radiation and matter buckets by 1/f, so N_eff at BBN sees it). The World Cup excludes EMG and TG from
its BBN analysis [P].
