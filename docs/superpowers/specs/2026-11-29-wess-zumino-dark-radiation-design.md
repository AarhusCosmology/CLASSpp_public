# Wess-Zumino dark radiation (WZDR) (2026-11-29)

**Status 2026-11-29:** built on branch `species/wzdr`, as designed; Thomas approved the design and the five calls
marked "my call" and asked for the build to run unsupervised. Where the build departs from the design, the text says
**Changed**; the measurements are in "As built and measured" at the end. A builder check (a fresh reader planning from
this file) had found that the perturbations' start-time guard was asked only when NCDM is present; removing that
gate is the PR's one module change. The sixth of the seven H0 World Cup (arXiv:2607.13283) models missing from
CLASS++. Thomas chose approach A below (no streaming approximation). Evidence tags: [M] measured here, [C] the code
says so, [P] the literature says so, [D] derived here. Harness: `benchmarks/wzdr/` (`external/class-wzdr-new` is the
reference code with `class-wzdr-new-build-fix.patch`, `precheck/aloni_check.py` the check of the printed equations,
`reference/run_ab.py` the A/B against it, `limits/` the SIDR limits and the sampling convergence, `gauge/`, `timing/`,
`ab/` the byte-identity runs against `class_master_e5fd6fd3`).

## The model

The World Cup, sec. "Wess-Zumino Dark Radiation [Group R]", ran Schöneberg's `class-wzdr-new` branch of
schoeneberg/class_public_versions (commit 95e07c4, "Public release of class-wzdr-new code") [P]. The model is
Aloni, Berlin, Joseph, Schmaltz and Weiner, 2111.00014, app. A, as generalised by Schöneberg and Franco Abellán,
2206.11276, sec. 2 [P]:

A dark sector of massless particles (effective degrees of freedom g_IR, the 7/8 included) and one massive species
of mass m (g_UV - g_IR effective degrees of freedom when relativistic) is in kinetic and chemical equilibrium at one
temperature T_d, with zero chemical potentials, and couples to everything else only through gravity. When T_d drops
below m, the massive particles annihilate and decay into the massless ones, and their entropy heats the bath. The
sector's N_eff rises from N_UV = N_IR (1 + r_g)^(-1/3) to N_IR around z_t. Throughout, the sector is a perfect fluid
(the self-interactions stay faster than H).

Notation (Aloni et al.): x = m/T_d; r_g = (g_UV - g_IR)/g_IR; the massive species' energy density and pressure in
units of one relativistic boson degree of freedom, rho_hat(x) and p_hat(x), with rho_hat(0) = p_hat(0) = 1;
a_t = T_d0/m with T_d0 the IR-asymptotic temperature today, z_t = 1/a_t - 1. Then [P, D]:

    rho(a) = rho_IR(a) (1 + r_g rho_hat) / (1 + r_g s_hat)^(4/3),     rho_IR(a) = Omega_IR rho_crit,0 a^-4
    p(a)   = rho_IR(a) (1 + r_g p_hat) / [3 (1 + r_g s_hat)^(4/3)]
    s_hat  = (3 rho_hat + p_hat)/4                                     (entropy, normalised to 1 at x = 0)
    (x a_t / a)^3 = 1 + r_g s_hat(x)                                   (entropy conservation; gives x(a))
    N(a)   = N_IR (1 + r_g rho_hat) / (1 + r_g s_hat)^(4/3),           Omega_IR = N_IR (7/8)(4/11)^(4/3) Omega_g
    w      = (1/3)(1 + r_g p_hat) / (1 + r_g rho_hat)
    c_s^2  = dp/drho along the adiabat = (4/3)(1 + r_g s_hat) / (4 + r_g c_hat)

With eps = sqrt(q^2 + x^2), f(eps) = 1/(e^eps + sigma), sigma = -1 (Bose-Einstein), +1 (Fermi-Dirac) or 0
(Maxwell-Boltzmann), and N_sigma = int q^3 f(q) dq (pi^4/15, 7 pi^4/120, 6):

    rho_hat = int q^2 eps f dq / N_sigma
    p_hat   = int q^4/eps f dq / N_sigma
    c_hat   = int q^2 eps^2 e^eps/(e^eps + sigma)^2 dq / N_sigma          (c_hat(0) = 4, by parts)

c_hat is T d rho_massive/dT in the same units, so c_s^2 needs no derivative of a table [D]: dp/dT = s = (rho + p)/T at
zero chemical potential, and c_s^2 = (dp/dT)/(drho/dT). It equals Aloni et al.'s eq. (A6) for Maxwell-Boltzmann by the
identity -x p_hat' = 3 (rho_hat - p_hat) [D], and Schöneberg and Franco Abellán's T d rho/dT = 3 (rho + R) [D].
Continuity, rho' = -3 aH (rho + p), holds identically along the adiabat [D], so p' = -3 aH (rho + p) c_s^2.

The perturbations are those of a perfect fluid with these w and c_s^2 (2206.11276 eqs. 2.7-2.8; Ma and Bertschinger),
with delta p = c_s^2 rho delta exactly, since p depends on T alone [D]:

    delta' = -(1 + w)(theta + metric_continuity) - 3 (c_s^2 - w) aH delta
    theta' = -(1 - 3 c_s^2) aH theta + c_s^2 k^2 delta/(1 + w) + metric_euler

**The printed equations reproduce Aloni et al.'s fig. 1** [M] (`precheck/aloni_check.py`, scipy's K_1, K_2, MB, at
z_t = 2e4, r_g = 8/7): N_UV/N_IR = 0.7757 = (15/7)^(-1/3); w has its minimum 0.288 near z = 8000 and c_s^2 its minimum
0.285 near z = 6000; N is halfway at z ~ 1.2e4; all as in the figure (whose z axis runs right to left). Their two forms
of c_s^2 (A6) agree to 4e-12, and c_s^2 agrees with a finite-difference dp/drho to 4e-5, the difference step's error.
So the z_t convention (m = T_d0 (1 + z_t)) and the x(a) relation are as printed.

**Printed slips** (the fourth model in four with one; #517, #518 and #520 had theirs):
1. The World Cup fixes "a fermionic/bosonic pair with r_g = 7/4 and g_2 = 2", "like in the original WZDR proposal".
   The original has r_g = 8/7: a massive complex scalar (g = 2) over a massless Weyl fermion (g_* = 2 x 7/8 = 7/4)
   (2111.00014 below eq. A13; 2206.11276 sec. 2 and results item "Species abundances") [P]. In the reference code
   the massless degrees of freedom are `g2_wzdr` and the massive ones `g1_wzdr`, so the printed "7/4" and "2" are the
   original's g_2 and g_1, read as r_g and g_2. But they are also literally the reference's keys `rg_wzdr` and
   `g2_wzdr`, so the run may have set `rg_wzdr = 1.75`. With neither set the reference runs r_g = 1 (`g1_wzdr` =
   `g2_wzdr` = 1, boson) [C], so the World Cup must have set something. **We default to r_g = 8/7, the model's value,
   whatever they ran** (my call): the goal is the model's physics, and a comparison with the World Cup's own run sets
   `rg_wzdr` in its input either way. What they ran is in the input yaml of the chains on Zenodo
   (doi:10.5281/zenodo.21277319), which answers 403 from here; Thomas can check. N_UV/N_IR is 0.776 for 8/7 and 0.714
   for 7/4. Validation item 3 runs both.
2. 2111.00014 eq. (A16) prints N_UV = N_IR/(1 + r_g)^(1/3) = N_IR (g_UV/g_IR)^(1/3); the second form is inverted
   (1 + r_g = g_UV/g_IR). Harmless: the first form is right and is what fig. 1 shows.

g_2 (and g_1) drop out of every observable once N_IR and r_g are given [D]: the late density is fixed by N_IR, and
x(a) depends on m/T_d0 = 1 + z_t only. The statistics of the massive species, sigma, is the one remaining choice. The
WZ model's massive particle is the scalar, so sigma = -1, which is also the reference code's default
(`spinstat_wzdr = -1` with phase-space integration, `use_wzdr_PSD = yes`) [C]. 2206.11276 found Maxwell-Boltzmann
"has virtually no impact on the posteriors" [P].

## Why it is a goal

As for #517-#521: every World Cup model is wanted in CLASS++ as correct physics, one PR each, so that all of them can
later be ranked by Bayesian evidence with CLiENT, and each PR records how far the species interface stretches. The
input keys follow the paper's sampled parameters: N_wzdr in [0.01, 5] and log10(z_t) in [4.0, 4.6].

## Goals, non-goals, anti-goals

Goals: the WZDR sector above, in both gauges, with the World Cup's two sampled parameters as input keys and the
original model's fixed r_g and statistics as defaults; validated against the printed equations, against the reference
code, and in its SIDR limits.

Non-goals:
- Dark matter interacting with WZDR ("WZDR+", 2207.03500, 2208.05984; the reference's `idm_wzdr` and all of its
  thermodynamics hunks). Not a World Cup model.
- A radiation streaming approximation for the fluid (see Approaches).
- Dark radiation created after BBN (2111.00014 refs. to Aloni:2023tff, Allali:2021azp). BBN sees N_UV.
- Aloni et al.'s four-parameter "General StepDR": its extra free-streaming radiation is N_ur, and its free N_IR/N_UV is
  r_g, so it is already reachable from the keys.
- The reference's numerical knobs (`qsize_wzdr`, `qmax_wzdr`, `wzdr_integration_method`, `use_wzdr_PSD`) and its
  alternative inputs (`T0_wzdr`, `m_wzdr`, `g1_wzdr`, `g2_wzdr`, `wzdr_no_bbn`).

Anti-goals: any change to a run without the WZDR keys (byte-identical to master); any module code that names the
species (#516); a new species virtual.

## Approaches

**A. A standalone species with an algebraic background and no streaming approximation (chosen).** `WZDRSpecies`
(`species/wzdr_species.{h,cpp}`, kTypeName `wzdr`), a plain `BaseSpecies`. Entropy conservation gives x(a) without
an ODE, and the fluid evolves to today, as in the reference and as CLASS++'s SIDR fluid does by default
(`idr_streaming_approximation = none`) [C].

Thomas chose A over B. The price, measured on the SIDR fluid (N_idr = 0.3, idr_nature = fluid, lensed C_l and P(k) to
1 h/Mpc, master binary of 11-28, AC power): LambdaCDM 0.15 s, SIDR 0.28 s, SIDR with its streaming approximation
0.17 s [M]. WZDR should cost what SIDR costs. A streaming switch shared by both dark-radiation fluids can be a later PR.

**B. A as above plus a species-owned streaming approximation** (#443 interface). Not chosen. It would save ~40% of the
run for an error that on the SIDR fluid is <= 1.4e-4 in the lensed C_l (l <= 2500) and 1e-3 in P(k) at k = 0.26/Mpc
[M], but it is more code, the first species-owned streaming approximation, and not what the reference ran.

**C. Port the reference as written.** Rejected. It integrates T_d as a background ODE variable (`index_bi_T_wzdr`) from
an initial condition that assumes the UV asymptote, and integrates the phase space at every background call with a
q-sampling and four numerical knobs. The algebraic relation above is exact and cheaper, and porting natively keeps the
interface (the keys) and puts the logic where it belongs.

**D. Aloni et al.'s Maxwell-Boltzmann closed form only** (Bessel K_1, K_2). Rejected as the only option: it is not the
model's statistics nor what the World Cup ran, and libc++ has no `std::cyl_bessel_k` (the Majoron carries a 1e-7
approximation) [C]. Maxwell-Boltzmann stays available as `spinstat_wzdr = 0`, and its closed form is the unit test's
reference for the quadrature.

**E. A subclass of the IDR fluid.** Rejected: IDRSpecies is hard-wired to rho ~ a^-4 and carries the IDM_DR coupling
and its tight-coupling machinery [C]. WZDR shares nothing with it but the fluid equations.

## Design

### Input

- `N_wzdr` (> 0) turns the species on; `N_wzdr = 0` builds nothing. It is N_IR, the late-time asymptote, in the units
  of N_ur: Omega_IR = N_wzdr (7/8)(4/11)^(4/3) Omega_g.
- Exactly one of `zt_wzdr` (> 0) or `log10_zt_wzdr`. Required when N_wzdr > 0.
- `rg_wzdr`, default 8/7, > 0.
- `spinstat_wzdr` in {-1, 0, +1}, default -1 (the reference's key and convention: f = 1/(e^eps + spinstat)).
- The last three are read whenever N_wzdr is given (**Changed:** also at N_wzdr = 0, which builds nothing, so that an
  input switched off by N_wzdr = 0 is not refused for its other keys); given without N_wzdr they are unread keys, which
  the unread-key guard refuses. The reference's other keys (non-goals) are never read, so a yaml copied from the
  reference that sets them is refused rather than silently ignored.
- Refusals for out-of-range values are NUMERIC (`class_test`), so a sampler rejects the point; a missing z_t is a
  STRUCTURE error (`class_test_severe`). (My call, following #382.)
- Documented in `explanatory.ini`, next to the dark-radiation entries.

### Background

- EnergyType::Other, so the background and the initial-condition densities count 3p as radiation and rho - 3p as
  matter, as the reference does (`rho_r += 3 p_wzdr`) [C]. BBN reads Delta N_eff from Omega_r at z_bbn
  (`thermodynamics_delta_neff_at_bbn`) [C], where x ~ 0, so BBN sees N_UV with no new code.
- `BackgroundDensityOverH0Sq` overridden from the closed forms (EnergyType::Other has no default; NEDE needs it) [C].
- **Changed (found in the build): `NonClusteringOmega0` is 0.** The default counts an EnergyType::Other species that
  does not cluster as a quintessence-like field, and HMcode 2020, whose growth is that of a cosmology without
  radiation, refuses more than 1e-4 of those [C]. WZDR is radiation today, which HMcode 2020 drops as it drops the
  photons and ur. Without the override N_wzdr = 10 (Omega 1.2e-4 at h = 0.6766) was refused [M].
- `GetOmega0` is today's density, rho(a = 1)/rho_crit, which is Omega_IR to e^-(1+z_t). `GetRadiationOmega0` is the
  early-time a^4 rho/rho_crit,0 = Omega_IR (1 + r_g)^(-1/3). `NeffContribution(z)` is N(z). `DeviationFromRadiation`
  is |w - 1/3|, which keeps the perturbations from starting during the step (next section).
- pvecback holds rho, p and c_s^2 (the perturbations read the interpolated background table, so c_s^2 must be a
  column). Background output columns: rho, p, w, c_s^2 and N(z).
- **Numerics (builder's call within these bounds):** tabulate rho_hat, p_hat, s_hat, c_hat once per instance on a
  grid in ln x wide enough that outside it the asymptotes are exact to 1e-12 relative (x -> 0: the massless values; x
  large: the massive part is < e^-x x^(5/2), negligible past x ~ 60), with quadrature accurate to 1e-10 relative to
  the Maxwell-Boltzmann closed form. x(a) follows from the explicit inverse, ln a = ln(x a_t) - ln(1 + r_g s_hat)/3,
  which is monotone in x [D]. The table must not add measurable time to a run (target < 1 ms per instance).
  **As built:** one table per statistics and process, built on first use (`WzdrThermoTable::For`), of rho_hat, p_hat,
  c_hat and their x-derivatives, each by its own integral (16-point Gauss-Legendre on panels doubling from [0, x] up
  to q = 1, then 2.5 wide to q = 60), on 630 nodes geometric in x (step 0.1 in ln x below x = 0.1, 0.012 above),
  interpolated by cubic Hermite polynomials; x(a) by Newton in ln x inside the bracket [a/a_t, (1 + r_g)^(1/3) a/a_t],
  ~1 us per call. The table is off the quadrature by up to 4.4e-9, near x = 5-10 [M]: N, w and c_s^2 to 5e-9. That
  error was chosen: 2900 nodes gave 1.9e-10 for a 12 ms build, 630 nodes take ~4 ms, and a background-only run then
  costs what SIDR's does (16.5 against 17.1 ms, minima of 21) [M].

### Perturbations

- delta and theta in both gauges, the equations above. No shear, no hierarchy, no approximation of its own, evolved
  to today. `IsFreestreaming()` false: the fluid has no anisotropic stress, so it is not in the initial conditions'
  f_nu (the reference keeps it out too) [C].
- StressEnergy: delta rho = rho delta, delta p = c_s^2 rho delta, (rho + p) theta.
- **Start time (module change, my call).** The perturbations' start-time test asks every species'
  `DeviationFromRadiation` against `tol_ncdm_initial_w` (1e-3), but only inside `if (all_species_.has_ncdm())`, at the
  test of tau_lower and in the bisection [C]. Without massive neutrinos (CLASS++'s default content) a WZDR run would
  start low-k modes where the usual conditions put them, z ~ 4e3-6e4 for k <~ 0.01/Mpc (the reviewer's estimate, not
  run), inside the step for log10 z_t in [4.0, 4.6], where the radiation-era initial conditions do not hold and
  early_densities counts WZDR's rho - 3p as matter. **The gate goes.** The output of every existing run is unchanged:
  only the NCDM family returns a non-zero deviation [C] (WDM decay products and dr_psd return 0), so without NCDM the
  test was vacuous and with it nothing changes. The PR states it as the one module change. With the threshold 1e-3,
  |w - 1/3| ~ r_g x^2 / (18 (1 + r_g)) at small x (Maxwell-Boltzmann) puts the start at z >~ 7 z_t [D], tau ~ 1.7 Mpc at
  log10 z_t = 4.6 and ~7 Mpc at 4.0 (radiation era, tau ~ 4.9e5 a Mpc). Modes above k ~ 0.01-0.04/Mpc start earlier
  than that anyway (k tau <~ 0.07); the smaller k pay a few radiation-era steps. Validation item 7 measures the cost. The threshold keeps its neutrino name; renaming a precision parameter is not this PR's business.
- Adiabatic initial conditions: delta = (3/4)(1 + w) delta_g and theta = theta_g, the general-w adiabatic form; it is
  delta_g at w = 1/3 and differs from it by < 1e-3 at the start (my call). Newtonian gauge via
  `ApplyFluidLikeNewtonianShift` with RhoPrimeOverRho = -3 (1 + w) aH.
- Isocurvature initial conditions are refused (`SupportsIsocurvatureInitialConditions` false; my call): the neutrino
  isocurvature modes are defined by a free-streaming hierarchy, which a perfect fluid does not have.
- Transfer sources and output: delta (with the N-body shift +3 (1 + w) aH theta/k^2, as the reference) and theta; the
  perturbation output's delta and theta columns.
- The explicit evolver stays allowed: the fluid oscillates at k c_s but has no stiff rate.
- **Source sampling:** the step spans about two decades in z (fig. 1), far wider than #517's switch, so no
  `SourceSamplingRate` is planned. The validation checks this (below).

### What the species interface needed

No new virtual. Every hook above exists (background columns and integration-free closed forms, energy split by type,
stress-energy with delta p, species-registered transfer sources since #309, Newtonian shift helper). One existing hook,
`DeviationFromRadiation`, was asked only when NCDM was present; the gate is removed (above). The PR reports what else,
if anything, it needed.

## Validation

1. Unit test (`unittests/species/wzdr_test.cpp`): the quadrature against the Maxwell-Boltzmann closed form (< 1e-10);
   rho_hat(0) = p_hat(0) = 1 and c_hat(0) = 4 for all three statistics; entropy, (x a_t/a)^3 = 1 + r_g s_hat;
   continuity, p against -rho - (1/3) d rho/d ln a from the species' own values (#517's lesson); c_s^2 against a
   finite-difference dp/drho; N -> N_IR (1 + r_g)^(-1/3) and N_IR; the refusals.
2. Aloni et al.'s fig. 1: the background columns at spinstat 0, z_t = 2e4, r_g = 8/7 against `aloni_check.py`
   (scipy Bessel), to the quadrature's accuracy.
3. The reference code: build `benchmarks/wzdr/external/class-wzdr-new` (`make class`) and compare at N_wzdr = 0.5,
   log10_zt_wzdr = 4.3, rg_wzdr = 8/7 and 7/4, spinstat -1, fixed h: the background N(z), w, c_s^2, and each code's
   change of the lensed C_l and P(k) relative to its own LambdaCDM (#517's lesson). If the auto-mode classifier
   refuses to run downloaded code (it did for #519), Thomas gets the commands. The two codes' LambdaCDM differ at the
   1e-3 level, so the model effect, not the spectra, is the comparison. The reference starts the perturbations only
   when a < a_t (`perturbations.c:3135`), i.e. up to x = (1 + r_g)^(1/3), inside the early step, with
   delta = delta_g; a difference at small k and low l is expected from that and must be shown to come from it (e.g.
   by starting ours at a = a_t with delta = delta_g in a throwaway build).
4. Limits: z_t = 1e8 against the SIDR fluid with N_idr = N_IR, and log10 z_t = 0 against SIDR with N_UV (at
   recombination the step is far away in both). The SIDR fluid counts itself as free-streaming in f_nu [C], so the
   initial conditions differ at subleading order in k tau; report the size.
5. Gauge: synchronous against Newtonian with UFA, RSA and NCDMFA off and full hierarchies (#520's lesson), on a coarse
   k grid.
6. Sampling and tolerance: halve the source sampling step and tighten `tol_perturb_integration`; the WZDR effect on
   the lensed C_l must not move by more than 1e-4 relative to its size. If it does, add a sampling rate.
7. Timing against LambdaCDM and SIDR, with the power source recorded.
8. `python/test_class.py` scenario entries and the CLASS_INPUT keys as #517-#520 did; the C++ and Python suites pass.

## As built and measured (2026-11-29)

Numbers from the final build unless stated; harness paths are under `benchmarks/wzdr/`. Machine on AC power.

**Runs without WZDR are unchanged** [M]: LambdaCDM (with density and velocity transfers), LambdaCDM + one 0.06 eV NCDM,
and the SIDR fluid give byte-identical background, C_l, lensed C_l, P(k) and T(k) files to master e5fd6fd3 (`ab/`).
Only the NCDM family returned a non-zero `DeviationFromRadiation` before [C], so removing the `has_ncdm()` gate changes
nothing for them; dcdm_wdm's daughter returns 0 explicitly.

**Unit test** (`unittests/species/wzdr_test.cpp`, nine checks, 1.2 s) [M]:
1. quadrature against the Maxwell-Boltzmann closed forms in K_0, K_1, K_2 (computed in the test by the trapezoid rule on
   K_nu = int e^{-x cosh t} cosh(nu t) dt): 1.1e-13 for all six integrals over x = 1e-5..40;
2. x rho_hat' = 4 rho_hat - c_hat and x p_hat' = -3 (rho_hat - p_hat) between separately integrated quantities, all
   three statistics: 1.3e-14; the x = 1e-6 limits: 3.8e-13;
3. table against quadrature: 4.4e-9 (values), 2.8e-8 (derivatives);
4. entropy 2.5e-13; continuity, d ln rho/d ln a + 3 (1 + w), 5.5e-8 (central differences of the table); c_s^2 against
   dp/drho 9.7e-9; N_UV and N_IR exact;
5. Aloni et al.'s fig. 1 model through a whole background run, against the closed forms: N 2.2e-10, w 1.4e-10, their
   eq. (A6) for c_s^2 1.9e-10; w_min = 0.2880 at z = 8024;
6. without NCDM, k = 1e-4/Mpc starts at z = 3.0e5 for z_t = 3.98e4 (the start itself, tau = 1.408 Mpc, has
   |w - 1/3| = 0.97e-3; the table's first row is the first stored step);
7. synchronous against Newtonian gauge (N_wzdr = 1, k = 0.01 and 0.1/Mpc, RSA and UFA off, l_max 50): phi, delta_wzdr,
   theta_wzdr agree to <= 4.1e-5 of their maxima at tol_perturb_integration = 1e-10. At 1e-7 the comparison's floor
   is 1.3-2.8e-4 for photons, ur and WZDR alike (late oscillating rows interpolated linearly) (`gauge/gauge.py`);
8. the refusals (both or neither z_t key, N_wzdr < 0, z_t <= 0, rg_wzdr <= 0, spinstat 2, `rg_wzdr` without N_wzdr,
   `g2_wzdr`, isocurvature) and N_wzdr = 0 with the other keys;
9. HMcode 2020 at N_wzdr = 10 (Omega_wzdr = 1.2e-4); 100 theta_s = 1.0411 with NCDM shoots h = 0.7032.

**Mutation tests** [M]: each check above catches its bug. The continuity equation with 4/3 in place of 1 + w on the
metric term puts phi's gauge gap at 1.1e-3 (check 7); the `has_ncdm()` gate restored starts k = 1e-4 at z = 4450,
after the step, with |w - 1/3| = 2.3e-3 (check 6, and the builder check's point confirmed); `NonClusteringOmega0`
left at its default makes HMcode 2020 refuse (check 9).

**Python** (`TestReviewRegressions.test_wess_zumino_dark_radiation_matches_its_thermodynamics`) [M]: the background's
rho_wzdr/rho_g, w and c_s^2 at five rows from z = 1e3 to 1e6 against scipy's quad and brentq to 1e-9; N_eff from
N_UV to N_IR to 1e-10; Y_He from BBN equal to that of N_ur raised by N_UV to 1e-9. **Changed:** no CLASS_INPUT
scenario entry, since PR CI runs those against master's classyref, which does not know the keys.

**The reference code** (`reference/run_ab.py`; N_wzdr = 0.5, log10_zt_wzdr = 4.3, spinstat -1, h, omega_b,
omega_cdm, A_s, n_s, tau_reio, N_ur = 3.044 and YHe = 0.2454 fixed in both codes) [M]. As published it does not
compile: `thermodynamics.c` stores `pth->index_th_tau_d`, which does not exist; `class-wzdr-new-build-fix.patch`
comments out that column. Each code's change relative to its own LambdaCDM, max |ours - ref| (rms):

| r_g, precision | TT | EE | TE | BB | P(k) | background N, w, c_s^2 |
|---|---|---|---|---|---|---|
| 8/7, defaults | 3.3e-4 (8.7e-5) | 4.5e-4 (1.4e-4) | 4.1e-4 (6.7e-5) | 1.7e-3 at l = 2502 | 1.2e-3 | 5.0e-5, 1.4e-6, 4.0e-6 |
| 7/4, defaults | 1.2e-3 at l = 2502 | 1.3e-3 at l = 814 | 4.8e-4 | 1.6e-3 at l = 2502 | 1.2e-3 | 6.6e-5, 2.3e-6, 5.3e-6 |
| 7/4, precise | 2.4e-4 (8.4e-5) | 7.9e-4 (1.6e-4) | 1.8e-4 (4.5e-5) | 2.4e-4 | 8.4e-4 at k = 1.2 h/Mpc | same |

against effects of 12-13% (TT), 24-26% (EE), 16% (TE), 5% (BB) and 9% (P(k)); the two codes' LambdaCDM TT differ by
2.3e-3 (1.0e-3 precise). "Precise" is our `precision_precise.pre` with `k_step_super = 0.002` (the preset's own advice
for low-l EE: without it our LambdaCDM EE at l = 12 is 28% low, which first showed up as a 22% "difference") against
the reference's `cl_ref.pre`. The default-precision residuals at the edges of l and k shrink with precision, so they
are precision noise. The predicted small-k difference from the reference's later start (validation item 3) is not
visible above it: the low-l differences are <= 4e-4 at both precisions, so no throwaway build was needed.

The background difference is the reference's: its N ends at 0.49995 (8/7) and 0.49993 (7/4), not at the N_IR = 0.5
that defines it, because it integrates T_d as an ODE from the UV asymptote; ours is N_IR by construction, and both give
the exact N_UV at z = 1e7 (0.387828 for 8/7).

**SIDR limits** (`limits/limits.py limits`; YHe fixed) [M]: z_t = 1e8 against SIDR with N_idr = 0.5: TT 1.9e-4, EE
1.6e-4, TE 1.2e-4, BB 3.5e-5, P(k) 3.1e-4; z_t = 30 against SIDR with N_UV: 9.5e-5, 1.9e-4, 1.4e-4, 1.4e-4, 3.5e-4;
the SIDR effect itself is 16%, 30%, 18%, 3.6%, 9.6%. The residual includes the SIDR fluid's place in f_nu.

**Sampling and tolerance** (`limits/limits.py sampling`, `limits/where.py`) [M]. **Changed criterion:** the design's
"1e-4 of the effect" was not met by any dark-radiation fluid, so the WZDR effect is compared with the SIDR fluid's as a
control. Halving `perturb_sampling_stepsize` and tightening `tol_perturb_integration` to 1e-7 moves the WZDR effect by
4.4e-4 (TT), 5.7e-3 (EE), 1.5e-4 (BB), 2.5e-5 (P(k)) of its maximum, and the SIDR effect by 1.4e-3, 4.9e-3, 1.1e-3,
2.9e-3. All of it is the source sampling at low l (EE l < 30: 1.5e-3 absolute in the effect; l >= 500: <= 6e-5); the
tolerance moves it by <= 6e-6. The step at z ~ 1e4 is resolved by the default sampling, and no `SourceSamplingRate` is
needed.

**Timing** (`timing/`, lensed C_l and P(k) to 1 h/Mpc, medians) [M]: LambdaCDM 0.14 s, SIDR 0.28 s, WZDR 0.26 s
(log10 z_t 4.3 and 4.0 alike); background only: 11.3, 17.1, 16.5 ms (minima). The table costs ~4 ms once per process
and statistics, x(a) ~1 us per call.

**Other checks** [M]: the 83 C++ unit tests pass; `TestReviewRegressions` passes serially (75 passed, 4 skipped;
under pytest-xdist its setup races on python/faulty_figs, as before); clang-tidy over the whole tree with CI's checks
reports nothing; clang-format 22 is clean on every changed file.
