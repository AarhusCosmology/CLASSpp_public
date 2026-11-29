# Cold NEDE's trigger as fuzzy dark matter, and an ultra-light axion species (2026-11-29)

**Status 2026-11-29:** approved by Thomas ("Approved, please built!") and built; see "As built and measured" at the end,
which also lists where the build departed from the design and why. A builder check (a fresh reader planning from
this file against the code, TriggerCLASS and Passaglia & Hu) had corrected one claim about TriggerCLASS and raised the
accuracy bar and the standalone ULA's mass range; both are settled below as my calls. The seventh and last of the H0
World Cup (arXiv:2607.13283) models missing from CLASS++: cold NEDE's fourth parameter Omega_phi. Thomas chose approach
A below (a general ultra-light axion species that NEDE uses as its trigger); the other calls are mine and are marked as
such.
Evidence tags: [M] measured here, [C] the code says so, [P] the literature says so, [D] derived here.

## The model

Cold NEDE (Niedermann & Sloth 1910.10739, 2006.06686; the World Cup sec. "Cold New Early Dark Energy") has two fields:
the NEDE field psi, trapped in a false vacuum (a cosmological constant f_NEDE H_*^2), and a trigger phi with
V = m^2 phi^2 / 2. The vacuum decays in a first-order transition when H = H_* = 0.2 m (TriggerCLASS's
`H_over_m_NEDE`), after which the NEDE fluid has w = c_s^2 = w_NEDE [P]. CLASS++ has this since #443, validated
against TriggerCLASS to 2e-3 [M, 2026-09-23], with the trigger as a clock: its delta_phi/phi' sets the junction
conditions and does not depend on its amplitude, so it was left out of the budget and frozen after the transition [C].

The World Cup's fourth parameter gives the trigger an amplitude. After the transition the trigger, an ultra-light field
of mass m = H_*/0.2 (~100/Mpc, ~1e-27 eV), keeps oscillating and is fuzzy dark matter, with present density
Omega_phi ~ 0.4 ((1 + z_c)/5000)(phi_ini/M_Pl)^2 (1 - f_NEDE) [P]. The World Cup samples
f_NEDE in [0, 0.3], log10 z_c in [2.8, 3.7], 3w in [1, 3], Omega_phi in [0, 0.3] [P], with TriggerCLASS
(`Omega0_NEDE_trigger_DM`), which reaches z_c and Omega_phi by shooting m and phi_ini [C].

The data keep the trigger small: the World Cup finds Omega_phi < 0.0030, 0.0027, 0.0028 and 0.0026 for its four data
combinations, with log10 z_c = 3.455 +- 0.044 (CMB+BAO+SN) [P]. But its prior runs to 0.3, and there the trigger is not
small: at Omega_phi = 0.15 (TriggerCLASS's example input, beside omega_cdm = 0.126 at h = 0.71) it is ~40% of the dark
matter and a large fraction of rho_tot at z_c [D, order of magnitude], so it moves H_* and z_c, and its perturbations
(a Jeans scale k_J ~ a_eq sqrt(m H_eq)) suppress small-scale power.

**Accuracy bar (my call):** accuracy where the data put Omega_phi (validated at 0.003 and 0.01), robustness (it runs, and
the physics is the scheme's) over the whole prior. Effects that only matter at a large trigger share are documented,
not engineered: the step in rho at the switch (rho_ef - rho_field ~ (3/2)(H/m) rho sin 2 theta, up to 15% of the
trigger's density at m/H_* = 10, i.e. ~2% in H at Omega_phi = 0.15 and ~5e-4 at 0.003 [D, the builder check's
estimate]); the cycle-averaged H in the matching; Passaglia & Hu's slower convergence under backreaction; and CMB modes
that have k/(am) >> 1 at the switch, outside their validated k/am <~ 1 (the trigger's am there is ~0.05/Mpc), which
the Jeans suppression keeps small.

It oscillates ~1e5 times by today, so it cannot be followed by the Klein-Gordon equation throughout. TriggerCLASS
switches to the effective fluid of Passaglia & Hu (2201.10238) once H/m < `NEDE_trigger_fluid_H_m` (0.01 in its
example) [C]. That scheme [P]:

- **Background.** At the switch tau_* (m/H_* > 1) write phi = phi_c cos(m(t - t_*)) + phi_s sin(m(t - t_*)) with
  auxiliary fields obeying (time in units of 1/m, h = H/m)
  phi_c'' + 2 phi_s' + 3h (phi_s + phi_c') = 0 and phi_s'' - 2 phi_c' + 3h (-phi_c + phi_s') = 0.
  Match phi_c = phi, phi_c' + phi_s = phi', and choose the two free conditions
  phi_{c,s}''/phi_{c,s}' = kappa = -(h/2)(3 - (m/H^3) dH^2/dt) at t_*, which suppresses the fast modes to
  O(m/H_*)^-3. Then rho_ef = (m^2/2)(phi_c^2 + phi_s^2 + phi_c'^2/2 + phi_s'^2/2 - phi_c phi_s' + phi_s phi_c')
  matches the cycle-averaged rho to O(m/H_*)^-3 (< 1e-3 at m/H_* = 10), and is evolved after t_* with
  w = (3/2)(H/m)^2, the asymptotic effective-fluid equation of state. With phi_c = phi and phi_s = phi' - phi_c' the
  two constraints are a 2x2 linear system for phi_c', phi_s'; TriggerCLASS writes its solution in closed form in H
  and H' (background.c:2272-2280) [C], a cross-check for ours.
- **Perturbations** (synchronous gauge). delta_phi'' + 2 aH delta_phi' + (k^2 + a^2 m^2) delta_phi = -(h'/2) phi' until
  the switch; then delta_phi_{c,s} with the same constraints (their eqs. 3.6-3.7 give the auxiliary equations),
  from which delta_rho_ef, delta_P_ef and (rho + P)_ef theta_ef (their eq. 3.8) seed a generalised-dark-matter fluid
  with c_s^2 = c_{s phi}^2 + (5/4)(H/m)^2, c_{s phi} = (am/k)(sqrt(1 + (k/am)^2) - 1), and c_a^2 from w (their
  eqs. 3.9-3.11, 3.16). Matching error ~1e-3 at m/H_* = 10 and k = k_J.

## Why it is a goal

As for #517-#522: each World Cup model as correct physics, one PR each, so that CLiENT can later rank them by Bayesian
evidence; each PR records how far the species interface stretches. Thomas chose to build the trigger as a general
ultra-light axion (ULA), usable on its own as fuzzy dark matter: the field-to-fluid switch is the hard part and is
useful beyond NEDE, and the coupling (the transition time and the junction conditions read the trigger) belongs in a
composite, as `feedback-all-species-equal` asks.

## Goals, non-goals, anti-goals

Goals:
- `UltraLightAxionSpecies` (V = m^2 phi^2/2): Klein-Gordon until m/H_*, then Passaglia & Hu's effective fluid, in
  the background and the perturbations; standalone as fuzzy dark matter with a present density.
- NEDE becomes a composite of its fluid and a ULA trigger, with the World Cup's four parameters as input keys:
  f_NEDE, z_c (or log10 z_c), w_NEDE, Omega_phi.
- Omega_phi = 0 is the current model (the trigger a clock) to ~1e-5.
- Validated against TriggerCLASS at Omega_phi > 0, against the scheme's own convergence in m/H_*, and in limits.

Non-goals:
- Other potentials (the cosine of AxiCLASS, anharmonic corrections at large phi_ini/f): the trigger's is quadratic.
- The Newtonian gauge (NEDE is synchronous-only [C]; Passaglia & Hu work in synchronous gauge).
- Isocurvature initial conditions for the ULA.
- Nonlinear modelling of fuzzy dark matter (Halofit/HMcode do not know the Jeans suppression; a warning is enough).
- A background-module seam for species that switch their integration variables (see Approaches).

Anti-goals: changing any run without NEDE or a ULA (byte-identical to master); module code that names the species.

## Approaches

**A. A general ULA species; NEDE a composite of its fluid and a ULA trigger (chosen by Thomas).** Approaches for its
parts, my calls:

**Background: a private solve at construction (chosen).** The ULA's background depends on H(a), which until today it
took from nothing: CLASS++ integrates the background in one evolver call from a_ini to a = 1, with no point at which a
species may replace its integration variables [C] (the axion design of 2026-07-14 deferred exactly this switch). But
NEDE already places its transition at construction from the densities every other species gives before the
background is solved (`BackgroundDensityOverH0Sq`; species with integrated backgrounds refuse) [C], and the shooting of
z_c and Omega_phi needs the sector's background before the main one anyway. So the ULA (and the NEDE composite, for its
sector) integrates its own Klein-Gordon equation privately, in ln a, with H^2 from the other species' closed forms plus
its own density (and NEDE's), applies the matching at m/H_*, integrates the effective fluid to a = 1, and tabulates
phi, phi', rho, p. The main background then reads the table like a closed form: no integration variables, no module
change. **The closure is in the private H too (my call, from the builder check):** it is built after, but its density
is known without iteration because the ULA's present density is an input, Omega_Lambda = 1 - Omega_k - (the species
built so far) - Omega_target (- NEDE's today, for the trigger). Without it the scheme held only where Lambda is
negligible at the switch (fuzzy dark matter, the NEDE trigger: ~1e-9 of rho_tot); with it a light ULA (m <~ 1e-30 eV,
or m < 10 H0, which never switches and stays Klein-Gordon to today) is right too. A closure that is not Lambda (a fluid,
a scalar field) is approximated as Lambda in the private H, which matters only for a ULA still in Klein-Gordon at
z <~ 10; documented. The validation checks the private H against the main background's.
- *Rejected: a module seam* (the background integrated in segments, with a species remapping its variables at a
  requested scale factor). Generic and clean, but a change to the background loop and its dense output for one species,
  and the shooting would still need a private solve.
- *Rejected: Klein-Gordon to today* (TriggerCLASS's default without `NEDE_trigger_fluid_H_m`): 10+ minutes [P, our
  2026-09 note].

**Switch epoch: m/H_* = 10 by default (my call).** Passaglia & Hu's reference scheme: matching error < 1e-3 in the
background, ~1e-3 in the perturbations at k = k_J [P]. It is also where the main background table still resolves the
oscillation the perturbations read (phi' enters the delta_phi source): 90 rows per period at the default
`back_integration_stepsize` 7e-3, against 9 at TriggerCLASS's m/H = 100 [D], which #521 showed breaks interpolation
(P(k) negative at 30 rad per e-fold). A precision parameter (`ula_switch_m_over_H`) sets it; for NEDE it must exceed
1/H_over_m (5 by default), since the junction conditions read the trigger's Klein-Gordon perturbation at a_*. The
validation measures 10 against 20 and 30.

**Matching: Passaglia & Hu's constraints (chosen)** rather than the instantaneous density at the switch, which makes an
O(m/H_*)^-1 error (10% at 10) [P]. TriggerCLASS uses the same constraints, with the instantaneous H and H', in the
background (background.c:2272-2280) and in the perturbations (with h' from pvecmetric, perturbations.c:5956-6000), and
Passaglia & Hu's c_s^2 (perturbations.c:11851) [C]; its cycle-integral variables appear only in commented-out prints.
So at the same switch epoch the two codes run the same scheme, and a gap beyond the 2e-3 of the three-parameter
comparison is a bug, not a difference of method. (Its background switches a factor 1.05 in H later than its
perturbations [C].) Their constraints use the
cycle-averaged H; with a trigger that is a large part of rho_tot, H oscillates (relative amplitude ~
(3/2)(H/m) times the trigger's share) and the instantaneous H in kappa makes an O((H/m)^2) difference in a term already
O(H/m) [D]. The builder uses the instantaneous H and the validation measures the switch convergence.

## Design

### `UltraLightAxionSpecies` (species/ultralight_axion.{h,cpp}, kTypeName `ula`)

- Standalone keys: `m_ula` in eV (the fuzzy-dark-matter convention, converted to 1/Mpc) and one of `Omega_ula` /
  `omega_ula`, the present density; the initial field (frozen by Hubble friction, phi' = 0 at a_ini) is shot to it
  inside the private solve (rho_today grows monotonically with phi_ini; the backreaction on H makes it nonlinear) (my
  calls for the key names).
- Background: the private solve above. EnergyType::Other (w from -1 to ~0: dark energy while p < 0, matter after, as
  the background's split does) [C]. `BackgroundDensityOverH0Sq` from the table, so species built after it (NEDE) see
  it. GetOmega0 = rho(1)/rho_crit. Rho, P, PPrime from the table (p from continuity after the switch:
  p = w rho exactly as the fluid is defined; before it, the field's own p).
- Perturbations: two regimes owned by the species (#443 interface): Klein-Gordon (delta_phi, delta_phi') before the
  switch, effective fluid (delta, theta) after, with Passaglia & Hu's matching in `CopyPerturbationsAcrossSwitch` and
  their c_s^2 and c_a^2. Stress-energy in CLASS's scalar-field convention before the switch, the fluid's after. Initial
  conditions delta_phi = delta_phi' = 0 (frozen field; NEDE's trigger does the same [C]). Synchronous gauge only.
- Matter classification: `ClustersAsMatter` true (fuzzy dark matter is in P_m, as in axionCAMB), `IsColdMatterSpecies`
  false, so P_cb and P_m differ. `WarnIfNonlinearUnreliable` warns that Halofit/HMcode ignore the Jeans suppression.
- Factory position: after every species with a closed-form density, before NEDE. A standalone ULA beside NEDE is
  refused (my call): each private solve would miss the other's density (f_NEDE H_*^2 is ~10% of rho_tot near z_c).

### NEDE as a composite (species/nede_species.{h,cpp})

The collection entry stays "NEDE" (dot syntax `NEDE.z_star` and the module lookups unchanged). Children: the NEDE fluid
(the current NEDESpecies physics without the trigger) and a ULA trigger.

- Keys: `f_NEDE`, `w_NEDE` (default 2/3), `H_over_m_NEDE` (default 0.2), exactly one of `m_NEDE` (1/Mpc) / `z_c_NEDE` /
  `log10_z_c_NEDE` (new; the World Cup's parameter), and `Omega_trigger_NEDE` (new, default 0) (my calls for the
  names).
- The composite's private solve integrates the trigger with H^2 = (others) + rho_trigger + rho_NEDE, where
  rho_NEDE = f_NEDE H_*^2 before a_* is known in advance (H_* = H_over_m m); a_* is where H falls to H_*. Given z_c, m
  is found by a root search (larger m, earlier transition); given Omega_trigger_NEDE, phi_ini likewise. Nested 1-D
  searches or a 2-D Newton: the builder's call, under ~20 ms per construction.
- Omega_trigger_NEDE = 0: the trigger is a tracer (amplitude 1, no stress-energy, out of the budget), the current model.
- The composite owns both approximations (children are not in the collection, so they cannot own one [C]): the NEDE
  transition at a_* and the trigger's switch at a_switch (both a-dependent only); it tells each child its regime and
  forwards the switch copies. The junction conditions at a_* read the trigger child's delta_phi/phi' (unchanged
  formula [C]).
- **What the species interface needed:** expected nothing new (composite-owned approximations are the existing
  interface used at composite level). The PR reports what it actually needed.

### Removed

The trigger's background integration variables in NEDE (index_bi_phi_, index_bi_phi_prime_): the trigger is now
tabulated. This changes NEDE runs by the difference between the two integrations of the clock; the validation bounds it.

## Validation

1. Unit tests: the private H against the main background's H(z) (to ~1e-7: the same densities, the closure
   estimated from the target); the private solve against an independent integration (Python/scipy in the test suite, or an RK4 in
   the C++ test) of the Klein-Gordon equation to late times for a tracer ULA in a fixed background (the matching and
   w = 3/2 (H/m)^2 give rho today to < 1e-3, per Passaglia & Hu); the matching constraints reproduce their fig. 2
   scaling (matching error ~ (m/H_*)^-3) in the tracer limit; continuity (#517's lesson) on both sides of the switch;
   the shooting returns Omega_ula, Omega_trigger_NEDE and z_c to 1e-6; refusals.
2. Omega_trigger_NEDE = 0 against master's NEDE (f = 0.1, z_* ~ 3000): C_l and P(k) to ~1e-5.
3. TriggerCLASS (`/Users/au192734/Projects/NEDE_CLASS`, built in a scratch copy; settings in our 2026-09 note) at
   f_NEDE = 0.1, z_c = 3000, w = 2/3, Omega_phi = 0.003, 0.01 (accuracy) and 0.15 (robustness, and a check of the
   implementation, since the scheme is the same), `NEDE_trigger_fluid_H_m` = 0.1 (our switch epoch): the trigger's
   background rho(z); each code's change of the lensed C_l and P(k) relative to its own LambdaCDM (#517's lesson); and,
   since the trigger's effect at 0.003 is small, each code's change between Omega_phi = 0 and Omega_phi > 0 at fixed
   other parameters, which isolates it.
4. Switch convergence: m/H_* = 10, 20, 30 (the last with a finer background table): C_l and P(k) changes.
5. Limits: a heavy standalone ULA (m_ula = 1e-18 eV) is CDM (P(k) and C_l against omega_cdm raised by omega_ula);
   P(k) of a 1e-22 eV ULA as all the dark matter against Passaglia & Hu's fitting formula for the transfer function
   (their sec. 4) within its stated accuracy.
6. Gauge: not applicable (synchronous only); the Newtonian gauge is refused for both.
7. Timing against master's NEDE, with the power source recorded.
8. A `TestReviewRegressions` method (not a CLASS_INPUT entry: PR CI runs those against master's classyref); the C++
   and Python suites; clang-tidy and clang-format.

## As built and measured (2026-11-29)

Numbers from the final build unless stated; harnesses under `benchmarks/nede_trigger/` (master binary
`class_master_981f60ea`, TriggerCLASS 174227ad exported and built in `external/TriggerCLASS`). AC power; the machine was
loaded (load average 17-50 from other processes), so timings are interleaved medians.

### Where the build departed from the design

- **The effective fluid's w is -(3/4)(dH/dt)/m^2, not (3/2)(H/m)^2** (my call, measured). The cycle average of the WKB field
  phi = a^-3/2 chi, chi'' + (m^2 - 9H^2/4 - (3/2) dH/dt) chi = 0, gives rho a^3 ~ 2m^2 - (3/2) dH/dt and p a^3 ~
  -(3/2) dH/dt to O(H/m)^2: Passaglia & Hu's (3/2)(H/m)^2 in radiation domination, where they calibrated it, and (9/8)(H/m)^2
  in matter domination, where their fig. 4 shows P_ef/rho_ef leaving theirs. Against an independent Klein-Gordon integration
  to m/H = 2000 (unit test, check 1), a tracer switching in matter domination keeps 3.6e-3 of rho today at m/H_* = 10
  with theirs, falling only as (m/H_*)^-2, and 5.7e-5 with this one; in radiation domination both give 6.3e-4, falling as
  (m/H_*)^-3 as they state. NEDE's trigger switches near equality (z_switch ~ 2000 for z_c = 3000). TriggerCLASS uses
  (3/2)(H/m)^2: its trigger's initial field for Omega_phi = 0.01 differs from ours by 1e-3 for this reason (8e-5 with
  theirs). The sound speed's (5/4)(H/m)^2 is their empirical radiation-era fit, kept: I found no derivation to generalise it.
- **The perturbations' initial densities use the background's split** (`PerturbationsModule::early_densities`, a module
  change). They split each species by its energy type, and a species of type Other by its pressure into rho_r += 3p and
  rho_m += rho - 3p, also when p < 0. Every composite is Other, so NEDE's vacuum (p = -rho) put 4 rho_vac into rho_m
  and -3 rho_vac into rho_r; for the modes that start late (k ~ 1e-3/Mpc starts at tau ~ 50 Mpc, near z_c) that moved
  low-l EE by 1.7e-3 and P(k) by 3.8e-4 against master's NEDE (a DarkEnergy species, which dodged it). They now call
  `AddToEnergySplit` (#520's per-child split, Other with p < 0 counted as dark energy), species by species in the old
  order. A frozen scalar field (axion EDE, Type3's field) put 4 rho into rho_m the same way: those runs move by 1.2e-5
  (EE, l = 19) and 3.3e-5 (P(k)), a correction. LambdaCDM, EMG and the pheno-axion fluid are byte-identical; NCDM,
  WZDR, DCDM_DR, IDM_IDE and quintessence move by <= 1.2e-6 (fast-math code generation of the reordered sums, amplified
  by the integrator) (`battery/`).
- **delta_phi = delta_phi' = 0 initially**, as CLASS's scalar field and TriggerCLASS. I first used a time shift,
  delta_phi = -phi' delta_g/(4aH), for a field already rolling at the start; it solves neither the synchronous-gauge
  equation nor the gauge transformation of the Newtonian adiabatic mode, which makes delta_phi vanish at leading order in
  k tau frozen or not (delta_phi_N = phi' psi tau/2 is cancelled by alpha phi' with alpha = psi tau/2).
- **A ULA that is already a fluid when the perturbations start** (m >~ 1e-20 eV) gets FluidSpecies' adiabatic delta
  written on delta_g, as CDM's 3/4 delta_g, which keeps its matter-era correction (1 - om tau/5): without it a 1e-18 eV
  axion missed CDM by 7e-5 in low-l TT/EE from the late-starting modes.
- **Tested and dropped:** a refresh of the perturbation workspace at species-owned switches (the evolvers already leave it
  at the switch time: h' bit-identical before and after, ndf15, rkdp45 and etd); Passaglia & Hu's cycle-averaged H in
  the matching constraint (a second match with rho_ef in H moved no spectrum).
- **Smaller:** CompositeSpecies does not forward `AddBackgroundOutput`, so NEDE does (its (.)rho_NEDE column had gone);
  a tracer trigger writes phi and phi' columns but no density; "never switches" is a finite sentinel (infinity is
  undefined behaviour under -ffast-math); the Klein-Gordon steps are 0.025 rad of phase and at most 0.05 in ln a.

### What the species interface needed

- `BaseSpecies::ReadApproximationsFrom(owner, first_slot)`: a child reads its approximation regimes from slots its
  composite owns (`ApproximationRegime` resolves the owner's collection index). Two children may read one slot: the
  tracer trigger shares the transition's, since it ends there. Nothing else: the composite reports both counts and
  regimes, and its `CopyPerturbationsAcrossSwitch` adds the junction conditions after the children's own copies.
- The module change above (early densities), which is not an interface change.

### Validation

1. **Unit test** (`unittests/species/ultralight_axion_test.cpp`, 0.5 s): the private solve against an independent RK4
   integration of the Klein-Gordon equation to m/H = 2000, cycle-averaged over 20 periods: in radiation domination
   -6.2e-4, 7.2e-5, 8.7e-7 at m/H_* = 10, 20, 40; in matter domination -5.7e-5, -2.7e-6, -9.7e-7 (floor ~1e-6); the
   background and perturbation matching against TriggerCLASS's closed forms: 1e-17 and 2e-15 (the same scheme, solved
   differently); continuity 4.0e-6 (field) and 5.0e-7 (fluid), the interpolation between nodes; a standalone 1e-24 eV
   axion reaches omega_ula to 1e-10 and its private H is the main background's to 3.9e-8; NEDE with z_c_NEDE and
   log10_z_c_NEDE puts z_star at z_c to 1e-12, Omega_trigger_NEDE to 1e-9, and the rest of the universe at z_star is
   H_*^2 (1 - f_NEDE) to 6.7e-8 in the main background; 12 refusals.
2. **Omega_trigger_NEDE = 0 against master's NEDE** (f = 0.1, m = 316.23/Mpc): <= 1.1e-4 at the default tolerance,
   the integration noise of the reordered ODE system, and 2.7e-6 at tol_perturb_integration = 1e-8. Master froze its
   trigger at the transition, a kink in phi' where the junction reads it through the background spline: unfreezing it
   moves master by 8e-5. The trigger's phi' agrees with master's integration to 3e-5 (an amplitude, which cancels),
   H to 1e-12. The pinned TriggerCLASS ratios of `test_nede_spectra_match_triggerclass` are met to <= 1.2e-4.
3. **TriggerCLASS** (f = 0.1, z_c = 3000, w = 2/3, NEDE_trigger_fluid_H_m = 0.1, i.e. our switch), NEDE/LambdaCDM in
   lensed C_l over 30 <= l <= 2500: Omega_phi = 0.003: TT 9.8e-4, EE 1.3e-3; 0.01: 1.6e-3, 2.0e-3; 0.15: 9.2e-3,
   2.4e-2 (where the codes' different switch handling, TriggerCLASS's background switching at 1.05 x later H than its
   perturbations, and the background steps matter). The trigger's own effect (Omega_phi against 0) at 0.003, 1.2e-2 in
   TT and 2.0e-2 in EE, agrees to 6.7e-4 and 3.6e-4. Trigger mass: 1.8e-5 to 3.6e-5 at Omega_phi <= 0.01 (the codes'
   2e-5 offset in H(z)), 1.3e-3 at 0.15; initial field 1e-3 (the w above). At Omega_phi = 0 TriggerCLASS needs its
   Omega0_NEDE_trigger_DM = 1e-8, and at NEDE_trigger_fluid_H_m = 0.1 that run is 7.4e-3 off in EE (1.4e-3 at 0.01):
   its answer for a negligible trigger depends on its switch, ours (a tracer) does not. TriggerCLASS crashed after its
   shooting at Omega0_NEDE_trigger_DM = 0.003 (abnormal termination) and ran at 0.0030000001. (`triggerclass/`)
4. **Switch convergence** (Omega_phi against 0, l >= 30, against m/H_* = 80 on a 6e-4 table): at Omega_phi = 0.003 the
   default 10 is off by 7.2e-4 (TT) and 6.9e-4 (EE), 5% of the effect; 20: 5.2e-4, 6.1e-4; 30 on a 3.5e-3 table:
   2.7e-4, 2.8e-4 at no measurable cost; 50: 2.0e-4, 2.5e-4. At 0.01, 2.6e-3 and 2.9e-3 at 10. The generalised w did
   not change these: the perturbations dominate (Passaglia & Hu's matching converges slower than (m/H_*)^-3 through
   (k/am)^2 terms, and CMB modes have k/am of 1-4 at NEDE's switch). TriggerCLASS moves as much between its switches
   0.1 and 0.01 (EE 2.3e-3 at 0.003), though at 0.01 its default background table gives 0.7 rad per row, too coarse to
   be a reference. Kept 10 as designed; explanatory.ini gives the 30 recipe. (`triggerclass/gw/`)
5. **Limits:** a 1e-18 eV ULA for omega_cdm = 0.02 is CDM to 3.3e-7 in C_l and 1.6e-7 in P(k) at tolerance 1e-8 (3e-4
   at the default, integration noise of its fluid's theta at k = 7); a 1e-23, 1e-22, 1e-21 eV ULA as all the dark matter
   has T_rel = d_ula/d_cdm within 7e-3 of Passaglia & Hu's fit below k_1/2 (their stated accuracy 1e-2, without
   baryons), and k_1/2 within 0.23%, 0.33%, 0.44% (1.66, 4.82, 14.2/Mpc). (`limits/`)
6. **Gauge:** Newtonian refused for both; isocurvature refused for a ULA and for NEDE with a trigger density.
7. **Timing** (lensed C_l and P(k), l_max 2500): master NEDE 0.27 s, NEDE at Omega_phi = 0 0.26 s, at 0.003 0.30 s
   (the trigger's fluid evolved to today); construction ~10 ms with the shooting.
8. **Robustness** (`robust/`): the prior's corners (f_NEDE 0.3 or 0.01, log10 z_c 3.7 or 2.8, 3w 3 or 1,
   Omega_phi = 0.3), 100*theta_s shooting with z_c or m_NEDE given, HMcode with a ULA or a trigger (it warns), a light ULA
   that never switches (1e-32 eV, Klein-Gordon to today) and a frozen one (1e-34 eV): all finite and positive. At
   Omega_phi = 0.3 and z_c = 631 the trigger (~8e-29 eV, Jeans scale ~6e-3/Mpc) outweighs the CDM, and P(0.1/Mpc) falls
   a hundredfold.
9. Suites (rebased on #521): 85/85 C++ tests, the Python suite 215 passed and 7 skipped (serial), clang-tidy (whole tree, CI's checks) and
   clang-format clean. Four Python regression tests: the trigger against TriggerCLASS's NEDE/LambdaCDM, mass and initial
   field; a heavy ULA as CDM; fuzzy dark matter against Passaglia & Hu's fit; the existing NEDE tests unchanged.

