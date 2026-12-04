# The axion field parametrised by its peak: f_EDE, z_c and Θ_i, as AxiCLASS

Date: 2026-12-04
Status (2026-12-04): implemented as designed on branch `axion-field-peak` (issue #535). The seeds
are CLASS++'s own (not AxiCLASS's formulas, see "As built"); everything else as below. Measurements
in "As built and measured" at the end; the calendar steps after merge are still to do.

Evidence tags: [M] measured here, [C] the code says so, [P] earlier work not re-measured, [?] no
evidence.

## Problem

The H0 World Cup (arXiv:2607.13283, "Axion-like Early Dark Energy") ran AxiCLASS's exact axion
field, V = m²f²(1 − cos φ/f)ⁿ with n = 3. It sampled flat in the peak energy fraction
f_EDE ∈ [1e-4, 0.3], its location log10 a_c ∈ [−4, −3] and the initial angle Θ_i ∈ [0.01, 3.1],
with φ'_ini = 0 [C] (Zenodo 21277319, `EDE/CMB_BAO_SNe_Mb/EDE/log.param`; copy in
`benchmarks/calendar_bugs/ede_field/worldcup/`, not committed). AxiCLASS finds m and f by a
two-dimensional shoot.

CLASS++ has the same field (`scf_potential = axion`, explanatory.ini 8g, PR #370): frozen
initial conditions φ = Θ_i f, φ' = 0, the full Klein-Gordon equation for the background and
the perturbations [C]. The only gap is the parametrisation. Today the field takes f_axion and
Omega_scf (its density today) and shoots m [C]. It cannot take (f_EDE, a_c), and an EDE field
has no useful density today: 2e-7 to 5e-7 of critical at the points below [M].

The H0 advent calendar's door 24 (24 December) has to show the World Cup's model. It currently
runs the `pheno_axion` fluid (ClientCluster `grendel/calendar/models.py`, slug `ede`), a
generalised-dark-matter approximation of the field [C]. Its training job is held until this is
done. Deadline: merged by about 18 December.

### What the World Cup ran, checked against AxiCLASS ae9609e

- f_EDE is the largest Omega_scf = ρ_scf/ρ_crit on the background table, and z_c is the
  redshift of that row. The target `log10_axion_ac` is log10(1/(1 + z_c))
  (`source/background.c` 2450-2470, `source/input.c` 2034-2041) [C].
- `n_axion_security = 2.09` and `security_small_Omega_scf` drop the field's perturbations
  late on only for n < 2.09 (`perturbations.c` 7545, 7635), so at n = 3 they never act [C].
- `scf_evolve_as_fluid` is off unless set (`input.c` 4491), and the log.param does not set it.
  `use_big_theta_scf` is read only in the fluid branch and in output column names [C]. The
  World Cup therefore ran the plain field, the physics CLASS++ already has. (Issue #535 listed
  these settings as possible trouble spots. They are not.)

### Measured with the existing code

`./class` built from master on 2026-12-04, background only, at the World Cup's best fit with
SH0ES (H0 71.76, ω_b 0.0226102, ω_cdm 0.128975, 3 × 0.0121266 eV ν), Θ_i = 2.68023, n = 3.
m was fixed through `scf_shooting_parameter`, with Omega_scf = 1e-9 in the budget [M]:

| m [1/Mpc] | f    | f_peak (table) | log10 a_peak | Omega_scf today |
|-----------|------|----------------|--------------|-----------------|
| 30        | 0.25 | 0.177          | −3.339       | 5.3e-7          |
| 69        | 0.186| 0.1084         | −3.546       | 3.9e-7          |
| 75        | 0.18 | 0.1024         | −3.567       | 2.4e-7          |

The World Cup's best point is f_EDE 0.1068 and log10 a_c −3.521, so m ≈ 65 and f ≈ 0.19 there.
Table rows are 0.007 apart in ln a [M]. A background-only run takes 0.05 s, including start-up.
A full run (tCl, pCl, lCl, mPk, halofit, defaults) takes 0.35 s, against 0.20 s for ΛCDM [M]
(M-series laptop on AC power, default threads).

The angle θ = φ/f obeys θ'' + 2aHθ' + a²m²n(1 − cos θ)ⁿ⁻¹ sin θ = 0, which does not contain f.
So m and Θ_i alone set a_c, up to the field's own small effect on H, and f sets f_EDE through
ρ_scf ∝ f². The table confirms it: m moves a_c and f moves f_EDE.

## Approaches

**A. A 2D shoot in CLASS++ (chosen).** The field takes f_EDE, z_c and Θ_i and shoots m and f
against its own peak. Shooting builds only the background: about 4 Newton steps of 4 evaluations
each at 0.03-0.05 s [?], so roughly 0.5 s per point. A calendar point costs tens of seconds to
minutes (door 18's re-run: ~170 s per evaluation per rank [P]), so the shoot adds about 1%.
Every door keeps one pipeline: CLASS++ gives the likelihood, and the pinned CLiENT gives the
fit and the evidence.

**B. CLASS++ forward in (m, f, Θ_i), and the evidence in (f_EDE, z_c, Θ_i) inside CLiENT.**
Rejected. Integrating in (m, f) needs the Jacobian and an indicator for the (f_EDE, z_c) box.
In those coordinates the box is a curved region whose edges carry posterior mass (Θ_i and z_c
are weakly constrained), and m and f stretch over decades across Θ_i (roughly f ∝ 1/Θ_i and
m ∝ 1/Θ_i² at small Θ_i) [?]. Either the network learns a cliff, or reweighting loses most
samples, including the ΛCDM-like plateau below f_EDE = 1e-4. Integrating in (f_EDE, z_c, Θ_i)
instead, and recovering (m, f) by Newton's method on the derived-parameter network, needs no
Jacobian. CLiENT's derived-coordinate views do this already (`derived/coordinates.py`,
`PivotSolve`, several pivots) [C], but only for profiles: the evidence does not run on views
[C]. Training would still follow the (m, f) posterior, and door 24's ln B would come from a
different pipeline than the other 24 doors. It is worth doing in CLiENT for its own sake, but
not for this deadline.

**C. The same shoot in Python, in a Cobaya theory wrapping classy.** Rejected. It costs the same
as A, nobody else can reuse it, and it lives outside the code it shoots.

**Input parameters alone.** `scf_shooting_parameter` fixes m and `f_axion` fixes f, and the
peak is already a derived parameter (`ScalarField.f_peak`, `.z_peak`) [C]. This runs, but it
samples a prior flat in (m, f), and Cobaya cannot put a flat prior on (f_EDE, z_c) through a map
that only CLASS knows. ln B depends on the prior, so this is not the World Cup's model.

**The budget: exact (chosen) or AxiCLASS's.** The field's density today is not known until the
background has been solved. AxiCLASS leaves it out of the closure (`Omega0_scf = 0`,
`input.c` 7762), so H at a = 1 differs from H0 by up to a few 1e-7 [C, M]. CLASS++ closes the
budget for every species, so the field's density today becomes a third unknown, with the
residual ρ_scf(today)/H0² − Omega_scf. This costs one more background evaluation per Newton
step.

## Design

### Input

The legacy field takes either Omega_scf, as today, or the peak:

    scf_potential     = axion
    n_axion           = 3
    Theta_initial_scf = 2.68
    f_peak_scf        = 0.1068     # largest rho_scf/rho_crit, in (0, 1)
    log10_z_peak_scf  = 3.521      # or z_peak_scf: exactly one of the two

The names repeat the derived parameters the run reports (`ScalarField.f_peak`, `.z_peak`), so
what goes in is what comes out. The fluid's keys (`log10_axion_ac`, `fraction_fld_ac`, `a_c`)
mean the sigmoid's a_c, a different quantity, and are not reused. `z` rather than `a` follows
NEDE's `z_c_NEDE`/`log10_z_c_NEDE` and the calendar's `log10_zc`. A dot-syntax instance takes
`<name>.f_peak`, `<name>.z_peak` and `<name>.log10_z_peak`, through `InputKeys` as its other
keys are taken. It is registered under its own name, so `<name>.f_peak` and `<name>.z_peak` are
both its input keys and the derived parameters that report them (`<name>.log10_z_peak` is an
input only):

    axion.type          = scalar_field
    axion.potential     = axion
    axion.n             = 3
    axion.Theta_initial = 2.68
    axion.f_peak        = 0.1068     # read back as the derived parameter axion.f_peak
    axion.log10_z_peak  = 3.521

The legacy field is registered as `ScalarField`, so it reads back `ScalarField.f_peak`.

Errors:
- f_peak without one location key, or with both;
- f_peak on a potential other than axion;
- f_peak together with Omega_scf (of either sign: the field cannot close the budget and be
  pinned by its peak), f_axion or m_axion, which are now what the shoot finds;
- f_peak outside (0, 1), or z_peak ≤ 0.

These checks must give the same answer in every build: the discovery build, every shooting
evaluation and the resolved build. DoShooting therefore writes the unknowns to keys of their
own, never to the user's m_axion, f_axion or Omega_scf. `scf_shooting_parameter` already does
this for m.

### The shoot

The field reports three ShootingTargets, solved by DoShooting's existing Newton branch. No
change to DoShooting or fzero_Newton is planned.

| target                        | residual                              | unknown       |
|-------------------------------|---------------------------------------|---------------|
| f_peak                        | f_peak − target                       | f (as ln f)   |
| location                      | ln a_peak − ln a_target               | m (as ln m)   |
| closure                       | ρ_scf(today)/H0² − Omega0_scf         | Omega0_scf    |

- The residuals keep the "units the data see" convention of `tol_shooting_deltaF`: Omega units
  for f_peak and the closure, and ln a for the location. With tolF = 1e-6 summed, the closure is
  as exact as every other Omega shoot in CLASS++.
- Shooting ln m and ln f keeps both positive under a full Newton step (fzero_Newton has no line
  search [C]). It also makes the map nearly linear: ln a_c ≈ −p ln m + const with p = ½ in
  radiation and ⅔ in matter, and f_EDE/(1 − f_EDE) ∝ f². This is my call. Measure it, and
  switch to plain m and f only if the corner tests prefer them.
- The peak residuals ignore Omega0_scf: Λ is negligible at z > 1000. So the Jacobian is block
  triangular and the closure converges in the first step.
- Seeds: m from a_c and Θ_i, then f from f_EDE and m. AxiCLASS's analytic radiation- and
  matter-era estimates (`input.c` 1569-1640, `background.c` 1060-1105; they work in their own
  units, m in H0 and `alpha_squared`, `power_of_mu`) are one source. If they are ported, credit
  Poulin and Smith (AxiCLASS) in the spec, the code comment, the commit and the PR. Omega0_scf
  is seeded by the field's post-peak scaling ρ ∝ a^(−6n/(n+1)) from a_c to today. dxdF for each
  seed is the inverse slope of its residual. Note that fzero_Newton's first finite-difference
  step is −dxdF·F0, which is zero when the residual is exactly zero.
- Failure stays a CLASS error (fzero_Newton's class_stop). In the calendar that becomes a
  non-finite likelihood, which CLiENT refuses.
- The calendar samples H0 (`models.py`) [C], so it adds no 100*theta_s target. With theta_s the
  system would be 4D, and every evaluation would also need thermodynamics. That works, but it
  is not measured here.

### A peak between table rows

`BackgroundModule::PeakEnergyFraction` (the f_peak, a_peak and z_peak of every species, PR #428)
returns the best table row [C]. As m varies, a_peak then jumps by whole rows (0.007 in ln a), so
the finite-difference Jacobian is zero or huge, and Newton fails.

The peak becomes the maximum of ρ/ρ_crit along the background interpolation (`background_at_tau`,
cubic splines in τ [C]) on [τ_{i−1}, τ_{i+1}] around the best row i, clipped to the table. This
is a 1D maximisation, done by golden section or Brent's method on −f, to about 1e-10 relative.
It is continuous in the parameters: when the best row hands over from i to i + 1, the spline's
maximum lies between them, inside both brackets. A peak at the table's end (a field still frozen
today) stays at the end.

This changes the derived output for every species, by O(step²) in f_peak and by up to half a row
in a_peak. That is intended: there is one definition of the peak, and the value reported is the
value shot at. The classy tests that compare f_peak with the table maximum to 12 places
(`test_pheno_axion_reports_its_peak_ede_fraction`, `test_composite_species_reports_its_peak_fraction`)
change to compare at that accuracy. The `PeakEnergyFraction` comment ("No sub-step
interpolation") is rewritten.

The species reaches the peak through its BackgroundModule (it already holds `bgm_`).
`PeakEnergyFraction` becomes public if that is the plain way to do it.

### Documentation

- explanatory.ini 8g: the peak keys, the errors above, and the reason they exist (AxiCLASS and
  the H0 World Cup).
- This spec is cited from `ScalarFieldSpecies`'s shooting hooks.

## Verification

1. **The shoot hits its targets.** At the World Cup's best point and at a few others,
   `ScalarField.f_peak`, `.z_peak` and the budget's Omega_scf agree with the inputs and with
   ρ_scf(today)/H0² to the shooting tolerance. Record the evaluations used. This is a classy
   test.
2. **The peak is smooth.** Scan m across several table rows at fixed f: a_peak(m) and f_peak(m)
   have no steps. Use finite differences at a step well below one row. This is a classy test.
3. **Corners and the bulk.** The 8 corners of (f_EDE, log10 a_c, Θ_i) ∈ [1e-4, 0.3] × [−4, −3] ×
   [0.01, 3.1], the face centres, and 50 random points from the calendar's base priors. All must
   converge. Record the evaluations and the time of the shoot and of a full run at the calendar's
   precision (`act_dr6.pre` [P]). Keep the harness in `benchmarks/calendar_bugs/ede_field/`
   (not committed).
4. **Against AxiCLASS.** Build ae9609e (`external/AxiCLASS`) and run the World Cup's best point
   with SH0ES (H0 71.7592, ω_b 0.0226102, ω_cdm 0.128975, ln10^10 A_s 3.06696, n_s 0.985358,
   τ 0.0587403, 3 × 0.0121266 eV with T_ncdm 0.71611 and N_ur 0.00441; f_EDE 0.106754,
   log10 a_c −3.52111, Θ_i 2.68023) with the log.param's settings. Compare m and f, and the EDE
   response C_l^EDE/C_l^ΛCDM and P^EDE/P^ΛCDM of each code: lensed TT, TE, EE, φφ and P(k).
   Using the ratio cancels baseline differences between the codes. Judge the differences
   against Planck/ACT noise, not as relative numbers. The table-maximum definition alone moves
   a_c by up to half a row (about 1.5e-3 in log10 a_c).
5. **Fluid against field.** Run `pheno_axion` and the field at the same (f_EDE, z_c, Θ_i)
   (best point, and a few posterior points). This measures what the calendar's door 24 changes.
6. **Resolution.** At the best point and at the corners z_c = 1e4 and Θ_i → 3.1, halve
   `back_integration_stepsize` and tighten the perturbation tolerances. The field's spectra must
   not move beyond noise. The n = 3 oscillation keeps ω/H roughly constant in matter domination
   (ω ∝ θ_amp² ∝ a^−1.5) [?], so the defaults should resolve it. Measure, because the heavy
   n = 1 axion did not resolve at defaults [P].
7. **Nothing else moves.** ΛCDM and the other calendar models give bit-identical spectra against
   master. Only the derived f_peak, a_peak and z_peak change. The local Python suite is compared
   against master, not against zero failures [P].

## After merge: the calendar

Pin the merge commit once the nightly reaches CLASSpp_public. Then, in ClientCluster
`grendel/calendar/models.py`, door 24:
- parameters `f_peak_scf` [1e-4, 0.3] and `Theta_initial_scf` [0.01, 3.1], plus a location;
- extra `scf_potential = axion` and `n_axion = 3`;
- new tech and prior notes, with the fluid notes removed.

For the location, the World Cup sampled log10 a_c ∈ [−4, −3]. The calendar's `log10_zc` ∈ [3, 4]
differs at the 4e-4 level in the box edges and the prior density. Sampling log10 a_c and passing
`log10_z_peak_scf` through a lambda gives the World Cup's prior exactly.

Checks: the laptop job path through the run's cobaya.yaml. Then Thomas builds on Grendel, syncs,
and replaces the held training job 7366348, whose model changes.

## As built and measured

Branch `axion-field-peak`, 2026-12-04. Harnesses in `benchmarks/calendar_bugs/ede_field/` (not
committed): `corners.py`, `ab/`, `vs_axiclass/compare.py`, `resolution/conv.py`. Laptop on AC
power.

**As built.** `BackgroundModule::PeakOfEnergyFraction` (public) returns the peak between rows
(golden section, 60 steps, on `background_at_tau`); `PeakEnergyFraction` answers the derived
f_peak, a_peak and z_peak from it. `ScalarFieldSpecies::CreateAxionFromPeak` builds the field;
the unknowns go to `scf_shooting_ln_m`, `scf_shooting_ln_f` and `scf_shooting_Omega`
(`<name>.shooting_ln_m`, ... for an instance). The seeds are CLASS++'s own: H at the peak from
the densities of the species built before the field (`BackgroundDensityOverH0Sq`, species of
type Other skipped), m = 2.5 H / sqrt(n (1 − cos Θ_i)^(n−1) sin Θ_i / Θ_i) (2.5 read off the
World Cup's best fit), f from f_EDE/(1 − f_EDE) = V(0.8 Θ_i)/(3H²) (AxiCLASS's seed takes the
same 0.8), the density today from a^(−6n/(n+1)) after the peak, and the inverse slope of the
place from −dln H/dln a at the peak. The field's "Not using attractor initial conditions" now
prints only at background_verbose > 0: a shoot builds the field a dozen times.

**The shoot** [M]. All 64 points of verification 3 converge: the 8 corners, the 6 face centres
and 50 random points on the calendar's base boxes (`corners_out.txt`). Background builds: median
14, max 18. Time of the background shoot: median 0.034 s, max 0.12 s (corner Θ_i = 3.1).
Residuals: |Δf_EDE| ≤ 4.3e-7, |Δlog10 a_c| ≤ 3.2e-7, |H(today)/H0 − 1| ≤ 2.1e-11. For scale,
the existing Omega_scf shoot leaves 1.6e-8 in H(today)/H0, and leaving the field's density out
of the budget (AxiCLASS's way) leaves 1.4e-7.

**The peak between rows** [M]. On an m scan at fixed f, the row peak moves in steps of 0.0070
in ln a (0 or one row per half-row step of a_c). The interpolated peak moves uniformly. It lies
above the best row by up to 6.5e-5 relative, and within half a row of it in ln a.

**Against AxiCLASS ae9609e** [M] at the World Cup's best fit with SH0ES (linear spectra, l ≤
5000, YHe 0.2454 in both; AxiCLASS with the log.param's precision, CLASS++ with
`pre/act_dr6.pre`). Unknowns: m 61.886 against 61.897 /Mpc, f 0.185162 against 0.185142, Omega
today 2.1959e-7 against 2.1993e-7 (AxiCLASS: 12 evaluations; its own "exact" z_c is 6.5e-5 in
log10 off its table row). The EDE responses C_l^EDE/C_l^ΛCDM agree:

| spectrum | max |Δ response| (l ≤ 2500) | χ²_CV (l ≤ 2500) |
|----------|---------------------------|------------------|
| TT       | 1.6e-4                    | 0.027            |
| EE       | 7.4e-4                    | 0.18             |
| TE       | —                         | 0.054            |
| φφ       | 5.1e-4                    | 0.000            |
| P(k), k < 1 h/Mpc | 1.1e-3          | —                |

χ²_CV is full-sky cosmic variance without noise, an upper bound. For scale, the EDE response in
TT is 0.15 at most, with χ²_CV 18 000. The ΛCDM baselines of the two codes differ more (TT
χ²_CV 2.4, EE 2.1) than their EDE responses do.

**Fluid against field** [M] (RECFAST in both, since pheno_axion needs it). With the calendar's
inputs (fraction_fld_ac = f_EDE, log10_axion_ac = log10 a_c) the fluid peaks at f 0.1004 and
log10 a −3.410, 0.11 later than the field. Its response differs from the field's by 9.9% in TT
(χ²_CV 8 000), 17.5% in EE (22 600), 4.4% in φφ and 5.2% in P(k). Matched to the field's peak
(fraction_fld_ac 0.1152, log10_axion_ac −3.639), it still differs by 8.9% in TT (6 000) and 19%
in EE (27 000). The cause is the background: the fluid's injection is twice as broad. Before the
peak it holds twice the field's fraction, and after it the field, which spends a stretch at
w ≈ +1, falls to 0.040 at log10 a = −3.3 against the fluid's 0.080. At Θ_i = 2.68 the fluid is
a different model, not an approximation of the field, so door 24 changes accordingly.

**Resolution** [M]. Calendar precision against a 4× finer background step (1.75e-3),
tol_background_integration 1e-10, tol_perturb_integration 1e-6 and perturb_sampling_stepsize
0.025: χ²_CV of the change ≤ 0.036 (best fit, and the corners f 0.3 with log10 a −4 and Θ 3.1,
or log10 a −3 and Θ 0.01), against 0.003 for ΛCDM. P(k) moves by ≤ 2.2e-4.

**Cost** [M] (`pre/act_dr6.pre`, linear, l ≤ 5000, 8 threads, AC): ΛCDM 1.36 s, the field 1.77 s
(+30%), the fluid 1.80 s.

**Nothing else moves** [M]. ΛCDM on the calendar base, the pheno_axion fluid, the axion field
set by Omega_scf, and cold NEDE: background, cl, cl_lensed, pk and pk_nl are identical to master,
value for value, both binaries built in one build directory. The Python suite fails the same 21
tests as master does (column goldens, classyref comparisons; `reference_local_python_suite`).
ctest passes 91 of 91, and clang-tidy with CI's checks is clean over the tree.

**After review (2026-12-04, PR #536).** The place of the peak must lie inside the background
table (after a_ini, before today), else a value error names the key; `log10_z_peak_scf = 400`
had given NaN seeds. The shoot's own keys (`scf_shooting_ln_m`, `_ln_f`, `_Omega`) are refused
outside a shooting build, as 100*theta_s refuses h: a `<root>parameters.ini` of a shooting run
carries them, and with them an edited peak would go unseen. `scf_shooting_parameter` is refused
with the peak like m_axion. The f_peak residual is routed on its own key, and an unknown target
is a logic_error. fzero_Newton (all multi-target shoots): a probe that is exactly zero (a
residual exactly zero at the seed, or a zero Newton step in one unknown) gave a 0/0 Jacobian
column; it now probes tolx times the unknown's size (unit test in
`unittests/tools/evolver_ndf15_test.cpp`). The shoot over the box is unchanged: 64/64, median
14 builds [M].

**Seen on the way, not changed.** With the field present, the verbose "radiation/matter
equality" moves (z 2146 at the best fit). The energy split of a species of type Other puts 3p
into radiation and ρ − 3p into matter when p > 0, so a field at w ≈ +1 counts as more radiation
than its own density. a_eq is used only by that print and by HMcode's `extrap_hmcode`
k-extrapolation [C]. The calendar runs halofit.
