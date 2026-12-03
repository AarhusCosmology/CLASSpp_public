# Dark matter decaying to warm dark matter and dark radiation (`dcdm_wdm_dr`)

Date: 2026-12-03
Status (2026-12-03): implemented as designed on branch `dcdm-wdm-dr`; measurements in
"Results" below.

## Problem

The H0 Olympics (arXiv:2107.10291, sec. 2.5.5) test a two-body decay of all of the dark matter
into one massive particle, which behaves as warm dark matter (WDM), and one massless particle,
dark radiation (DR) (Blackadder and Koushiappas, arXiv:1410.0683; Abellán, Murgia, Poulin and
Lavalle, arXiv:2008.09615; Abellán, Murgia and Poulin, arXiv:2102.12498). Its parameters are the
decay rate Γ and

    ε = ½ (1 − m_wdm² / m_dcdm²)  ∈ [0, ½],

the share of the parent's rest energy that the DR carries. ε → 0 is cold dark matter; ε = ½ is a
decay to radiation only.

CLASS++ does not have this model. `dcdm_wdm` (PR #371,
`2026-07-15-dcdm-wdm-massive-decay-products-design.md`) is a different one: a decay into two
*identical* massive daughters (arXiv:2606.14849), with no DR and with ε the mass the daughters
keep (m_d = ε m/2, v = √(1 − ε²) c), so there ε → 1 is cold. The H0 advent calendar ran door 18
with `dcdm_wdm` and the Olympics' prior log10 ε ∈ [−4, log10 ½] [M]: its daughters moved at
0.87c to c, so the run was in effect a decay into radiation. LambdaCDM was then reached only as
Γ → 0, outside the prior (Γ ≥ 0.1 km/s/Mpc), and the best fit sat 0.2 to 0.3 above LambdaCDM's
χ² [M]. At Γ = 0.1, ε = 1e-4 the daughter held 1.94e-4 of the 3.36e-4 in Ω that had decayed by
today (late-born radiation keeps 58% of its energy) and the closure handed the rest to Λ [M];
96 momentum bins gave the same [M]. Measurements: ClientCluster's calendar harness
`benchmarks/calendar_bugs/dcdm_wdm/door18_{points,background}.py` (laptop, not committed here).

## Kinematics

In the parent's rest frame, with M the parent mass and m = M √(1 − 2ε) the daughter's:

    p      = (M² − m²)/(2M) = ε M      (both products)
    E_dr   = ε M
    E_wdm  = (1 − ε) M,     v_wdm = p/E_wdm = ε/(1 − ε)

So per unit time the decays put ε aΓρ_dcdm into DR and (1 − ε) aΓρ_dcdm into WDM, all of the
WDM born with the same physical momentum. That last fact is exactly what the `dcdm_wdm`
daughter (`WdmDecayProductSpecies`) already integrates: a distribution built up at a moving
cutoff q = a·q_kick on an injection-adapted momentum grid, with an exact energy sum rule. Its
physics enters through two numbers only, the kick velocity and the energy it receives, and
for the identical-daughter model the second is the whole decay energy.

## Approach chosen

A new composite `DCDM_WDM_DR_Species` (type `dcdm_wdm_dr`, files
`species/dcdm_wdm_dr_species.{h,cpp}`), a subclass of `DCDM_WDM_Species` with a third child, the
`DarkRadiationSpecies` that `dcdm_dr` uses:

- **Daughter.** `WdmDecayProductSpecies` takes its kinematics from its composite instead of
  reading `epsilon`/`vkick` itself: the kick velocity, the share of the decay energy it
  receives, and the rest-mass share (the parent mass that survives as daughter rest mass, used
  only for the shooting seed and the printout). `dcdm_wdm` passes (√(1 − ε²), 1, ε) as before,
  computed from its own `epsilon` or `vkick` keys; `dcdm_wdm_dr` passes
  (ε/(1 − ε), 1 − ε, √(1 − 2ε)). The share multiplies the injected energy A in
  `FillInjection`; nothing else in the daughter changes.
- **DR.** Background: `dcdm_dr`'s early-time initial value and source, times ε. Perturbations:
  `dcdm_dr`'s l = 0, 1 sources, times ε (synchronous gauge: θ_dcdm = 0).
- **Closure and shooting.** As `dcdm_wdm`: `omega_ini`/`Omega_ini` (the parent before any decay)
  shoots the sector's density today, or `omega_dcdmwdm`/`Omega_dcdmwdm` (today's sector density,
  here DCDM + WDM + DR) shoots the initial abundance. The residual becomes the composite's
  own Rho, which is DCDM + WDM in `dcdm_wdm` and adds the DR here.
- **Input.** `<name>.type = dcdm_wdm_dr`, `<name>.epsilon` in the Olympics' convention,
  ε ∈ [1e-8, ½]; one of `Gamma`, `log10Gamma`, `lifetime`, `log10lifetime` as in `dcdm_wdm`;
  `momenta_bins`, `q_edge_tol`, `q_min_ratio` as in `dcdm_wdm`; `<name>.l_max_dr` for the DR.
  `vkick` is refused: in this model it is not free.

Why the same key `epsilon` means something else than in `dcdm_wdm`: each model uses its
literature's name, and the type key selects the convention. The calendar's mistake was the
type, not the key; the input error of using `dcdm_wdm` with ε ≪ 1 cannot be caught (a small ε
is legal there), so `dcdm_wdm`'s comment and the explanatory text now name the other model.

## Alternatives rejected

- **Map the Olympics model onto `dcdm_wdm`**, choosing the identical daughters' ε so that their
  velocity is ε/(1 − ε). It misses the DR: at small ε the DR carries ε of the decay energy
  while the daughter's kinetic energy is only ~ε²/2, so the background would be wrong.
- **An option inside `DCDM_WDM_Species`.** A variant goes in its own file as a subclass.
- **Port class_decays' implementation** (300 momentum bins, a WDM fluid approximation, the rkck
  evolver). CLASS++ already has a validated daughter with an injection-adapted grid; class_decays
  is the reference for validation instead.

## Evolver

The DCDM parent evolves a normalised δ (no −aΓ damping), and both the DR (F = a⁴δρ/H0²) and the
daughter (ψ_l = δf) are unnormalised, so the decay rate enters the perturbations only through
source terms driven by δ_dcdm, never on the Jacobian's diagonal [C]. The exponential evolver
`etd` integrates a stiff *diagonal* exactly; with none reported it reduces to RK4 with a per-step
overhead (`include/precision.h`). The candidates are therefore ndf15 (the default, since no
child opts in) and rkdp45.

**The default stays ndf15.** A species' opt-in to an explicit evolver changes the default for
every input it accepts, Γ up to any value (1e12 km/s/Mpc is a legitimate decay rate), not for a
prior range that some analysis once used; the measurements below reach Γ = 1e5 only. The
structural argument (no stiff diagonal) does not settle fast decays either: their sources act on
time scales ~1/Γ. So the composite does not opt in, like `dcdm_wdm`. Within a prior where rkdp45
has been checked, a run sets `evolver = 2` itself, as the H0 advent calendar does for the
Olympics' prior; the table in Results is that check.

## Verification

1. Limits: ε → 0 (1e-8) against LambdaCDM with the same ω; ε = ½ against `dcdm_dr` with the same
   Γ and initial abundance (two discretisations, as `dcdm_wdm`'s v → c test); Γ → 0 against
   LambdaCDM.
2. Energy: DR today against ε times the decayed energy redshifted (Γ ≪ H0 analytic limit);
   the sector budget closes (H(z = 0) = H0) in both shooting modes.
3. Reference: lensed C_l and P(k) against class_decays (github PoulinV/class_decays, branch
   `merging_with_master`, b4d2c169) at points across the prior.
4. `dcdm_wdm` unchanged: its outputs byte-identical to master's.
5. Unit test `test-dcdm-wdm-dr`.

## Credit

The model is Blackadder and Koushiappas's, its cosmology Abellán, Murgia, Poulin and Lavalle's,
whose class_decays is the reference here; no code is ported.

## Results (2026-12-03, laptop, arm64, default precision unless stated)

**`dcdm_wdm` unchanged [M].** Its example (`test/dotsyntax_dcdm_wdm.ini`) and a variant with
`epsilon` and the combined-density shooting give byte-identical background, C_l and P(k) files
to master faaf9123.

**Energy [M]** (`unittests/species/dcdm_wdm_dr_test.cpp`; Γ = 100 km/s/Mpc). The DR follows its
injection integral to ≤ 1.2e-5 at every ε and redshift. The daughter follows its own to 7e-6
(ε = 0.01) and 1.0e-3 (ε = 0.2) today; at ε = 0.2 (v = 0.25) it is 1.2e-2 short at z = 9 and
3.6e-3 at z = 3, exactly as much as `dcdm_wdm` at the same velocity, halving at 300 bins: the
daughter's own momentum discretisation, untouched here. At ε = ½ the massless daughter and the
DR hold the same energy to 3e-11. The shot sector density closes to the shooter's tolerance
(2e-7 against tol_shooting_deltaF = 1e-6).

**Limits [M]** (ω_ini = 0.1194, log10 Γ = 1.25, 96 bins, lensed C_l to l = 2500):

| case | against | TT | EE | φφ | P |
|---|---|---|---|---|---|
| ε = 1e-8 | ΛCDM | 2.0e-3 (l = 2), rms 1e-4 | 7.6e-4 | 4.2e-4 | P_cb 9.4e-4 |
| ε = 1e-8 | `dcdm_wdm`, v = 1e-8 | 5.2e-5 | 4.6e-5 | 1.6e-5 | 3.1e-5 |
| log10 Γ = −6 | ΛCDM | 1.9e-4 | 2.1e-4 | 7.0e-5 | 1.5e-4 |
| ε = ½ | `dcdm_dr` | 8.9e-4 (l = 2), rms 9e-5 | 3.0e-4 | 2.3e-4 | P_cb 3.2e-4 |

The ε → 0 residual against ΛCDM is `dcdm_wdm`'s own in the same limit (second row). At ε = ½,
P_m differs from `dcdm_dr`'s by 11% at k = 3 h/Mpc because CLASS++ counts a massless daughter
in δ_m and `dcdm_dr`'s DR not (PR #371's convention); P_cb agrees.

**class_decays [M]** (b4d2c169, built with its Makefile, the example point
`DCDM_to_DR_and_WDM_example.ini`: log10 Γ = 1.25, log10 ε = −2.1624, 300 WDM bins; each code's
model over its own ΛCDM, so precision differences between the codes cancel):

- Background: DCDM agrees to 2.7e-5 and the DR to 1.4e-4 today. class_decays' WDM is 1.06%
  below CLASS++'s at every redshift, at 300, 1000 or 3000 background bins alike. The daughter's
  rest mass alone fixes it: the parent mass decayed by today, 0.057758 in Ω, times
  √(1 − 2ε), is 0.057360; CLASS++ holds 0.057362, class_decays 0.056763. class_decays loses
  about 1% of the energy that goes into its WDM; its Λ closes the budget 8.8e-4 higher.
- CMB: TT and EE ratios agree to 2e-4 rms (5e-3 at l = 2).
- Matter: suppression of P_m at k = 0.1 and 1 h/Mpc, z = 0: CLASS++ −6.1%, −36.3%;
  class_decays −7.0%, −36.9%; at z = 1: −1.8%, −17.5% against −2.3%, −18.1%. P_cb at z = 0:
  −0.87%, −7.7% against −0.73%, −7.5%.
- Lensing: φφ suppression at L = 300, 600, 1000: CLASS++ −1.75%, −3.01%, −4.15%; class_decays
  −1.68%, −2.81%, −3.67%. Above L ~ 1500 class_decays' suppression shrinks again (−3.3% at
  2500 against CLASS++'s −5.9%), although its own P_m suppression is larger than CLASS++'s at
  every k for z ≤ 2; its φφ is not consistent with its P(k, z) there, and its WDM fluid
  approximation is not the cause (identical with `ncdm_fluid_approximation = 3`). CLASS++'s
  φφ follows its P(k, z), and moves by ≤ 1e-4 at tol_perturb_integration = 1e-7 [M]. The
  remaining difference at L ≤ 1000 (0.2-0.5% of φφ) is open.

**Evolver [M]** (16 bins, ω_ini = 0.1194; the corners of the Olympics prior and its centre;
max relative deviation from ndf15 at tol_perturb_integration = 1e-7 over lensed C_l to
l = 2500 and P(k); TE over √(TT·EE); wall time at 4 threads):

| log10 Γ, log10 ε | evolver | time [s] | TT | EE | TE | φφ | P(k) |
|---|---|---|---|---|---|---|---|
| −1, −4 | ndf15 | 5.4 | 1.3e-4 | 1.1e-4 | 4.3e-5 | 7.4e-6 | 5.1e-5 |
| | rkdp45 | 1.4 | 2.3e-5 | 3.3e-5 | 2.2e-5 | 5.4e-6 | 1.4e-5 |
| | etd | 1.3 | 3.5e-5 | 3.4e-5 | 2.1e-5 | 4.8e-6 | 1.2e-5 |
| −1, log10 ½ | ndf15 | 9.2 | 9.7e-5 | 1.0e-4 | 5.9e-5 | 4.5e-6 | 5.1e-5 |
| | rkdp45 | 3.4 | 1.3e-5 | 2.6e-5 | 1.1e-5 | 1.1e-5 | 1.9e-5 |
| | etd | 2.7 | 1.7e-5 | 1.7e-5 | 1.2e-5 | 1.1e-5 | 1.6e-5 |
| 4, −4 | ndf15 | 9.9 | 1.1e-4 | 1.6e-4 | 5.8e-5 | 5.9e-6 | 5.6e-5 |
| | rkdp45 | 2.7 | 3.9e-5 | 6.9e-5 | 4.5e-5 | 7.2e-5 | 6.2e-5 |
| | etd | 2.0 | 4.6e-5 | 7.0e-5 | 4.5e-5 | 7.1e-5 | 6.3e-5 |
| 4, log10 ½ | ndf15 | 12.7 | 4.7e-5 | 4.7e-5 | 5.2e-5 | 1.4e-5 | 1.0e-4 |
| | rkdp45 | 5.4 | 1.9e-5 | 1.2e-4 | 4.4e-5 | 4.1e-5 | 5.7e-5 |
| | etd | 9.9 | 1.8e-5 | 1.2e-4 | 4.4e-5 | 4.0e-5 | 5.1e-5 |
| 1.5, −2 | ndf15 | 5.9 | 1.1e-4 | 1.3e-4 | 7.1e-5 | 4.4e-6 | 5.0e-5 |
| | rkdp45 | 1.6 | 5.7e-5 | 1.0e-4 | 6.6e-5 | 7.1e-5 | 6.2e-5 |
| | etd | 1.4 | 6.5e-5 | 1.0e-4 | 6.5e-5 | 7.0e-5 | 6.2e-5 |

No corner is stiff for rkdp45, the fast decays included, as the structure of the equations
predicts; beyond the prior it stays within 2e-5 of the tight reference at Γ = 1e5 km/s/Mpc
(ε = 0.1) and at ε = 1e-8 (Γ = 17.8), 16 bins [M]; etd tracks rkdp45 to ~1e-6 (with no diagonal it is RK4 with step doubling) and is
1.8 times slower at Γ = 1e4, ε = ½. Within this range an explicit `evolver = 2` is therefore
safe and fast: at 96 bins the example point takes 3.1 s against 49 s under ndf15 (8 threads),
and its limits above are unchanged under it (Γ → 0 tightens to 1e-4). The default stays ndf15
(Evolver section).

**Momentum bins [M]** (`evolver = 2`, the class_decays example point, against 300 bins): 16 bins
leave φφ 4.7e-3 and P_m 1.1e-2 off, 48 bins 1.6e-3 and 3.8e-3, 96 bins (the default) 6.9e-4
and 1.4e-3; lensed TT, EE, TE are within 3e-4 at 16 bins and 3.4e-5 at 96. The φφ suppression
at L = 1000 converges as 1/N (−4.54%, −4.24%, −4.16%, −4.09% at 16, 48, 96, 300 bins), so the
gap to class_decays (−3.67%) is not CLASS++'s bin count.

**Open (2026-12-03).** (1) The φφ difference to class_decays at L ≤ 1000 above. (2) Shooting the
initial abundance from `omega_dcdmwdm` (mode b) seeds it with the target over the daughters'
rest-mass share, 40 times too high for massless products at Γ = 1e4 km/s/Mpc (`dcdm_wdm` at
vkick = 1, `dcdm_wdm_dr` at ε = ½); both still converge, in 4.9 s and 6.8 s for a background
alone [M]. A seed with the relativistic part redshifted from the decay epoch (dcdm_dr's a_decay)
cut `dcdm_wdm` to 3.7 s but slowed `dcdm_wdm_dr` to 90 s [M], so it was not kept; this predates
the PR, and runs that give `omega_ini` (the calendar) do not take this path.
