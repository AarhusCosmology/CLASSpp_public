# Interacting dark matter and dark energy (iDM-DE) (2026-11-28)

**Status 2026-11-28:** built on branch `species/interacting-dm-de`. The fourth of the seven H0 World Cup
(arXiv:2607.13283) models missing from CLASS++. Thomas asked for it to be built unsupervised through to a PR, so every
choice below is mine. This file records the design as built; it differs from the draft written before the build in the
places marked **Changed**. Evidence tags: [M] measured here, [C] the code says so, [P] the literature says so, [D] derived
here. Harness: `benchmarks/interacting_dm_de/` (each script with its `.out`; `class_master` is b51e9c93).

## The model

The World Cup, sec. "Dark Matter-Dark Energy Interactions [Group L]", implements sec. II of Di Valentino, Melchiorri,
Mena and Vagnozzi, 1910.09853 [P]. Dark matter (idm) and a dark-energy fluid (ide) exchange energy along the dark-matter
four-velocity,

    nabla_mu T^mu_(idm) nu = Q u^(idm)_nu / a,   nabla_mu T^mu_(ide) nu = -Q u^(idm)_nu / a,   Q = xi H rho_ide,

with H the conformal Hubble rate; xi < 0 moves energy from the dark matter to the dark energy. The background (dots are
conformal-time derivatives) is

    rho_idm' + 3 H rho_idm = xi H rho_ide,   rho_ide' + 3 H (1 + w) rho_ide = -xi H rho_ide,

solved in closed form by (n = -3w - xi)

    rho_ide(a) = rho_ide,0 a^(n - 3),   rho_idm(a) = [rho_idm,0 + xi rho_ide,0 (a^n - 1)/n] / a^3.

The World Cup fixes w = -0.999 (w = -1 has a gravitational instability), samples xi in [-2, 0], and samples
Omega_idm,eff h^2 in place of Omega_cdm h^2, with Omega_idm,eff = Omega_idm + xi Omega_ide / (3w + xi), the dark matter
the early universe sees: rho_idm a^3 -> rho_crit Omega_idm,eff as a -> 0 [D].

The perturbations, synchronous gauge, c_s^2 = 1 for the dark energy in its rest frame (1910.09853 eqs. 6-9) [P]:

    delta_idm' = -theta_idm - h'/2 + xi H (rho_ide/rho_idm)(delta_ide - delta_idm) + xi (rho_ide/rho_idm)(theta_T/3 + h'/6)
    theta_idm' = -H theta_idm
    delta_ide' = -(1+w)(theta_ide + h'/2) - xi (theta_T/3 + h'/6) - 3H(1-w)[delta_ide + H theta_ide (3(1+w) + xi)/k^2]
    theta_ide' = 2H theta_ide + k^2 delta_ide/(1+w) + 2H xi theta_ide/(1+w) - xi H theta_idm/(1+w)

theta_T/3 + h'/6 is the perturbation of the local expansion rate H in Q, with theta_T = sum (rho+p) theta / sum (rho+p)
over everything (Gavela et al. 1005.0295, who showed that gauge invariance needs it) [P].

**I derived the four equations and the initial conditions independently** [D], from the covariant transfer with
Valiviita, Majerotto and Maartens's general fluid equations (0804.0232), for an energy transfer along u_idm with
delta Q/Q = delta_ide + (local expansion rate - H)/H. They agree with the printed ones term by term. The same derivation
gives the Newtonian gauge: h'/2 -> -3 phi', h'/6 -> -phi', and k^2 psi in both Euler equations; the lapse cancels in the
energy-transfer term (a delta Q + a Q psi, with delta Q containing -psi). In CLASS's notation the expansion-rate
perturbation is (theta_T + metric_continuity)/3 in both gauges. I checked that it transforms as the perturbation of a
scalar whose background is H/a.

**Three slips in the printed text**, none of which reaches the code. The lesson from #517 and #518 (two of two models had
a sign slip) was the reason to derive rather than copy:
1. The heat flux is printed q_i = (rho_i + P_i) theta_i/(k P_i); k v_T = theta_T needs ... /(k rho_i).
2. The printed theta_ide initial condition lacks a factor k (it is theta/k).
3. The World Cup's prior cut against "an exponential growth of density perturbations" is printed
   xi < 3 Omega_idm/Omega_ide, which no xi < 0 violates. Presumably xi > -3 Omega_idm/Omega_ide is meant. It is the
   sampler's business. Here, at omega_idm_eff = 0.12 and fixed h, P(k = 0.1/Mpc) is 1.8, 2.9 and 6.5 times its xi = 0
   value at xi = -0.3, -0.5 and -0.7, and xi = -1 (Omega_idm = 0.03 today, -xi rho_ide/rho_idm = 30) fails in the
   perturbation integration [M].

**Stability** [P]: the early-time instability is absent only when xi and 1 + w have opposite signs (Gavela et al.
0901.1611; 1910.09853 sec. II).

## Why it is a goal

As for #517: the World Cup models are wanted as physics in CLASS++, so that all of them can later be compared by
Bayesian evidence with CLiENT, and each PR records how far the species interface stretches. The input keys follow the
paper's sampled parameters.

## Approaches

1. **A composite of two standalone children** (chosen). `IDM_IDE_Species` (`CompositeSpecies`) owns
   `InteractingDarkMatterSpecies` (EnergyType::Matter) and `InteractingDarkEnergySpecies` (EnergyType::DarkEnergy), in
   `species/idm_ide_species.{h,cpp}`. This is the agreed plan, and what `feedback-all-species-equal` asks of a
   non-gravitational coupling: the sector is one `all_species_` entry, and the coupling lives in the composite.
2. **Children as subclasses of `CDMSpecies` and `FluidSpecies`.** Rejected. The dark-energy child would override almost
   every method of the fluid (background, p', initial conditions, delta p, output names, the N-body shift, evolver
   safety), and the fluid's initial conditions read the module's `background_w_fld`. The CDM child would need a name
   parameter and protected members in the class every LambdaCDM run uses. The repository's precedent for a coupled dark
   matter, `IDM_DRSpecies`, is a plain `BaseSpecies` for the same reason.
3. **One species with three perturbation variables.** Rejected: it hides a two-component sector behind one energy type,
   and the background split below needs the components.
4. **Integrated background ODEs** (as DCDM_DR). Rejected: the closed form exists, and #466 showed that integrated dark
   energy loses closure at a = 1.

## Design as built

### Input and closure

- `Omega_idm_eff` or `omega_idm_eff` (not both) turns the sector on. `xi_ide` (default 0) and `w_ide` (default -0.999)
  are read only then; given alone they are unread keys, which the unread-key guard refuses [M].
- The sector's dark energy closes the budget: `ClosureSpecies::InteractingDarkEnergy` is chosen whenever the sector is
  present, and Lambda and the fluid exist only if `Omega_Lambda` or `Omega_fld` is given. `Omega_scf < 0` together with
  the sector is refused. Pass 2 of `ConstructSpecies` hands the composite S = 1 - Omega_k - (all other species), and
  Omega_ide = (S - Omega_idm,eff) n / (-3w), Omega_idm = S - Omega_ide [D]. Omega_idm,eff comes back to 4e-16 [M].
- **The CDM default stays.** As for every other dark-matter species in CLASS (dcdm, idm_dr with Omega_idm_dr), the
  World Cup's model needs `omega_cdm = 0`; explanatory.ini says so. Switching the default off would be a new kind of
  rule for one species. In synchronous gauge `Omega0_cdm_min_synchronous` (1e-10) of CDM remains.
- Refused as NUMERIC errors (class_test, so a sampler rejects the point) [M, unit test]: w = -1; w >= 0;
  xi (1 + w) > 0; xi >= -3w (n <= 0: rho_idm < 0 in the past); Omega_ide <= 0 or Omega_idm <= 0 today (xi = -1.5 at
  omega_idm_eff = 0.12 is one).

### Background

The children evaluate the closed forms (`IdmIdeBackground`). The composite's total obeys continuity with p = w rho_ide,
since the exchange cancels; the dark-energy child's p' is w rho_ide' = -w (3(1+w) + xi) aH rho_ide. Against the coupled
ODEs integrated independently (RK4 in ln a, Python test), H(z) agrees to 3e-9 and D_M(z) to 3e-7 at the DESI redshifts
and z_* [M].

**The background splits a composite by its children.** The background assigned each `all_species_` entry to rho_r,
rho_m or the dark energy by its single energy type; a composite has Other, which counts as dark energy while its
pressure is negative. The whole iDM-DE sector would have landed in Omega_de [C]. **Type3 (CDM + quintessence) had this
fault since it was added:** for test/scenarios/type3_scf_veta.ini (w_scf = -1 at all z) master gives
Omega_m(z = 0) = 0.048, the baryons alone, where Omega_b + Omega_cdm = 0.312 [M]. The perturbation tally already
classified per child (2026-06-27 spec); the background now does too, through one virtual with a default,
`BaseSpecies::AddToEnergySplit`: a plain species adds itself by its energy type (the rule that was inline in the
background), and `CompositeSpecies` adds its children. No species has to answer it. A CDM + fluid run is bit-identical
to master [M]; DCDM_DR, IDM_DR_IDR, DNCDM_DR, DCDM_WDM and DRMD, whose non-matter child is radiation, get the same split
up to rounding.

### Perturbations

Each child obeys the fluid equations of its own background, rho'/rho = R; the composite adds what the transfer does to
the perturbations:

- idm (child): delta' = -(theta + metric_continuity); theta' = -aH theta + metric_euler, Newtonian gauge only. In
  synchronous gauge theta_idm stays 0, so the gauge is comoving with it, as with CDM.
- ide (child): delta' = -3aH(1-w) delta + [-(1+w) + 3aH(1-w) R/k^2] theta - (1+w) metric_continuity;
  theta' = k^2 delta/(1+w) - [4aH + 2R/(1+w)] theta + metric_euler, with R = -(3(1+w) + xi) aH.
- composite (`AddCouplingDerivs`), with dH = (theta_T + metric_continuity)/3 from ppw->rho_plus_p_theta and
  ppw->rho_plus_p_tot: delta_idm' += xi (rho_ide/rho_idm)(aH (delta_ide - delta_idm) + dH); delta_ide' += -xi dH;
  theta_ide' += -xi aH theta_idm/(1+w).

At xi = 0 the children are CDM and a constant-w fluid with c_s^2 = 1. Each child reports its true R through
`RhoPrimeOverRho`, which gives the synchronous-to-Newtonian shift of the initial conditions, the N-body shift of the
density sources (delta - R theta_over_k2, as CDM's +3aH and the fluid's +3(1+w)aH), and the Newtonian form of the
k_output_values columns.

**Initial conditions** (adiabatic only; the composite refuses isocurvature): idm takes 3/4 delta_g, and ide the
radiation-era attractor of the coupled equations at leading order in k tau [D]:

    delta_ide = A C (k tau)^2,   theta_ide = B C k (k tau)^3,   C = curvature_ini s2_squared / 2   (h = C (k tau)^2),
    B = -(1 + w + xi/3)/D,   A = B (1 + w - 2 xi),   D = (1 + w)(14 - 12w) + xi (3w - 7).

It is the printed initial condition of 1910.09853 (from Gavela et al. 1005.0295), and CLASS's fluid initial condition at
xi = 0. D and 1 + w - 2 xi do not vanish when xi (1 + w) <= 0. D is written factored: in the expanded form
14 + 2w - 12w^2 cancels to 0.026 at w = -0.999 [M].

**Changed: the evolver is etd, not ndf15.** theta_ide is damped at 2|xi| aH/(1+w), ~600 aH at xi = -0.3. The draft had
the child refuse the explicit evolver and the run take ndf15. The damping is the diagonal of the theta equation, so the
child reports its diagonal (`PerturbDerivsDiagonal`, from the same coefficient function as `PerturbDerivs`) and prefers
`etd`. Against ndf15 at tol_perturb_integration = 1e-8, default etd is within 7e-6 to 3e-5 in TT and 4e-6 to 4e-5 in
P(k) for xi = -0.1, -0.3, -0.5; default ndf15 is within ~1e-4 and 5e-4 to 1.5e-3, and 5-10% slower [M]. A lensed
C_l + P(k) run costs 0.275 s against LambdaCDM's 0.181 s; at xi = 0 (rkdp45, the uncoupled fluid's cost) 0.241 s [M].

### Output, nonlinear, P(k)

Columns (.)rho_idm, (.)rho_ide; d_idm, d_ide, t_ide (t_idm in Newtonian gauge); delta/theta_idm and delta/theta_ide at
k_output_values (Newtonian form, as CDM's). Derived parameters Omega0_idm and Omega0_ide; Omega_m counts the dark matter
(Omega_m - Omega_b - Omega_idm = 1e-10, the synchronous CDM) [M]. HMcode 2020 refuses dark energy that is neither Lambda
nor the fluid, so it refuses the model with its existing message [M]; Halofit and HMcode 2016 run with an uncoupled
growth, best effort as for other exotic dark energy.

**Known limitation, documented, not fixed.** The comoving delta_m of P(k) adds 3aH(1+w_m) theta_m/k^2, which assumes
rho_m' = -3aH(rho_m + p_m). Its comment already says "exact only for stable species" (DCDM). The dark matter here
receives xi aH rho_ide, and the shift misses -xi aH (rho_ide/rho_m) theta_m/k^2. In synchronous gauge, where theta_m is
the baryons', that is at most 3e-6 of delta_m (k = 1e-4/Mpc); in Newtonian gauge 3e-4 at k = 0.01/Mpc and 70% at
1e-4/Mpc [M] (`delta_m_frame.out`). The consistent fix is generic: a `rho_prime_excess` (rho' + 3aH(rho + p)) field in
`StressEnergyContribution`, filled by the species that exchange energy (this dark matter, and DCDM's -aGamma rho) and
summed in the matter buckets. Not done here, since the World Cup's data and the default gauge cannot see it.

## Validation [M]

1. **xi = 0** against CDM plus a w = -0.999, c_s^2 = 1 fluid **without PPF**: C_l within 2e-6, P(k) 1.5e-5 at the default
   tolerance and 3e-8 at 1e-8 (the rkdp45 steps differ with the vector's layout). The first comparison, against CLASS's
   default fluid, disagreed by 2e-4 in P(k) at k = 1e-5/Mpc: `use_ppf = yes` is the default, so the reference was PPF.
2. **Gauge invariance.** With the radiation hierarchies in full (no RSA/UFA/NCDMFA), synchronous and Newtonian agree
   to <= 3e-5 in phi and in delta and theta of both children at k = 0.01, 0.05, 0.2/Mpc for xi = -0.1, -0.3, -0.5
   (`gauge_full.out`; the unit test, at xi = -0.3 and k = 0.01, 0.1, to 3e-6). Four planted bugs (dH without the metric term, no momentum with the energy, idm's
   R without the exchange, half the dark-energy energy transfer) each fail it. At default precision delta_ide differs
   between the gauges by up to 16% of its maximum at k = 0.2 near recombination: the streaming approximations'
   photon and neutrino velocities are gauge-dependent closures, they enter theta_T, and theta_T sources delta_ide with
   coefficient xi, while the dark matter sees it only through xi rho_ide/rho_idm ~ 1e-6 then. Turning the
   approximations off removes it; tight coupling and the start time do not matter. The dark energy carries no weight
   then. psi alone differs by 7e-4 at k <= 1e-3/Mpc under ndf15, as LambdaCDM does under ndf15. Lensed C_l at default
   precision: TT 7.2-7.5e-5, EE 9.3e-5, phi-phi 3.3e-4 between the gauges, LambdaCDM's own numbers (`gauge.out`).
3. **Initial conditions.** Starting the perturbations 10x earlier moves TT by 1.6e-5 and P(k) by 2.8e-5 in synchronous
   gauge, as in LambdaCDM (`start.out`). Side finding, not investigated: LambdaCDM in Newtonian gauge moves P(k) by
   1.3e-2 and EE by 3e-3 under the same change.
4. **The literature.** At 100 theta_s = 1.04110, omega_b = 0.0224 and omega_idm,eff = 0.12 (`h0_xi.out`):

   | xi | H0 | omega_idm today | 1908.04281 (w = -0.999) |
   |---|---|---|---|
   | 0 | 67.11 | 0.1200 | |
   | -0.22 | 69.28 | 0.0953 | Planck+BAO: xi = -0.22, H0 = 69.4, Omega_c h^2 = 0.095 |
   | -0.54 | 72.53 | 0.0510 | Planck: xi = -0.54, H0 = 72.8 (+3.0 -1.5), Omega_c h^2 < 0.105 |

   Their Omega_c h^2 is today's dark matter. Both posteriors lie on the line the CMB's omega_idm,eff and theta_s fix.
5. **Background**: closed forms against continuity to 4.5e-10 (finite differences), Omega_idm,eff limit to 7e-16, H(0) =
   H0 exactly, total continuity and p' at the finite-difference floor of an uncoupled run (unit test).
6. **Type3's Omega_m** = Omega_b + Omega_cdm to 1e-12 (unit test), 0.048 on master.

## What the species interface needed

A closure value (`ClosureSpecies::InteractingDarkEnergy`) and the per-child background split (`AddToEnergySplit`).
Everything else existed: child layouts, coupling derivatives, the per-child perturbation tally, RhoPrimeOverRho, the
perturbation diagonal for etd, budget lines.
