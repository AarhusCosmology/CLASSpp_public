# The Newtonian gauge for the scalar-tensor species (2026-12-26)

**Status 2026-12-26:** built on branch `species/scalar-tensor-newtonian` for issue #564: `scalar_tensor` (EMG,
Brans-Dicke, induced gravity, the massless coupling, Rock 'n' Roll) and `thawing_gravity`. It supersedes the "Not
built: Newtonian gauge" of `2026-09-24-scalar-tensor-gravity-design.md` and `2026-11-29-thawing-gravity-design.md`, and
corrects one number of the latter (below). Every species has the Newtonian gauge now, apart from the relaxation-time
proxy (`2026-12-26-newtonian-gauge-remaining-species-design.md`). Evidence tags: [M] measured here, [C] the code says so,
[D] derived here by hand. Harness: `benchmarks/st_newtonian/`. A gauge difference is max |Newtonian/synchronous - 1|.

## The equations

f(phi) multiplies R/2, M_pl = 1, densities in CLASS units, and the totals include the canonical scalar. From the
synchronous equations of #446 and the time shift alpha = (h' + 6 eta')/(2k^2) [D]:

    psi  = phi_N - [4.5 (a^2/k^2)(rho+p) sigma + df]/f
    phi_N' = -aH psi + [1.5 (a^2/k^2)(rho+p) theta + (df' - f' psi - aH df)/2]/f

The second is covariant because f [(aH)^2 - (aH)'] = 1.5 a^2 (rho+p) + (f'' - 2 aH f')/2 on the background.

**The variable.** q = delta_phi' - phi' (psi + 3 phi_N), the one of a minimally coupled field, needs no change [D]. Three
things read the field's derivative, and all three want the one along proper time, delta_phi' - phi' psi = q + 3 phi' phi_N:
the canonical stress-energy, the perturbation of (d phi)^2 in the Klein-Gordon equation, and the bracket above,

    df' - f' psi = f_phi (q + 3 phi' phi_N) + f_phiphi phi' delta_phi.

So psi needs only the state and the total shear, and phi_N' needs only psi: the loop over the species still runs once, in
any order. The Klein-Gordon equation in trace form, C box phi = S, becomes

    q' = -2 aH q - k^2 delta_phi - a^2 (psi - 3 phi_N) S/C - (a^2/C) (dS - C_phi delta_phi S/C),

with no derivative of psi or phi_N.

**The start.** Newtonian initial conditions are the synchronous ones, shifted by alpha. The module computed alpha with GR's
two constraints; `ModifiedGravity::InitialAlpha` solves the modified ones. With GR's, phi is off by 2.5e-3 for EMG and
3.2e-3 for thawing gravity [M].

`ModifiedGravity` gets three hooks (`Psi`, `PhiPrime`, `InitialAlpha`) next to the four of the synchronous gauge.

## Agreement

Default precision, C_l to l = 1500, P(k) from 1e-4 to 0.2/Mpc [M]:

| | TT, l < 20 | TT, l >= 20 | EE | P(k), k < 0.01 | P(k), k > 0.01 |
|---|---|---|---|---|---|
| LambdaCDM | 6e-6 | 9e-5 | 1e-4 | 2e-5 | 5e-4 |
| EMG (the case of #564) | 7e-4 | 2e-4 | 3e-4 | 1e-4 | 4e-4 |
| Rock 'n' Roll | 3e-4 | 5e-5 | 2e-4 | 1e-4 | 4e-4 |
| Brans-Dicke, omega = 10 | 4e-5 | 6e-5 | 1e-4 | 4e-5 | 5e-4 |
| massless, xi = -0.05 | 3e-5 | 8e-5 | 1e-4 | 2e-5 | 4e-4 |
| thawing gravity, the World Cup's mean | 3e-5 | 2e-4 | 1e-4 | 2e-5 | 4e-4 |

EMG's 7e-4 is the integrator's: 2e-5 at `tol_perturb_integration = 1e-6`. The run times are the same in both gauges
without massive neutrinos. So the synchronous equations of EMG, which had no independent check, pass this one; no error
was found in them. The synchronous output moved by 1e-4 (step noise; 5e-7 at a tolerance of 1e-7), and LambdaCDM's
is bit-identical.

`unittests/species/gauge_invariance_test.cpp` has EMG, Brans-Dicke and thawing gravity. With each new term removed one at
a time (df in psi; f' psi; psi in q'; psi in (d phi)^2; phi_N in the stress-energy; alpha from GR; the shift of the
field; its phi'' term) it fails for all three models, except that Brans-Dicke's phi alone passes with GR's alpha (its
P(k) does not) [M].

## The resonance guard

`RefuseResonance` compares the field's terms in the 00 equation with everybody else's, in the gauge of the run. The
resonant band is inside the horizon, and both gauges refuse EMG at the same lambda and wavenumber, with shares within
10% near the limit [M]. Near the horizon the share depends on the gauge, and it can pass the limit of 0.1 without a
resonance: xi_st = 0.3, phi_ini_st = 0.7, lambda_st = 1e-113 was refused in Newtonian gauge only, and Brans-Dicke with
omega = 50 and lambda_st = 1e-140 in synchronous gauge only, on master too, both at k = 2e-4/Mpc [M]. The growth in the
band is 0.03 k/aH per e-fold, so the guard now looks only at k > 10 aH, and both points run.
Rejected: shifting the Newtonian terms to the frame of cold matter first. The shift cancels to (k/aH)^2, and the
share at k = 7e-6/Mpc rose to 0.07 [M].

## Refused: NEDE and the axion with thawing gravity

Both solve their background from densities known in advance, with GR. `scalar_tensor` refuses that query, but thawing
gravity closes the budget and is built after they have asked, so the combination ran: TT at l = 10 was 220 times too
large with an axion of 1e-24 eV in synchronous gauge, on master too, and with NEDE the gauges differ by 3% in P(k)
at 1e-4/Mpc [M]. `RequireDensitiesInAdvance`, which refuses the interacting dark energy for the same reason, refuses
thawing gravity as well.

## Limits found along the way, not of this gauge

- **Thawing gravity's strong corner needs a finer background table, and the Newtonian gauge more so.** At
  xi phi_ini^2 = -0.316, phi_ini = -0.05 the default table puts P(k) 13% off in synchronous gauge and 28% in Newtonian
  gauge; at -0.06 it is 5e-3 and 1e-2, and from -0.08 on both are within 1.4e-3 [M]. The spec of thawing gravity gave
  1.4e-3 from -0.06 on. With
  `back_integration_stepsize = 3.5e-3` the gauges agree to 1e-2, with 1.75e-3 to 4e-3 [M]. At phi_ini = -0.03 they differ by
  orders of magnitude at the default, 0.15 at 1.75e-3 and 3e-2 at 2e-4 [M]. The data exclude that corner.
  In explanatory.ini; not switched automatically.
- **Thawing gravity with xi > 0: the radiation streaming approximation fails**, in both gauges and before this work. phi runs
  away (f = 80 today for xi phi_ini^2 = 0.3, phi_ini = -0.2). TT is up to 13% off, and EE at l = 30 to 100 by order one,
  against a run without the approximation [M]. Its formulas assume phi = psi, so the photons settle at -4 phi instead of
  -4 psi, and it drops the quadrupole that polarises the light at reionisation. The World Cup's prior has xi < 0. There,
  and for EMG and Brans-Dicke at omega = 100, the approximation costs what it costs LambdaCDM, 3e-4 in TT and 8e-4 in EE
  (at omega = 10 twice that), except in the corner above [M]. In explanatory.ini; not fixed, since correcting the
  density alone would leave EE wrong.
