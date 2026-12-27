# The majoron's fluid equations, the EMG resonance guard, and isocurvature in Newtonian gauge (2026-12-27)

**Status 2026-12-27:** built on branch `fix/issue-569` for issue #569, whose three cases were left open by
`2026-12-26-scenario-coverage-design.md` (items 2 to 4 under "What it found on the way"; this supersedes their "Not
changed"). The majoron is fixed, the guard no longer depends on the output, isocurvature is documented. Evidence tags: [M]
measured here, [C] the code says so, [D] derived here by hand. Harness: `benchmarks/issue569/` (not in the repository).

## 1. Majoron

The background follows Escudero & Witte's fit, rho = rho_gamma F(x) 15/pi^2 with x = T_gamma/m_phi, and w = (1 + G)/3 from
continuity, G = d ln F/d ln x. The perturbations were UR's, w = c_s^2 = 1/3, as they take them. Together these do not
conserve energy and momentum, so the result depended on the gauge, and neither gauge was right.

delta and theta now have the background's w and its adiabatic sound speed [D],

    c_s^2 = p'/rho' = [1 + G + x G'/(4 + G)]/3,

as `WZDRSpecies` already does, and the stress-energy has the background's p. `ceff2_ur`, which used to act on the majoron
too, no longer does. c_s^2 stays between 0.313 and 0.337 for
Gamma_eff from 1e-3 to 1e4 [M]. l >= 2 remain UR's massless multipoles with their damping: an approximation, but one that
conserves energy and momentum and does not depend on the gauge.

Largest difference in lensed C_l, l = 2 to 1500, Gamma_eff = 10, default precision [M]:

| m_majoron | gauges, before (TT / EE) | gauges, now | synchronous, before against now |
|---|---|---|---|
| 1 eV | 2.1% / 3.1% | 4.5e-4 / 3.9e-4 | 1.2% / 1.4% |
| 3 eV | 4.2% / 3.7% | 6.1e-4 / 8.1e-4 | 1.7% / 2.1% |
| 10 eV | 4.9% / 9.9% | 1.0e-4 / 1.1e-4 | 0.5% / 0.9% |

At Gamma_eff = 1e-4, where majorons hardly form, the synchronous result moves by 1e-4.

Two more places took w = 1/3:

- The start of the integration. The species now reports its `DeviationFromRadiation`, so a mode starts while w = 1/3 to
  `tol_ncdm_initial_w`. Worth 1.4e-3 in EE at 10 eV, 2e-5 at 1 eV [M].
- UR's change of gauge in the output tables and to the N-body gauge had 4 aH. It is now `RhoPrimeOverRho`, the same number
  for UR.

**Rejected:** keeping the published equations and documenting their size. The gauge dependence is an inconsistency, not a
choice of model, and it reaches 1 to 2% in the default gauge.

## 2. The resonance guard of the scalar-tensor species

`RefuseResonance` refuses a point once the quartic field's share of the 00 equation passes 0.1 in some mode. The band is 7%
wide in k, and the modes of a run may step over it. #569 took the Olympics' EMG point (xi = 0.3, phi_ini = 0.49, lambda =
3.42e-108) for marginal, since it was refused with a share of 0.104. That number says nothing: the guard throws at the first
step past the limit, so it always reports about 0.1. With the guard off and 300 modes per decade the share is [M]

| lambda | 5e-109 | 1.0e-108 | 1.6e-108 | 2.5e-108 | 3.42e-108 | 5e-108 |
|---|---|---|---|---|---|---|
| share, 300 per decade | 0.02 | 0.096 | 0.37 | 1.8 | 6.3 | 31 |
| `mPk`, default grid | | 0.0006 | 0.31 | 1.5 | 1.4 | 14 |
| `tCl mPk`, default grid | | 0.098 | 0.17 | 1.8 | 0.07 | 9 |

So refused and accepted points alternated over 0.4 in log10(lambda), differently for each output. Where a mode falls in the
band at 3.42e-108, TT changes by order one.

The module now puts one mode at the centre of the band,

    k^2 = lambda a^2 A^2 (3/2 + sqrt 3)/2,   sqrt(lambda) a A = pi QuarticOscillationRate/0.8472,

which stands still once the field oscillates. There the share is that of the dense grid to 10%, for every output [M]. The
edge is one step, at lambda = 1.0e-108 for these parameters, with `mPk`, `tCl` and both. The review of #570 found the same
10% at 43 points (xi = -0.1 to 0.6, phi_ini = 0.1 to 0.7), and one point 0.01 above the edge in log10(lambda) that is
accepted again at xi = 0, phi_ini = 0.3, for every output [M]. A mode closer to the centre than a quarter of the spacing
moves there instead of a second one being added, since two modes close together turn the integrator's noise into a slope of
the splines in k. The first and the last mode stay where they are.

- **Stricter than before:** points between 1.0e-108 and 3.5e-108 that passed by luck are refused, the Olympics' among them.
- **Accepted points** move by 2e-5 in TT at 5e-109 and by 4e-4 at 9.5e-109, just below the edge [M]; Rock 'n'
  Roll at phi_ini = 0.3 by 1.7e-3, towards a fine k grid [M]. Other models do not
  move at all: LambdaCDM, massive neutrinos, Brans-Dicke and thawing gravity are bit-identical.
- **Left open:** a run whose modes end below the band (`tCl` with a small l_max), or in it, may still be accepted. Its output hardly
  contains the resonance either.

The wavenumber is a hook of `ModifiedGravity`, which the module already holds, not of `BaseSpecies`.

**Rejected:** a denser k grid around the band (many modes to do what one does); judging the growth from the background
alone (tried when the guard was written: the amplitude depends on how the coupling seeds it).

## 3. Isocurvature in Newtonian gauge

Newtonian/synchronous - 1 in TT at l = 2 [M]. "Set" is `tol_perturb_newtonian_k_over_a0H0 = 200`,
`start_isocurvature_at_omega_tau = 0.03` and `tol_perturb_integration = 1e-5`:

| | LambdaCDM | set | LambdaCDM, ndf15 | set | quintessence | set |
|---|---|---|---|---|---|---|
| cdi | 0.9% | 1e-4 | 19% | 4e-4 | x 140 | 6e-4 |
| bi | 0.9% | 1e-4 | -21% | 6e-4 | x 180 | 7e-4 |
| nid | 6e-4 | 5e-5 | 1.3% | 2e-4 | 0.4% | 1e-4 |
| niv | -5% | -0.8% | x 2.8 | -39% | -69% | -7% |

(For "set", the largest difference at any l up to 300.) The existing rule tightens the tolerance as (k/5 a_0 H_0)^2, with
today's aH; these modes start where aH/k is thousands of times larger.

This is agreement between the gauges, not accuracy: the later start moves both. Against the synchronous gauge started at
om tau = 0.001 with a tolerance of 1e-6, `cdi`, l = 2 to 1500, largest difference [M]:

| | TT | EE |
|---|---|---|
| LambdaCDM, Newtonian, "set" | 1e-4 | 4e-4 |
| quintessence, Newtonian, "set" | 6e-3 | 2e-2 |
| quintessence, synchronous, start at 0.03 | 6e-3 | 2e-2 |
| quintessence, synchronous, default precision | 5e-3 | 9e-3 |

`niv` with ndf15 is off in the synchronous gauge too: 2.8 times too large at l = 2 at the default tolerance, 2% at 1e-6,
against 1e-8. That is new since #569.

**Not automatic.** The synchronous gauge is the default, and settings that one kind of run needs are documented, not switched
on: `explanatory.ini`, under `ic`.

## Tests

- `test-gauge-invariance`: the majoron at 1 and 10 eV. Before, P(k) differed by 7e-2 and 3e-2; now by 3e-5.
- `test-quartic-scalar-tensor`: the Olympics' point is refused and 5e-109 accepted for `mPk`, `tCl` and both. Before, `tCl`
  accepted the first.
- Not covered by a test: the start of the integration (wrong equally in both gauges if late) and the N-body gauge's shift
  while w is not 1/3 (the test compares at z = 3).
- `python/scenarios.py`: the majoron is back in the comparison of the gauges, and EMG is at 5e-109.
