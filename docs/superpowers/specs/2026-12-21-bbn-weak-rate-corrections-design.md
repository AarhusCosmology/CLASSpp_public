# The weak n <-> p rates: positron channels, radiative and finite-nucleon-mass corrections (2026-12-21)

**Status 2026-12-21:** built as designed on branch `bbn/weak-rate-corrections`. The numbers are in section
"Measured". One target of an earlier spec is now missed and stays missed: Y_p of the network is 5.3e-4 above
`bbn/sBBN_2017.dat` on average and 6.6e-4 at worst, where the target was 5e-4. The table is the one that is
off, for the reason in "Against the table".

This spec overrides three places of `2026-09-06-bbn-nuclear-network-design.md`, and nothing else in it:

* Section 5 lists "zero-temperature radiative and Coulomb corrections" and "finite-nucleon-mass corrections" as
  included. Until this branch only a Coulomb factor was [C: `tools/bbn_weak.h` said so itself], and it was on
  two channels too many. Both corrections are in now.
* The Y_p budget table of section 5 (radiative and Coulomb -4e-4, finite nucleon mass +1e-4, both [P] there)
  is not what is measured: see "Measured" below.
* The Y_p rows of the status header (mean +9.5e-5, max 2.2e-4 against the table) describe the rates before
  this branch. They were a cancellation of an error against two omissions.

Evidence tags: [M] measured here, with the unit tests or the script named; [C] the code says so; [P] measured
outside this repository, in the low-reheating study of December 2026 by Steen Hannestad's group (PRyMordial at
commit 725d8a8, PRIMAT 0.3.3 at commit 6f7e568, both run on FortEPiaNO histories), or stated in the literature;
[?] no evidence.

## Why

The network was written to replace the helium table, and its weak rates were validated against that table:
9.5e-5 in Y_p on average. The low-reheating work asks more of them. After a reheating at a few MeV the
electron neutrinos are too few and far from thermal, the shift of Y_p is the signal (+0.009 at T_RH = 3 MeV),
and the bound on T_RH from helium moves with errors of 1e-3 in that shift. Comparing CLASS++ with PRyMordial
and PRIMAT on the same histories, rate by rate, found three things:

1. **A Coulomb factor on the positron channels.** `n + e+ -> p + nubar` and its reverse carried the repulsive
   Fermi function. The comments at both places said that these channels have no Coulomb factor, and that is
   right: the factor belongs to the channels where the electron and the proton are on the same side of the
   reaction, which are `n + nu <-> p + e-` and the decay with its inverse. A positron is always on the
   neutron's side (Pitrou, Coc, Uzan and Vangioni, Phys. Rep. 754 (2018) 1, arXiv:1801.08023, section III.E;
   PRIMAT and PRyMordial code it so [C: theirs]). The factor lowered the two rates by 2.3% and more, and
   raised Y_p by 1.45e-3 [M: a build without it, Y_p 0.246596 -> 0.245142 at omega_b = 0.02242].
2. **No radiative correction.** Worth +5.8e-4 in Y_p [M].
3. **No finite-nucleon-mass corrections.** Worth +1.21e-3 in Y_p in the standard case [M], and more after a
   low reheating: +3.0e-3 at T_RH = 2.93 MeV [P], because the spectrum is not thermal (next section).

The three nearly cancel in the standard case, 1.45e-3 against 1.80e-3, which is why the comparison with the
table did not show them. They do not cancel in the shift after a low reheating: +0.00819 before this branch
against +0.00867 in PRyMordial at T_RH = 2.93 MeV [P].

## What is built

**The channels.** `tools/bbn_weak.cpp` has one integrand for all six channels, `ChannelIntegrand`, which takes
the direction, whether the charged lepton is an electron or a positron, and whether the neutrino is absorbed
or emitted. It returns

    p eps [chi + chi_FM] F_Coulomb R_radiative

with the Coulomb factor on the electron channels only. The six integrals, their ranges and the Gauss-Legendre
rule are as before, with one exception: the two positron integrals are now taken over t with eps = 1 + t^2.
Without the Coulomb factor their integrand starts as the momentum, sqrt(eps^2 - 1), and that square root at
the threshold cost three digits (2.6e-7 at T9 = 3 with 256 nodes, against 9e-10 in t [M]). The repulsive
factor had hidden it: it vanishes faster than any power there.

**The radiative correction** is `1 + alpha/(2 pi) [S(eps, w) - 3 ln(m_p/2Q)]` with Sirlin's universal function
S of the electron's energy and the neutrino's (Pitrou et al., appendix B.6). It multiplies the Born weight and
the finite-mass terms alike, as in PRIMAT, since the two corrections are too large to add linearly. The
factors that resum the leading logarithms (Czarnecki, Marciano and Sirlin 2004) are constants, the same in
each channel and in the free decay, so the normalisation to tau_n removes them and they are not in the code.
The dilogarithm in S is `DilogOfVelocity`, written for its argument 2 beta/(1 + beta), which tends
to 1 at high energy, and uses the Bernoulli series in -ln(1 - x), which agrees with scipy's `spence` to 1e-15
[M].

**The finite-nucleon-mass corrections** are the terms of first order in (E, T)/m_N of Pitrou et al., section
III.G and appendix B.3: recoil, weak magnetism and the thermal motion of the nucleons. They contain the first
and second derivatives of the neutrino spectrum in the energy, because the recoil shifts the neutrino's energy
and the thermal motion smears it. `NeutrinoOccupation` therefore returns f, f' and f''. For a temperature they
are analytic. For a stage they come from the spline of ln g that `BbnNeutrinoStage::Occupation` already
evaluates, f = g F with F the Fermi-Dirac spectrum at the sample's w, so no new table is needed.

**The normalisation** to tau_n is the decay integral in vacuum and at zero temperature with the same
corrections, at the laboratory electron mass as before.

**The switches.** `BbnWeakCorrections{radiative, finite_mass}`, both on, passed to `BbnWeakRates`, and
`BbnInput::weak_radiative` and `weak_finite_mass`. They are not user input, as `qed_plasma` is not. They are
there because the exact identities of the Born rates (detailed balance to 1e-12, the high-temperature limit)
are the sharpest tests the rates have, and because each correction can then be measured on its own.

## The spectrum in the finite-mass terms

This is the one place where the three codes differ in physics, and the reason the derivatives of the true
spectrum are carried through.

PRIMAT, given a tabulated spectrum, puts the distortion into the Born and radiative terms and evaluates the
finite-mass terms with a thermal spectrum; its source documents this as a known asymmetry [C: PRIMAT's
`weak_rates/corrections.py`]. PRyMordial's own rates are thermal throughout. In the standard case it does not
matter. After a low reheating it does [P]:

| T_RH (MeV) | shift of Y_p, finite-mass terms on the true spectrum | on a thermal spectrum |
|---|---|---|
| 2.93 | +0.00867 | +0.00955 (PRIMAT), +0.00951 (PRyMordial's integrands, same treatment) |
| 3.98 | +0.00410 | +0.00457, +0.00454 |

A 10% difference in the signal. The reading: in equilibrium, detailed balance fixes n/p whatever the rates
are, so a correction to the rates acts only through the freeze-out. A spectrum that is not thermal removes
that protection, and the finite-mass terms grow from +1.2e-3 to +3.0e-3 in Y_p at 2.93 MeV on the true
spectrum, and further on a thermal one that does not match it.

## Alternatives rejected

* **The finite-mass terms on a thermal spectrum of the same energy density,** which needs no derivatives of
  the stage. Rejected for the 10% above.
* **Integrating by parts,** to move the derivatives from the spectrum to the kinematic factors. The integrands
  have a kink at E_e = Q and a threshold, each of which leaves boundary terms, and the spline gives the
  derivatives analytically at no cost.
* **A table of the correction against T_gamma,** as PRyMordial has for the finite-temperature radiative
  correction. The corrections here depend on the spectrum.
* **Keeping the resummation constants.** They cancel exactly.
* **A user parameter for the switches.** Nobody should run without the corrections.

## Measured

**The rates** against `scripts/bbn_weak_reference.py`, which evaluates them the way PRIMAT and PRyMordial
write them (one integral over the electron momentum for each direction, signed energies, scipy's
dilogarithm): 1e-9 or better in both directions at T9 = 30, 10, 3, 1 with T_nu = T_gamma/1.2, for Born, each
correction alone, both, and both with a distorted spectrum [M: `test_reference_rates`]. The same integrands
with PRyMordial's constants and functions reproduce PRyMordial's own rates for a thermal spectrum to 1e-8, and
with PRyMordial's function for the radiative correction in place of the script's the rows change by 2e-9 [P].

**Exact properties** [M: `bbn_weak_test`]:

* Free decay: 1/tau_n to 1e-10 with any set of corrections, once the neutrons are at rest. With the
  finite-mass terms the rate at temperature T is lower by 3T/(2 m_n), the time dilation of a thermal neutron,
  which the nine terms of the expansion reproduce to 1.4% (4.0% with the radiative correction: the Coulomb
  and radiative factors are evaluated at the electron's energy in the plasma frame, an error of order
  alpha T/m_N).
* Detailed balance at a common temperature: 1e-12 for Born with and without the radiative correction. With
  the finite-mass terms the ratio is (m_n/m_p)^{3/2} exp(-Q/T), to 3.4e-4 at T9 = 100, 3.2e-5 at T9 = 10 and
  3.7e-6 below T9 = 1: second order, as it should be.
* The derivatives from the stage: 3.1e-8 and 7.9e-7 of the spectrum's scale for a thermal spectrum stored
  against w = 1, and rounding when stored against its own temperature [M: `bbn_stage_test`].

**Y_p at omega_b = 0.02242, tau_n = 878.4 s** (4 Y_He4; `test_weak_corrections_in_Yp`) [M], with PRyMordial's
switches for comparison [P]:

| | this code | PRyMordial |
|---|---|---|
| Born and Coulomb | 0.24509 | 0.24521 |
| radiative | +5.82e-4 | +5.9e-4 |
| finite nucleon mass | +1.213e-3 | +1.21e-3 |
| both | +1.805e-3, to 0.24689 | to 0.24703 |

PRIMAT 0.3.3 gives 0.24700 at this lifetime [P]. The 1e-4 that is left was there before the corrections
(0.24660 against 0.24667 with the old rates coded into PRyMordial's integrands), so it is not in the weak
rates.

**Through CLASS** (`YHe = network`, `bbn_neutrinos = density_matrix`, omega_b = 0.02242, default tau_n) [M]:

| | before | after |
|---|---|---|
| Y_He (mass fraction) | 0.245271 | 0.245614 |
| Yp_nucleon | 0.246596 | 0.246940 |
| D/H | 2.50752e-5 | 2.50940e-5 |
| Li7/H | 4.8560e-10 | 4.8603e-10 |

**After a low reheating** (`bbn_reheating_temperature`), the shift from the standard case [M], against the
other two codes on FortEPiaNO histories of the same T_RH [P]:

| T_RH (MeV) | Y_p before | Y_p after | PRyMordial | D/H before | D/H after | PRyMordial | PRIMAT |
|---|---|---|---|---|---|---|---|
| 2.93 | +0.00819 | +0.00863 | +0.00867 | -8.44% | -8.35% | -8.54% | -8.37% |
| 3.98 | +0.00400 | +0.00408 | +0.00410 | -3.04% | -3.03% | -3.10% | -3.00% |
| 4.88 | +0.00206 | +0.00207 | +0.00208 | -1.18% | -1.18% | -1.21% | -1.15% |
| 5.99 | +0.00087 | +0.00086 | +0.00086 | -0.37% | -0.37% | -0.38% | -0.35% |
| 8.14 | +0.00014 | +0.00014 | +0.00014 | -0.04% | -0.04% | -0.04% | -0.04% |

PRIMAT's helium is not in the table because of its thermal finite-mass terms (previous section). The bound on
T_RH moves little: reweighting the posterior of a low-reheating run with the helium of the corrected rates
moved the 95% lower limit from 4.50 to 4.52 MeV with a prior flat in N_eff [P].

**Cost.** A solve with the momentum-averaged decoupling takes 75 ms where it took 49 ms, on one core of an
Apple M-series laptop [M]: 13 ms for the radiative factor, 7 ms for the finite-mass terms, and the rest for
the two together. All of it is in building the weak-rate table (512 temperatures, six integrals of 256 nodes).
The dilogarithm is the Bernoulli series in -ln(1 - x), nine terms; as a power series in x it cost another
10 ms. With the density-matrix stage a solve takes 10 s and more, and the difference is not visible.

### Against the table

Mass fraction against `bbn/sBBN_2017.dat` over 20 points of its grid, at its tau_n = 880.2 s (mean, rms,
largest) [M: `test_Yp_against_table`]:

| rates | mean | rms | max |
|---|---|---|---|
| before this branch (42 points) | +9.5e-5 | 1.2e-4 | 2.2e-4 |
| Born and Coulomb | -1.29e-3 | 1.29e-3 | 1.44e-3 |
| with the radiative correction | -7.1e-4 | 7.1e-4 | 7.8e-4 |
| with the finite nucleon mass | -6.8e-5 | 8.4e-5 | 1.5e-4 |
| with both | +5.3e-4 | 5.4e-4 | 6.6e-4 |

The table is PArthENoPE 1.2 [C: its header]. This network with both corrections is within 1e-4 of PRIMAT and
of PRyMordial, which have the corrections of Pitrou et al., and 5e-4 above the table. `bbn_solver_test` now
bounds the difference at 8e-4 and says why. The choice of the mass fraction as CLASS's Y_He stands: 4 Y_He4
is 1.9e-3 above the table. `YHe = BBN`, the default, is the table and does not change.

## Not done

* **The finite-temperature radiative corrections** (Pitrou et al., section III.F): -1e-5 in Y_p [P].
* **The relativistic Fermi function:** +3e-5 in Y_p [P]. The non-relativistic one stays.
* **The proton mass.** `bbn_nuclides.h` takes the atomic mass of hydrogen less an electron mass, which is
  13.6 eV above the proton's, the binding energy. It is 1.8e-4 in the p -> n rate at T9 = 1 [M: the reference
  script with either mass]; its effect on Y_p was not measured [?].
* **d(p,gamma)He3.** The rate file has the fit of Descouvemont et al. (2004), 6 to 11% below PRIMAT's rate
  between T9 = 0.3 and 2, which includes the LUNA measurement (Mossa et al. 2020); D/H is 2.6% higher for it
  [P]. It does not touch Y_p or the shifts above, and it is a change of `scripts/gen_bbn_rates.py` and the
  rate file, not of the weak rates.

## Files

`tools/bbn_weak.{h,cpp}` (the rates), `tools/bbn_stage.{h,cpp}` (the derivatives of the spectrum),
`tools/bbn_solver.{h,cpp}` (the two switches, and the stage's derivatives handed to the rates),
`scripts/bbn_weak_reference.py` (the reference for the unit test), `unittests/tools/bbn_weak_test.cpp`,
`bbn_stage_test.cpp` and `bbn_solver_test.cpp`.
