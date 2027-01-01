# Anisotropies of the spectral distortions: the frequency hierarchy (2027-01-01)

**Status 2027-01-01:** steps A to E are built (A and B in #613, C in #614, D in #615). The average distortion they start from is #612.
This is stage 4 of `2027-01-01-spectral-distortions-design.md`, done before
stage 3: the better acoustic heat mostly changes y [?], and nothing here waits for it. Evidence tags: [M] measured here,
[C] the code says so, [P] the literature says so, [?] not checked.

## What we want

C_l of mu x T, mu x E, y x T and the rest, for an average distortion from any heating history and for heat that varies
from place to place. Two uses: heat from decaying particles, for which LiteBIRD may improve on COBE/FIRAS by 2.5 and
a PICO-like mission by more than ten [P, 2212.02817]; and primordial non-Gaussianity at k ~ 10 to 1e4 / Mpc.

## Credit

The method is the frequency hierarchy of Jens Chluba, Andrea Ravenni and Thomas Kite (arXiv:2210.09327, 2210.15308,
2212.02817: papers I to III), in the improved form of Chluba, Evangelista, Daman & Vasil (arXiv:2602.14963: paper IV).
Their code is CosmoTherm; nothing of it is used here. The equations below are those of paper IV, "Summary of the
improved frequency hierarchy equations".

## The equations

The photon spectrum is expanded in the temperature shift G, the y distortion Y, its boosts Y_k = (O/4)^k Y up to k = 15
with O = -x d/dx, and the chemical potential M. The vector of 18 amplitudes is y.

- **Average:** y0' = kappa' theta_z M_T y0 + Q'/4 e_Y. M_T is the Kompaneets matrix plus the photon production by double
  Compton scattering, which turns mu into temperature at the rate x_c gamma_N.
- **Perturbations:** each amplitude has the photons' own Boltzmann hierarchy. Its sources are the potentials and the baryon
  velocity times b0 = e_G + M_B y0, with M_B the matrix of the boost O; the perturbed heat; and, at l = 0 and 1 only,
  kappa' theta_z times matrices acting on y and y0.
- The matrices are numbers: they depend on the basis and on nothing in the cosmology.

## What a prototype showed [M]

- The matrices from exact rational algebra and 60-digit quadrature reproduce every coefficient paper I prints for the basis
  {Y, Y_1, M} (7.8714, 35.958, -8.4907, -26.125, 3.4698, -55.089).
- The matrix to invert has condition number 1e16 for N = 15. It cannot be made in double precision at run time, so the
  matrices are a data file made by a script.
- All eigenvalues of M_K are damped; the fastest is -238 with imaginary part 259, in units of the scattering y. The system
  is stiff and oscillating: an L-stable method is needed.
- One injection of heat, against the Green's function of stage 1, without the temperature shift:

| z of the heat | rms error of the spectrum, N = 15 |
|---|---|
| 1e4 and 3e4 | 0.01 to 0.03% |
| 6e4 | 0.2% (N = 11: 0.2%, 7: 0.9%, 3: 5%, 1: 14%) |
| 1e5 to 3e5 | 1 to 4% |
| 1e6, 2e6 | 0.7%, 4% |

Between 1e5 and 2e5 this is the truncation of the basis [M]. The Kompaneets equation on a fine grid, without photon production, agrees
with the Green's function to 0.1% there, and the error falls with N: at 1.5e5 it is 8.2, 6.0, 4.4 and 3.3% for N = 7, 11, 15 and 19.
At 3e5 about 1.2% is left that does not depend on N, of unknown cause [?]. At higher z photon production deforms M at low frequencies;
Evangelista, Chluba & Pace (arXiv:2501.12822) describe it and propose another M [P], which would not help between 1e5 and 2e5. Accepted
for now. It matters most for a burst of heat at that time, and less for heat spread over a long time (0.4% for LambdaCDM).

## Design

**Module order.** The average distortion has to exist before the perturbations. Its acoustic heat needs the primordial
spectrum, and the primordial module is built after the perturbations. It takes only three things from them [C]: the
indices of the modes and initial conditions, and the range of k. So:

    background -> thermodynamics -> primordial -> distortions (average) -> perturbations -> ...

The indices follow from the input alone, and the wavenumbers from the background and the thermodynamics. Both are chosen by
`ModesModule` (source/modes_module.h), which the primordial module reads and the perturbations module takes its copy of.

With `sigma8` as input, A_s comes from a run of the perturbations [C], so the average distortion cannot come before them.
The anisotropies will need a first run without distortions there, or refuse `sigma8` [open].

**Gauge.** The papers use the Newtonian gauge, we use the synchronous one by default. The amplitudes respond to the metric as
the temperature does, with b0 in place of 1: -Phi' becomes the metric's continuity term, k Psi its Euler term, and the
quadrupole gets its shear term. Psi in the collision terms is the local clock, and vanishes in the synchronous gauge. A shift in
time by alpha then moves each amplitude by -aH alpha (b0 - y0'/(aH)). The amplitudes of the two gauges differ by this to
1.5e-3 of their size at worst, and mostly to 1e-4 or better, for LambdaCDM, decays and annihilation [M]. Two things were needed for it:

- **The ionisation.** kappa' changes from place to place with the baryons and with x_e, taken as a function of the local temperature. Paper
  II leaves x_e out, far from recombination; it moves mu by up to 3e-3 for decays.
- **The end of the heat.** Stage 1 stops it at z = 1020, inside the visibility function. A sharp end is a different moment in each gauge, and it
  fell inside a step of the solver, which made y wrong by 2 to 6% for decays. For the anisotropies the heat goes on to
  `sd_z_min_anisotropies` = 100 and ends smoothly over the last e-fold. After recombination the baryons pass their heat on at the
  rate of Compton scattering, and the acoustic waves dissipate as far as the photons still scatter in a Hubble time. So y here holds more
  late heat than `y_sd` of stage 1.

**Temperature today.** T_cmb is the observed one, so the average temperature shift is made to vanish today, not at the start.

Alternatives: leave the acoustic heat out of the source (no reordering, but LambdaCDM's own signal, the floor of any
search, would be missing); or evolve the average inside the perturbations module (the same stiff system again for every k).

**Where the hierarchies live.** The distortion amplitudes are not a species: they carry no energy worth counting in the
Einstein equations, and only read the photons, the baryons and the metric. So they are not in the vector of perturbations
either. The perturbations module records what drives them for a wavenumber, at times at most 0.3/k apart, and the class
`DistortionHierarchy` solves for them afterwards, until the photons stream freely and the heat has ended. The tables stop at free
streaming, since a hierarchy cut at l_max does not hold the monopole afterwards.

The recorded times change the first step that the evolvers take after an approximation switches, which they set from the distance
to the next output. Two recorded wavenumbers moved C_l^TT by 4e-7 and C_l^EE by up to 2e-6 [M].

**Solver.** Streaming and Thomson scattering, with polarisation, are the same for all 18 amplitudes, and only the monopole mixes
them. An implicit step therefore needs two tridiagonal solutions and one of an 18 x 18 system. The method is the L-stable one of
order 4 by Hairer and Wanner (five stages). The first amplitude is the temperature itself, which must follow the photons of the
perturbations module: it does, to 1e-4 through recombination [M].

**Perturbed heat.** Locally the heat is taken to be a function of the density of the dark matter that decays or annihilates, and
of the temperature. Zero perturbation would not do: what is zero in one gauge is not in the other [M]. For decays and annihilation
this is what paper III has, and the dark matter must be CDM; the dependence on T carries the share of the energy that becomes heat, which changes with the ionisation.
For the acoustic waves and the cooling of the baryons it is exact outside the horizon and a guess inside [?].

The temperature correction delta Theta is an amplitude too. Paper IV needs it for exact equilibrium at modified
temperature, and its definition mixes with T_cmb. First version: distortions only, delta Theta in a later step.

**Tight coupling** needs no approximation, since the method is L-stable.

**Initial conditions.** A mode starts long after the early heat [M]: k = 0.01/Mpc at z = 1e5. Outside the horizon an adiabatic
perturbation is a patch that follows the average at its own temperature, so

    y_0 = Theta_0 (e_G + M_B y0 + d y0/d ln T),    d y0/d ln T = -y0'/(a H)

which is the initial condition. It also tests the equations, with no need for the papers' figures.

**Photon production differs from paper IV.** A prototype in Python (one k, Newtonian gauge, 11 multipoles) followed modes outside
the horizon through a burst of heat. mu_0 over its value in the solution above, once the heat is over [M]:

| z of the heat | equations of paper IV | coefficient 5/2 | all terms |
|---|---|---|---|
| 1.5e5 | 1.0003 | 0.9998 | 1.0000 |
| 3e5 | 1.0047 | 0.9995 | 1.0000 |
| 2e6 | 1.736 | 1.006 | 1.0000 |

For heat at 3e4 all three agree with each other, and are 1e-3 of |y_0| from the solution (k tau = 0.02).

There is one cause. Paper IV takes the double Compton coefficient as T^2, with x = h nu/k T_z at the average temperature. The source
of soft photons at a fixed frequency goes as T^5/nu^3 [M: integrated numerically], so at fixed x the coefficient is T^5. Their own argument
then gives x_c a factor T^(3/2) at fixed x (T^(1/2) in the units of the patch, as in the average), and the perturbed production
(delta_b + Psi + 5/2 Theta_0) in photon number, where they have Theta_0. Bremsstrahlung, which wins below z ~ 4e5, is left out,
as in the average.

We use the full form, which follows from the average equation at the local temperature. With P = M_T - M_K, the bracket
M_T + M_BK on Theta_0 y0 gains P/2 + M_B P - P M_B:

1. the commutator is M_B M_T - M_T M_B, where paper IV has M_K;
2. half of P, because x_c goes as T^(1/2).

In photon number this is 1/2 + 3 - (M_B)_mumu = 1.51 times the average production, so it agrees with the 5/2 [M]. The rows differ: that of
mu has 3/2, and the rest of its change passes through the Y_k. So 5/2 on the whole production term is an approximation, and the last
column of the table is the exact form. It matters for heat before
z ~ 3e5 only. The authors argued for a coefficient of 1 (paper II, appendix C.3; paper IV, section 4). Wayne Hu, Jens Chluba and David
Zegeye (arXiv:2611.38173, November 2026) have since published the same correction as ours, T^5, 3/2 and the commutator, which we had found without knowing of it. It is in CosmoTherm, their public code. Their check, a
uniform temperature shift without distortions, cannot see the difference: no photons are produced in it.

**Line of sight.** mu and y are fits over the channels of the instrument, as in stage 1, so each is a sum over the amplitudes with fixed
shares. Long after the heat the average does not change, and an amplitude is b0 times the temperature. So the sources of mu and y are

    b0 x (T0, T1, T2 of the temperature) + e^-kappa x remainder,

where the remainder holds the distortions less b0 times the temperature of the same numerical solution, the change of b0 times the metric
terms, the thermalisation and the heat. The late ISW effect and the partial integrations of the temperature come for free. Two transfer
types and seven spectra follow: Tmu, Ty, Emu, Ey, mumu, muy, yy. They are not lensed.

Heat after the last scattering is a source far from it. It needs smaller steps in time (`sd_sampling_stepsize`), and the wavenumbers that
`transfer_neglect_delta_k_S_*` drops for the temperature: without them mu x T of slow decays was wrong by 58% [M].

**Decays with a lifetime.** `decay_lifetime` lets the density of what decays fall as exp(-t/lifetime). In the synchronous gauge, where CDM is at
rest, delta_X = delta_cdm. In the Newtonian gauge the clock of the dark matter is ahead by theta_cdm/k^2 in conformal time, and
delta_X = delta_cdm - a Gamma theta_cdm/k^2.

**Papers III and IV leave the last term out.** They give the equation for delta_X, with its term -a Gamma Psi, and then take delta_X = delta_cdm.
At t = lifetime the term is -0.60 outside the horizon, where delta_cdm + Psi, which they keep, is -0.31 [M: integrated from their
equation; it equals ours to 1e-3]. Figure "CMB power spectra for a decaying particle scenario" of paper IV (Gamma = 1e-10/s), read from the
figure, over our spectra without the term: within 7% for l = 50 to 1740, and 11 to 16% off in mu x T at l = 2 to 10 [M]. This checks the line of sight and the projection. With
the term, mu x T is 4 times larger at l = 5 to 10 and 20% smaller at the first peak. We scaled our spectra to a heat of 1e-5, a factor 11.2, since their
f_dm = 1e-5 gives 8.9e-7 and does not fit the curves [?]. Their curves have no reionization.

The clearest argument is a conservation law: outside the horizon a patch ends with the same heat per photon as the average, so the mean
of delta_X + Psi - 4 Theta_0, weighted with the heat, must vanish. It is below 1e-3 with the term, and 0.9 without it, for Psi = 0.60 [M, in review]. And
the `dcdm` species of CLASS, which solves the full equation, gives the same -0.584 at one lifetime [M, in review].

Paper III's own figure (lifetimes of 1e8 to 1e12 s) we do not reproduce: without the term T y has its shape up to 1e11 s, at 0.77 to 0.88 of
its size, but T mu is off by factors of 0.3 to 1.5 [M]. Paper IV reports a factor 4 missing in the code of paper III, and the curve that it shows
for paper III's method does not have the high second peak of paper III's figure. The cause is not known [?].

**The heat of the acoustic waves inside the horizon** is the same function of the local temperature as outside, a guess. Two others that agree with it outside:
a function of the baryon density changes T mu by less than 1e-4 and T y by 2%; a function of the time of the dark matter, 3% and 17%, and yy by 43% [M]. But the mu x T of
LambdaCDM is less certain than that. Most of it comes from the average y: a boosted y looks like mu = -29 y to PIXIE's channels, and a boosted mu like 1.5 mu. So it depends
on the smallest wavenumber that dissipates, 19% for 0.06/Mpc instead of 0.12, and on the channels, 23% more for FOSSIL's [M, in review]. The mu x T from non-Gaussianity does not.
And y x T is not known better than 17%. y from after reionization is larger anyway. A second-order calculation would settle it.

**Length of the hierarchy.** The photons need only l_max_g = 12, because they change to the streaming approximation. The distortions are followed
on while there is heat, and need more: with 12, T mu was 6% low at l = 400 for decays that go on. `sd_l_max` = 25 [M].

**The end of the heat** matters for dark matter that still decays at z = 100: T mu is 5 times larger with z = 50, if the decay goes on for ever, and 17%
for a lifetime of 1e14 s. Up to 1e13 s, and for LambdaCDM, it does not [M, in review]. Later heat goes into gas that no longer shares it with the photons at once, and
then into an ionised gas: y from that time is left out, as that of reionization.

**Cost.** LambdaCDM to l = 2500 takes 1.0 s with 6 threads (M3 Pro), against 0.06 s without the anisotropies [M].

## Step E: mu x T from primordial non-Gaussianity

With non-Gaussianity of the local type, zeta = zeta_G + 3/5 f_NL zeta_G^2, small waves have 1 + 12/5 f_NL zeta times their power where a long
mode has the curvature zeta. Their heat follows. The idea is that of Pajer & Zaldarriaga (arXiv:1201.5375). Jens Chluba, Atsuhisa Ota and Nicola Bartolo
(arXiv:2608.09457, August 2026) solved it with the frequency hierarchy: the heat of a long mode k is an integral over pairs of small waves k_1 and k_2.

**What we use.** In tight coupling, and for k far below the damping scale, the integral is

    heat_1(k, z) = 12/5 f_NL zeta x (average heat of the acoustic waves) x sin(k r_s)/(k r_s):

small waves carry their energy at the speed of sound, in all directions. Against the full integral over k_1 and k_2 this is good to 0.5% for
k <= 0.1/Mpc at z > 2e4 (mu), to 2% at z = 1e4, and it fails for k above about 0.1 k_D, which is z < 5000 for k = 0.1/Mpc [M]. Heat in the dipole and the
quadrupole is left out: a few per cent of y, nothing for mu [P, 2608.09457].

**The start.** Long modes start in the code after the mu era. The distortion of their own heat until then is added to the initial condition; without it mu x T
vanishes at l < 50 [M].

**Sign.** zeta > 0 is a dense region, and the R of CLASS is -zeta. So mu x T is negative on large scales for f_NL > 0, C_l = -12 f_NL mu C_l^TT in
the Sachs-Wolfe limit, where mu is that of the acoustic waves alone, without the cooling by the baryons. The check without the ISW effect is mumu: for n_s = 1,
its l(l+1)C_l/(2 pi) at l = 2 is A_s (12/5 f_NL mu)^2 [M]. This is the sign of WMAP and Planck. Chluba et al. use the opposite one,
f_NL = -f_NL(WMAP) (arXiv:1610.08711, before eq. 20), and so does the figure of 2608.09457.
Single-field inflation gives no observable mu x T of this kind (Cabass, Pajer & van der Woude, arXiv:1805.08775): `sd_f_NL` is the observable
one, without the -5/12 (n_s - 1) of the consistency relation.

**Against 2608.09457** (f_NL = 1000, figures digitised [M]): mu x T has the same zeros (l = 53, 385, ...) and 0.76 to 0.83 of the size. Most of it is the heat: theirs is
1.19 times ours at z > 1e5, close to 6/5. They leave the polarisation out of the source, 9/2 Theta_2^2, but keep it in the
transfer functions. With -1/2 Theta_2 (Theta_0^P + Theta_2^P) and tight coupling the source is 15/4 Theta_2^2, as in eq. 2 of arXiv:1610.08711. One standing wave
loses 1.00 times the heat of the latter, and the former gives 1.20 times that [M, and in an independent review]. Near recombination the excess is less, 5% at z = 1100 [M, in review]. The rest, 5 to 8% at all l, is not explained [?]: not by
the channels, the basis or the numerics [M, in review]. y x T: 0.77 to 0.85 at l >= 100, which depends on the smallest wavenumber that dissipates
(`k_min_acc_diss` = 0.12/Mpc: 0.05 gives 12% more at l = 100, and no change of mu x T) [M, in review]; on large scales ours is smaller, by a factor of 2 to 5 at l = 2, as their own two figures
differ (0.07 and 0.17 muK^2). That part is heat from around recombination, for which our average heat assumes tight coupling too. It would need stage 3 of the other design, which is not planned.

**Left out:** the part of mumu, muy and yy from the random number of small waves in a region, and the average heat that goes as f_NL^2 (about 4e-8 f_NL^2 of the other: 4% for f_NL = 1000, and
as much as the other for 5000).

## Steps

| Step | What | Check |
|---|---|---|
| A (built) | the matrices, and the average distortion as 18 equations | the spectrum of stage 1 from the same heat: 0.4% for LambdaCDM, 0.5% for annihilating and 0.1% for decaying dark matter; energy to 1e-12 [M] |
| B (built) | the module order above | every existing output unchanged: byte-identical in nine runs (lensing and halofit, tensors, vectors, isocurvature, curvature, number counts, idm-idr, inflation, sigma8) [M] |
| C (built) | the hierarchies for the distortion amplitudes, at the `k_output_values` (`sd_anisotropies = yes`) | the solution outside the horizon through bursts of heat at z = 3e4 to 2e6: 3e-5, and 3e-7 with finer steps and the exact derivative of the heat; the temperature amplitude against the photons; the two gauges [M]. Not yet: paper III's transfer functions |
| D (built) | sources for all k, transfer types, C_l, decays with a lifetime | the two gauges: 1e-4 for LambdaCDM, annihilation and decays with a lifetime of 1e10 s, up to 2% for decays that go on; paper IV's spectra, see above [M] |
| E (built) | mu x T from primordial non-Gaussianity (`sd_f_NL`) | a patch outside the horizon to 3e-5; the Sachs-Wolfe limit; the two gauges to 3e-5; 2608.09457, see above [M] |

Left out, as in the papers: polarised thermalisation [P], and the distortions' effect on the baryons and the metric [P].
