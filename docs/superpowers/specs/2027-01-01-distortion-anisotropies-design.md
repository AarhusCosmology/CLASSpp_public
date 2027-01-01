# Anisotropies of the spectral distortions: the frequency hierarchy (2027-01-01)

**Status 2027-01-01:** steps A and B are built. The average distortion they start from is #612.
Steps C to E are designed here and not built. This is stage 4 of `2027-01-01-spectral-distortions-design.md`, done before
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
quadrupole gets its shear term. Psi in the collision terms is the local clock, and vanishes in the synchronous gauge. [?]
Equal C_l in the two gauges will test this.

Alternatives: leave the acoustic heat out of the source (no reordering, but LambdaCDM's own signal, the floor of any
search, would be missing); or evolve the average inside the perturbations module (the same stiff system again for every k).

**Where the hierarchies live.** The distortion amplitudes are not a species: they carry no energy worth counting in the
Einstein equations, and only read the photons, the baryons and the metric. A class `DistortionHierarchy`, owned by the
perturbations module, registers its slots after all species. Nothing else in the module reads them, and a run without them
has the same equations as today.

**Cost.** 17 distortion amplitudes times l_max + 1 multipoles, 17 x 13 = 221 equations beside about 60 [?]. They follow
the rest without feeding back, so an evolver can solve them after the standard step with the same step size. Only l = 0
and 1 couple the amplitudes; for l >= 2 each amplitude is its own chain. ndf15's sparse LU sees a dense block of 34. To
be measured before optimising.

The temperature correction delta Theta is an amplitude too. Paper IV needs it for exact equilibrium at modified
temperature, and its definition mixes with T_cmb. First version: distortions only, delta Theta in a later step.

**Tight coupling.** Before the photons leave tight coupling, the dipole of each amplitude is b0 times the baryon velocity
and the higher multipoles vanish to first order, as for the temperature. The amplitudes are evolved with their monopole
only, and start with the photon hierarchy at the switch.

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
z ~ 3e5 only. The authors argue for a coefficient of 1 (paper II, appendix C.3; paper IV, section 4) and have not seen ours [?]. Their check, a
uniform temperature shift without distortions, cannot see the difference: no photons are produced in it.

**Line of sight.** Each observable amplitude gets the sources of the temperature with b0 in place of 1, in the transfer
types T0, T1 and T2, plus the thermalisation terms in T0 and T1. The amplitudes are first projected onto mu and y over the
channels of the instrument, as in stage 1, so two or three new types suffice, not 17.

## Steps

| Step | What | Check |
|---|---|---|
| A (built) | the matrices, and the average distortion as 18 equations | the spectrum of stage 1 from the same heat: 0.4% for LambdaCDM, 0.5% for annihilating and 0.1% for decaying dark matter; energy to 1e-12 [M] |
| B (built) | the module order above | every existing output unchanged: byte-identical in nine runs (lensing and halofit, tensors, vectors, isocurvature, curvature, number counts, idm-idr, inflation, sigma8) [M] |
| C | the hierarchies for the distortion amplitudes, without perturbed heat | paper IV's equilibrium: a uniform shift in temperature leaves y_l = shift x Theta_l; paper III's transfer functions |
| D | sources, transfer types, C_l; perturbed heat of decaying dark matter | paper III's mu x T and y x T for single injections and decays |
| E | mu x T from primordial non-Gaussianity | the Sachs-Wolfe limit in the literature |

Left out, as in the papers: polarised thermalisation [P], and the distortions' effect on the baryons and the metric [P].
